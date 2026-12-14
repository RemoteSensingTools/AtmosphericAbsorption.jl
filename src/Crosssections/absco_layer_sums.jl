# Public weighted layer sums of ABSCO tables.
#
# ABSCO lookups are linear in the table values: multilinear in pressure,
# temperature and broadener, and every spectral scheme is linear in the node values.
# A weighted sum of layer optical depths `Σₖ wₖ σ(ν; pₖ, Tₖ, qₖ)` therefore
# equals one weighted sum of table spectra at the thermodynamic corners the
# layers reach, interpolated in ν afterwards. These functions expose the three
# steps so that callers can batch the middle one over many soundings.

# Nodes of one spectral bracket, the smallest table a linear stencil can use.
const SPECTRAL_BRACKET_NODES = 2
const LINEAR_STENCIL_MIN_NODES = SPECTRAL_BRACKET_NODES
# A Catmull–Rom stencil reads one node below and one above the bracket of a
# query, which sets its node count and the smallest table it can use.
const CATMULL_ROM_LEFT_REACH = 1
const CATMULL_ROM_RIGHT_REACH = 1
const CATMULL_ROM_STENCIL_NODES = CATMULL_ROM_LEFT_REACH + SPECTRAL_BRACKET_NODES + CATMULL_ROM_RIGHT_REACH
# Cubic Hermite basis on the bracket fraction t ∈ [0, 1], as `evalpoly`
# coefficients in t: the value and the unit tangent at the left and right node.
const HERMITE_LEFT_VALUE = (1, 0, -3, 2)
const HERMITE_LEFT_TANGENT = (0, 1, -2, 1)
const HERMITE_RIGHT_VALUE = (0, 0, 3, -2)
const HERMITE_RIGHT_TANGENT = (0, 0, -1, 1)

"""
    AbscoCornerWeights{FT}

Weights of the thermodynamic table corners reached by one or more weighted
layer sums of one [`AbscoLUT`](@ref). Column `c` is the corner reduction of
`Σₖ columns[k,c] σ(ν; pₖ, Tₖ, qₖ)`. Build it with
[`weighted_absco_corners`](@ref), select columns by indexing (`corners[[2, 1]]`),
join reductions of tables with the same axes with `vcat`, count columns with
[`ncorner_columns`](@ref) and evaluate it with
[`weighted_absco_node_sums!`](@ref). It records a fingerprint of the table's
size and thermodynamic axes, which fix the corner layout; indexing, `vcat`
and evaluation check it. The layout is internal.
"""
struct AbscoCornerWeights{FT}
    starts::Vector{Int}
    offsets::Vector{Int}
    weights::Vector{FT}
    table::UInt
end

# Corner offsets depend only on the table size and its pressure, temperature
# and broadener axes, all held on the host.
absco_axes_fingerprint(lut::AbscoLUT) = hash((size(lut.σ),lut.p,lut.T,lut.vmr))

"""
    ncorner_columns(corners::AbscoCornerWeights) -> Int

Number of weighted layer sums held by `corners`.
"""
ncorner_columns(corners::AbscoCornerWeights) = length(corners.starts) - 1
Base.firstindex(corners::AbscoCornerWeights) = 1
Base.lastindex(corners::AbscoCornerWeights) = ncorner_columns(corners)

"""
    weighted_absco_corners(lut, pressure, temperature, broadener, columns; workspace=nothing) -> AbscoCornerWeights

Reduce the weighted layer sums `Σₖ columns[k,c] σ(ν; pressure[k],
temperature[k], broadener[k])` of `lut` to weights of its thermodynamic table
corners. The interpolation follows the table's linear pressure, temperature and
broadener brackets, with values clamped to the table axes. Corner weights are
accumulated in Float64 and stored in the table's value type. Pressures and
temperatures must be finite and positive, broadener fractions in [0, 1] and
column weights finite. Pass an [`AbscoCornerWorkspace`](@ref) to reuse the
host accumulation buffer.
"""
function weighted_absco_corners(lut::AbscoLUT, pressure, temperature, broadener, columns::AbstractMatrix; workspace=nothing)
    size(columns,1) == length(pressure) == length(temperature) == length(broadener) ||
        throw(DimensionMismatch("each layer needs pressure, temperature, broadener and column weights"))
    all(p -> isfinite(p) && p > 0,pressure) || throw(ArgumentError("invalid layer pressure"))
    all(t -> isfinite(t) && t > 0,temperature) || throw(ArgumentError("invalid layer temperature"))
    all(x -> isfinite(x) && 0 <= x <= 1,broadener) || throw(ArgumentError("invalid broadener profile"))
    all(isfinite,columns) || throw(ArgumentError("invalid column weights"))
    starts, offsets, weights = _weighted_absco_corners(lut,pressure,temperature,broadener,columns,workspace)
    return AbscoCornerWeights(starts,offsets,weights,absco_axes_fingerprint(lut))
end

"""
    corners[columns] -> AbscoCornerWeights

The weighted layer sums `columns` (an index or a vector of indices) of
`corners`, in the given order, for the same table.
"""
function Base.getindex(corners::AbscoCornerWeights{FT}, columns::Union{Integer,AbstractVector{<:Integer}}) where FT
    starts, offsets, weights = Int[1], Int[], FT[]
    for c in columns
        1 <= c <= ncorner_columns(corners) || throw(BoundsError(corners,c))
        span = corners.starts[c]:corners.starts[c+1]-1
        append!(offsets,view(corners.offsets,span))
        append!(weights,view(corners.weights,span))
        push!(starts,length(weights)+1)
    end
    return AbscoCornerWeights(starts,offsets,weights,corners.table)
end

"""Columns of several corner reductions of tables with the same axes, in order."""
function Base.vcat(first::AbscoCornerWeights{FT}, rest::AbscoCornerWeights{FT}...) where FT
    all(corners -> corners.table == first.table,rest) ||
        throw(DimensionMismatch("corner reductions of tables with different axes"))
    starts, offsets, weights = Int[1], Int[], FT[]
    for corners in (first,rest...)
        shift = length(weights)
        append!(offsets,corners.offsets)
        append!(weights,corners.weights)
        append!(starts,view(corners.starts,2:length(corners.starts)) .+ shift)
    end
    return AbscoCornerWeights(starts,offsets,weights,first.table)
end

"""
    absco_node_wavenumbers(lut) -> Vector{Float64}

Host Float64 copy of the table's spectral nodes in cm⁻¹. The stored node
values are kept exactly; tables staged with Float32 nodes keep their rounding.
"""
absco_node_wavenumbers(lut::AbscoLUT) = Vector{Float64}(Array(lut.ν))

"""
    SpectralNodes(nodes)
    SpectralNodes(lut::AbscoLUT)

Table node wavenumbers (cm⁻¹, Float64) validated once: finite and strictly
increasing, with every interval flagged that is a gap between concatenated
bands (wider than twice its neighbours, as for [`read_absco`](@ref), including
the first and last interval). [`absco_spectral_stencil`](@ref) accepts it in
place of a node vector and then skips its own scan of the nodes, so a caller
that builds many stencils against one table validates the table once. It is
an `AbstractVector{Float64}` of the node values.
"""
struct SpectralNodes{V<:AbstractVector{Float64}} <: AbstractVector{Float64}
    ν::V
    gap::BitVector
    function SpectralNodes(ν::V) where {V<:AbstractVector{Float64}}
        Base.require_one_based_indexing(ν)
        all(isfinite,ν) && all(i -> ν[i+1] > ν[i],firstindex(ν):lastindex(ν)-1) ||
            throw(ArgumentError("table nodes must be finite and strictly increasing"))
        return new{V}(ν,BitVector([_absco_gap(ν,i) for i in firstindex(ν):lastindex(ν)-1]))
    end
end
SpectralNodes(nodes::SpectralNodes) = nodes
SpectralNodes(nodes::AbstractVector{<:Real}) = SpectralNodes(Vector{Float64}(nodes))
SpectralNodes(lut::AbscoLUT) = SpectralNodes(absco_node_wavenumbers(lut))
Base.size(nodes::SpectralNodes) = size(nodes.ν)
Base.@propagate_inbounds Base.getindex(nodes::SpectralNodes, i::Int) = nodes.ν[i]
Base.IndexStyle(::Type{<:SpectralNodes}) = IndexLinear()
# Whether any interval in `intervals` is a gap; intervals outside the table are not.
_crosses_gap(nodes::SpectralNodes, intervals) =
    any(j -> checkbounds(Bool,nodes.gap,j) && nodes.gap[j], intervals)


"""
    AbstractSpectralInterpolation

Scheme that interpolates values at ABSCO table nodes, such as the node sums of
[`weighted_absco_node_sums!`](@ref), to arbitrary wavenumbers. A scheme defines
[`absco_spectral_stencil`](@ref) for Float64 node and query wavenumbers, which
returns a stencil type with [`spectral_interpolation`](@ref),
[`stencil_node_range`](@ref) and the device-callable [`stencil_value`](@ref);
[`interpolate_node_sums!`](@ref) then applies it to node sums, and
[`spectral_stencil_reach`](@ref) gives the nodes it reads beyond the bracket of
a query. Two schemes exist: [`LinearSpectralInterpolation`](@ref), the
interpolation of every other ABSCO lookup in this package, and
[`CatmullRomSpectralInterpolation`](@ref).

Requirement: a scheme must be linear in the node values, so that its value at
every query is a fixed weighted sum of node values. Interpolating weighted node
sums then equals summing interpolated layer cross-sections, which
[`weighted_absco_node_sums!`](@ref) batching and signed subcolumns (negative
layer weights) rely on. A scheme that is nonlinear in the values, such as one
that clamps negative results or interpolates the logarithm, breaks both and
must not subtype this.
"""
abstract type AbstractSpectralInterpolation end

"""
    LinearSpectralInterpolation()

Linear interpolation in wavenumber between adjacent table nodes. Its stencil is
a [`LinearSpectralStencil`](@ref).
"""
struct LinearSpectralInterpolation <: AbstractSpectralInterpolation end

"""
    CatmullRomSpectralInterpolation()

Piecewise cubic Hermite interpolation in wavenumber. On the bracket
`[ν[k], ν[k+1]]` of a query it reads the nodes `k-1:k+2`; the tangent at each
node is the slope of the parabola through that node and its two neighbours
(the Bessel tangent), which is the Catmull–Rom tangent on uniform nodes and
stays exact on non-uniform ones. The interpolant passes through every node,
is continuously differentiable, reproduces quadratics exactly and is linear in
the node values. It is not positivity preserving: next to a sharp line core
it can undershoot zero. Every query inside the table needs
`ν[2] ≤ ν ≤ ν[end-1]`, so that both neighbours exist, and must not read
across a gap of the table nodes (an interval more than twice its neighbours,
as for [`read_absco`](@ref)); stencil construction throws otherwise rather
than hold an end value or use a one-sided tangent. Queries outside the table
give zero, as for [`LinearSpectralInterpolation`](@ref). Its stencil is a
[`CatmullRomSpectralStencil`](@ref).
"""
struct CatmullRomSpectralInterpolation <: AbstractSpectralInterpolation end

"""
    spectral_stencil_reach(scheme) -> (below, above)

Number of table nodes the stencil of `scheme` reads below and above the
bracket `[ν[k], ν[k+1]]` of a query: `(0, 0)` for
[`LinearSpectralInterpolation`](@ref) and `(1, 1)` for
[`CatmullRomSpectralInterpolation`](@ref). A table window that brackets every
query must extend this many nodes further.
"""
spectral_stencil_reach(::LinearSpectralInterpolation) = (0,0)
spectral_stencil_reach(::CatmullRomSpectralInterpolation) = (CATMULL_ROM_LEFT_REACH,CATMULL_ROM_RIGHT_REACH)

"""
    crosses_spectral_gap(nodes::SpectralNodes, lower, upper, scheme) -> Bool

Whether a lookup with `scheme` of any wavenumber in `[lower, upper]` (cm⁻¹)
reads across a gap of `nodes`: a bracketing interval, or an interval within
the stencil reach of one (see [`spectral_stencil_reach`](@ref)), is flagged as
a gap. It uses the gaps `SpectralNodes` found once and costs two binary
searches, so callers can check a whole window once rather than every lookup.
Linear lookups that take no `SpectralNodes`, such as the fused
`compute_cross_section_profile`, do not check gaps themselves.
"""
function crosses_spectral_gap(nodes::SpectralNodes, lower::Real, upper::Real, scheme::AbstractSpectralInterpolation)
    lower <= upper || throw(ArgumentError("expected lower <= upper wavenumber"))
    below, above = spectral_stencil_reach(scheme)
    first_interval = searchsortedlast(nodes.ν,lower)
    last_interval = searchsortedfirst(nodes.ν,upper) - 1
    return _crosses_gap(nodes,first_interval-below:max(first_interval,last_interval)+above)
end

"""
    AbstractSpectralStencil

Brackets of query wavenumbers against table nodes, built by
[`absco_spectral_stencil`](@ref) for one [`AbstractSpectralInterpolation`](@ref).
A stencil type defines [`spectral_interpolation`](@ref), the device-callable
[`stencil_value`](@ref), [`stencil_node_range`](@ref),
[`stencil_query_count`](@ref) for its single-grid stencils,
[`batch_stencils`](@ref) for a vector of them, and `Adapt.adapt_structure`, so
callers move a stencil to a device with `Adapt.adapt` and never read its fields.
With these methods [`interpolate_node_sums!`](@ref) applies it unchanged.
"""
abstract type AbstractSpectralStencil end

"""
    LinearSpectralStencil(lower, fraction)
    LinearSpectralStencil{FT}

Linear brackets of query wavenumbers against table nodes, held in arrays of
equal axes: vectors for one query grid, or matrices with one column per query
grid (see [`batch_stencils`](@ref)). For query `I`, `lower[I]` is the lower
node index as `Int32`, zero for a wavenumber outside the table, and
`fraction[I]` the dimensionless weight of node `lower[I] + 1` in `FT`.
[`stencil_value`](@ref) evaluates it inside kernels; `Adapt.adapt` moves it to
a device.
"""
struct LinearSpectralStencil{FT,L<:AbstractArray{Int32},F<:AbstractArray{FT}} <: AbstractSpectralStencil
    lower::L
    fraction::F
    function LinearSpectralStencil(lower::L, fraction::F) where {FT,L<:AbstractArray{Int32},F<:AbstractArray{FT}}
        axes(lower) == axes(fraction) || throw(DimensionMismatch("stencil nodes and fractions need equal axes"))
        return new{FT,L,F}(lower,fraction)
    end
end

Adapt.adapt_structure(to, stencil::LinearSpectralStencil) =
    LinearSpectralStencil(Adapt.adapt(to,stencil.lower),Adapt.adapt(to,stencil.fraction))

"""
    spectral_interpolation(stencil) -> AbstractSpectralInterpolation

The scheme that built `stencil`.
"""
spectral_interpolation(::LinearSpectralStencil) = LinearSpectralInterpolation()

"""
    CatmullRomSpectralStencil(lower, weights)
    CatmullRomSpectralStencil{FT}

Catmull–Rom stencils of query wavenumbers against table nodes (see
[`CatmullRomSpectralInterpolation`](@ref)). `lower` holds, per query `I`, the
lower bracket node `k` as `Int32`, zero for a wavenumber outside the table, as
a vector for one query grid or a matrix with one column per query grid (see
[`batch_stencils`](@ref)). `weights[:, I]` holds the dimensionless weights in
`FT` of the nodes `k-1:k+2`, so `weights` has one leading dimension of
length four before the axes of `lower`. [`stencil_value`](@ref) evaluates it
inside kernels; `Adapt.adapt` moves it to a device.
"""
struct CatmullRomSpectralStencil{FT,L<:AbstractArray{Int32},W<:AbstractArray{FT}} <: AbstractSpectralStencil
    lower::L
    weights::W
    function CatmullRomSpectralStencil(lower::L, weights::W) where {FT,L<:AbstractArray{Int32},W<:AbstractArray{FT}}
        size(weights) == (CATMULL_ROM_STENCIL_NODES,size(lower)...) ||
            throw(DimensionMismatch("Catmull–Rom weights need $CATMULL_ROM_STENCIL_NODES rows per stencil query"))
        return new{FT,L,W}(lower,weights)
    end
end

Adapt.adapt_structure(to, stencil::CatmullRomSpectralStencil) =
    CatmullRomSpectralStencil(Adapt.adapt(to,stencil.lower),Adapt.adapt(to,stencil.weights))

spectral_interpolation(::CatmullRomSpectralStencil) = CatmullRomSpectralInterpolation()

"""
    absco_spectral_stencil(scheme, nodes, ν, FT)
    absco_spectral_stencil(scheme, lut, ν)

Stencil of `scheme` for the wavenumbers `ν` (cm⁻¹, Float64) against the
strictly increasing table nodes `nodes` (cm⁻¹, Float64), of which a linear
stencil needs at least two. It is computed on the host in Float64 so that
neither `ν` nor the nodes are rounded to the table's value type `FT`, in which
the weights are stored. The `lut` method uses [`absco_node_wavenumbers`](@ref)
and the table's value type. For [`LinearSpectralInterpolation`](@ref) it
returns a [`LinearSpectralStencil`](@ref) of vectors and for
[`CatmullRomSpectralInterpolation`](@ref) a [`CatmullRomSpectralStencil`](@ref),
whose weights are computed in Float64 before they are rounded to `FT`. A
plain node vector is validated on every call; pass a [`SpectralNodes`](@ref)
to validate a table's nodes and find its gaps once.
"""
# A plain node vector is validated here, once per call; `SpectralNodes` once per table.
absco_spectral_stencil(scheme::AbstractSpectralInterpolation, nodes::AbstractVector{Float64},
                       ν::AbstractVector{Float64}, ::Type{FT}) where FT =
    absco_spectral_stencil(scheme,SpectralNodes(nodes),ν,FT)
# A scheme implements the `SpectralNodes` method; without one this is a MethodError.
absco_spectral_stencil(scheme::AbstractSpectralInterpolation, nodes::SpectralNodes,
                       ν::AbstractVector{Float64}, ::Type{FT}) where FT =
    throw(MethodError(absco_spectral_stencil,(scheme,nodes,ν,FT)))

function absco_spectral_stencil(::LinearSpectralInterpolation, nodes::SpectralNodes,
                                ν::AbstractVector{Float64}, ::Type{FT}) where FT
    _check_stencil_inputs(nodes,ν,LINEAR_STENCIL_MIN_NODES,"a linear stencil")
    return LinearSpectralStencil(_absco_spectral_stencil(nodes.ν,ν,FT)...)
end

function _check_stencil_inputs(nodes::SpectralNodes,ν,minimum_nodes,name)
    length(nodes) >= minimum_nodes ||
        throw(ArgumentError("$name needs at least $minimum_nodes table nodes"))
    all(isfinite,ν) || throw(ArgumentError("wavenumbers must be finite"))
    return nothing
end

function absco_spectral_stencil(::CatmullRomSpectralInterpolation, spectral::SpectralNodes,
                                ν::AbstractVector{Float64}, ::Type{FT}) where FT
    _check_stencil_inputs(spectral,ν,CATMULL_ROM_STENCIL_NODES,"a Catmull–Rom stencil")
    nodes = spectral.ν
    n = length(nodes)
    # Brackets with both neighbours: k from 1 + left reach to n - 1 - right reach.
    first_bracket, last_bracket = 1 + CATMULL_ROM_LEFT_REACH, n - 1 - CATMULL_ROM_RIGHT_REACH
    lower = zeros(Int32,length(ν))
    weights = zeros(FT,CATMULL_ROM_STENCIL_NODES,length(ν))
    k = first_bracket
    checked = 0
    for (i,x) in enumerate(ν)
        first(nodes) <= x <= last(nodes) || continue
        nodes[first_bracket] <= x <= nodes[last_bracket+1] ||
            throw(ArgumentError("a Catmull–Rom stencil needs $CATMULL_ROM_LEFT_REACH table node below and " *
                                "$CATMULL_ROM_RIGHT_REACH above the bracket of every query; $x cm⁻¹ lies in the " *
                                "first or last bracket of the table nodes $(first(nodes))–$(last(nodes)) cm⁻¹"))
        k = clamp(spectral_lower(nodes,x,k),first_bracket,last_bracket)
        if k != checked
            _crosses_gap(spectral,k-CATMULL_ROM_LEFT_REACH:k+CATMULL_ROM_RIGHT_REACH) &&
                throw(ArgumentError("a Catmull–Rom stencil at $x cm⁻¹ would read across a gap in the table nodes"))
            checked = k
        end
        lower[i] = Int32(k)
        t = (x - nodes[k]) / (nodes[k+1] - nodes[k])
        for (j,w) in enumerate(_catmull_rom_weights(nodes,k,t))
            weights[j,i] = FT(w)
        end
    end
    return CatmullRomSpectralStencil(lower,weights)
end

# Weights of a node's Bessel tangent on its left neighbour, itself and its
# right neighbour, at node spacings `left` and `right`: the slope of the
# parabola through the three nodes, exact for quadratics.
function _bessel_tangent_weights(left, right)
    outer = left + right
    below = -right / (left * outer)
    above = left / (right * outer)
    return below, -(below + above), above
end

# Weights of the nodes k-1:k+2 of the cubic Hermite interpolant with Bessel
# tangents at fraction `t` of the bracket [nodes[k], nodes[k+1]], in Float64.
function _catmull_rom_weights(nodes, k, t)
    before, width, after = nodes[k]-nodes[k-1], nodes[k+1]-nodes[k], nodes[k+2]-nodes[k+1]
    a0, a1, a2 = _bessel_tangent_weights(before,width)   # tangent at nodes[k]
    b1, b2, b3 = _bessel_tangent_weights(width,after)    # tangent at nodes[k+1]
    left, left_tangent = evalpoly(t,HERMITE_LEFT_VALUE), width * evalpoly(t,HERMITE_LEFT_TANGENT)
    right, right_tangent = evalpoly(t,HERMITE_RIGHT_VALUE), width * evalpoly(t,HERMITE_RIGHT_TANGENT)
    return (left_tangent * a0,
            left + left_tangent * a1 + right_tangent * b1,
            right + left_tangent * a2 + right_tangent * b2,
            right_tangent * b3)
end
absco_spectral_stencil(scheme::AbstractSpectralInterpolation, lut::AbscoLUT, ν::AbstractVector{Float64}) =
    absco_spectral_stencil(scheme,absco_node_wavenumbers(lut),ν,eltype(lut))

"""
    batch_stencils(stencils, nquery = longest query grid) -> AbstractSpectralStencil

One stencil whose column `j` holds the single-grid stencil `stencils[j]`,
padded to `nquery` queries that lie outside the table (value zero), so a
kernel evaluates query `i` of grid `j` with `stencil_value(value, stencil, i, j)`.
The padding has `lower = 0` (and zero weights). [`batch_stencils!`](@ref)
writes the same batch into reused storage.
"""
function batch_stencils end

"""
    StencilBatchStorage{FT}()

Reusable host vectors for the batches of [`batch_stencils!`](@ref): the
lower node indices (`Int32`) and the weights in the table's value type `FT`.
They grow when a batch needs more and are never shrunk. Give each task that
batches stencils concurrently its own storage.
"""
struct StencilBatchStorage{FT}
    lower::Vector{Int32}
    weights::Vector{FT}
end
StencilBatchStorage{FT}() where FT = StencilBatchStorage{FT}(Int32[],FT[])

"""
    batch_stencils!(storage::StencilBatchStorage, stencils, nquery = longest query grid) -> AbstractSpectralStencil

The batch of [`batch_stencils`](@ref), equal value for value, with arrays
that are the leading parts of the vectors of `storage` (reshaped contiguous
views) instead of new arrays. The padding of every column is written again on
each call, so no value of an earlier batch remains. The batch is valid until
`storage` is used again; `Adapt.adapt` moves it to a device as any stencil.
"""
function batch_stencils! end

# The leading `prod(dims)` elements of `v` as an array of `dims`, growing `v` when it is shorter.
function leading_array(v::Vector, dims::Dims)
    n = prod(dims)
    length(v) < n && resize!(v,n)
    return reshape(view(v,1:n),dims)
end

_check_batch(stencils,nquery) =
    all(s -> length(s.lower) <= nquery,stencils) || throw(ArgumentError("a stencil has more than $nquery queries"))

# Copy each stencil into its column and write the padding below it.
function _fill_linear_batch!(lower, fraction, stencils)
    for (j,s) in enumerate(stencils)
        n = length(s.lower)
        copyto!(view(lower,1:n,j),s.lower)
        fill!(view(lower,n+1:size(lower,1),j),zero(Int32))
        copyto!(view(fraction,1:n,j),s.fraction)
        fill!(view(fraction,n+1:size(fraction,1),j),zero(eltype(fraction)))
    end
    return LinearSpectralStencil(lower,fraction)
end
function _fill_catmull_rom_batch!(lower, weights, stencils)
    for (j,s) in enumerate(stencils)
        n = length(s.lower)
        copyto!(view(lower,1:n,j),s.lower)
        fill!(view(lower,n+1:size(lower,1),j),zero(Int32))
        copyto!(view(weights,:,1:n,j),s.weights)
        fill!(view(weights,:,n+1:size(weights,2),j),zero(eltype(weights)))
    end
    return CatmullRomSpectralStencil(lower,weights)
end

const SingleLinearStencils{FT} = AbstractVector{<:LinearSpectralStencil{FT,<:AbstractVector}}
const SingleCatmullRomStencils{FT} = AbstractVector{<:CatmullRomSpectralStencil{FT,<:AbstractVector}}
_longest(stencils) = maximum(s -> length(s.lower),stencils;init=0)

function batch_stencils(stencils::SingleLinearStencils{FT}, nquery::Integer=_longest(stencils)) where FT
    _check_batch(stencils,nquery)
    return _fill_linear_batch!(Matrix{Int32}(undef,nquery,length(stencils)),Matrix{FT}(undef,nquery,length(stencils)),stencils)
end
function batch_stencils!(storage::StencilBatchStorage{FT}, stencils::SingleLinearStencils{FT},
                         nquery::Integer=_longest(stencils)) where FT
    _check_batch(stencils,nquery)
    dims = (Int(nquery),length(stencils))
    return _fill_linear_batch!(leading_array(storage.lower,dims),leading_array(storage.weights,dims),stencils)
end

function batch_stencils(stencils::SingleCatmullRomStencils{FT}, nquery::Integer=_longest(stencils)) where FT
    _check_batch(stencils,nquery)
    return _fill_catmull_rom_batch!(Matrix{Int32}(undef,nquery,length(stencils)),
                                    Array{FT}(undef,CATMULL_ROM_STENCIL_NODES,nquery,length(stencils)),stencils)
end
function batch_stencils!(storage::StencilBatchStorage{FT}, stencils::SingleCatmullRomStencils{FT},
                         nquery::Integer=_longest(stencils)) where FT
    _check_batch(stencils,nquery)
    lower = leading_array(storage.lower,(Int(nquery),length(stencils)))
    weights = leading_array(storage.weights,(CATMULL_ROM_STENCIL_NODES,Int(nquery),length(stencils)))
    return _fill_catmull_rom_batch!(lower,weights,stencils)
end

"""
    stencil_value(value, stencil::LinearSpectralStencil, I...)

Value at query `I` of the stencil: zero outside the table, `value(k)` on node
`k` (fraction zero, so a one-node band suffices) and otherwise `(1 - f) *
value(k) + f * value(k + 1)` with `k = lower[I]` and `f = fraction[I]`.
`value` maps an `Int32` table node index to its value in the fraction type;
the function runs inside device kernels and propagates `@inbounds`.
"""
Base.@propagate_inbounds function stencil_value(value, stencil::LinearSpectralStencil, I...)
    k = stencil.lower[I...]
    f = stencil.fraction[I...]
    iszero(k) && return zero(f)
    a = value(k)
    iszero(f) && return a
    return (one(f) - f) * a + f * value(k + one(k))
end

"""
    stencil_value(value, stencil::CatmullRomSpectralStencil, I...)

Value at query `I` of the stencil: zero outside the table, and otherwise
`Σⱼ weights[j, I] * value(k - 2 + j)` for `j = 1:4` with `k = lower[I]`,
accumulated in that order with `muladd`. Runs inside device kernels and
propagates `@inbounds`, like the linear method.
"""
Base.@propagate_inbounds function stencil_value(value, stencil::CatmullRomSpectralStencil, I...)
    k = stencil.lower[I...]
    total = zero(eltype(stencil.weights))
    iszero(k) && return total
    first_node = k - Int32(CATMULL_ROM_LEFT_REACH) - one(k)
    for j in Base.OneTo(CATMULL_ROM_STENCIL_NODES)
        total = muladd(stencil.weights[j,I...],value(first_node + Int32(j)),total)
    end
    return total
end

"""
    stencil_node_range(stencil) -> UnitRange{Int}

Table nodes read by [`stencil_value`](@ref) for every query of `stencil`
(vector or matrix), empty when every query lies outside the table. Node sums
over this range, from [`weighted_absco_node_sums!`](@ref), suffice to
interpolate every query.
"""
function stencil_node_range(stencil::LinearSpectralStencil)
    lo, hi = typemax(Int32), zero(Int32)
    for (k,f) in zip(_host_array(stencil.lower),_host_array(stencil.fraction))
        iszero(k) && continue
        lo, hi = min(lo,k), max(hi,iszero(f) ? k : k + one(k))
    end
    return iszero(hi) ? (1:0) : (Int(lo):Int(hi))
end

function stencil_node_range(stencil::CatmullRomSpectralStencil)
    lo, hi = typemax(Int32), zero(Int32)
    for k in _host_array(stencil.lower)
        iszero(k) && continue
        lo, hi = min(lo,k - Int32(CATMULL_ROM_LEFT_REACH)), max(hi,k + one(k) + Int32(CATMULL_ROM_RIGHT_REACH))
    end
    return iszero(hi) ? (1:0) : (Int(lo):Int(hi))
end

"""
    stencil_query_count(stencil) -> Int

Number of queries of the single-grid `stencil`, which is the number of output
rows (the kernel range per node-sum column) of [`interpolate_node_sums!`](@ref).
Batched stencils from [`batch_stencils`](@ref) have no method, because their
queries are indexed per grid.
"""
function stencil_query_count end

stencil_query_count(stencil::LinearSpectralStencil{FT,<:AbstractVector}) where FT = length(stencil.lower)
stencil_query_count(stencil::CatmullRomSpectralStencil{FT,<:AbstractVector}) where FT = length(stencil.lower)


# Host arrays are read in place; device arrays are copied to the host once.
_host_array(x::Array) = x
_host_array(x::AbstractArray) = Array(x)

# Stencil of `scheme` for the ascending wavenumbers `grid`, the table band
# whose node sums it reads (`band`, or the band it needs when `nothing`), and
# the node of the stencil's numbering held by row 1 of those sums. The linear
# stencil brackets within the band and keeps the stored node type, as every
# other linear lookup of this package. Other schemes read nodes beyond the
# bracket, so they are built against the whole validated table (`nodes`, a
# `SpectralNodes`): a gap next to the band edge throws as it does for every
# other caller, and indices count from the first table node.
function _absco_band_stencil(::LinearSpectralInterpolation,lut,nodes,band,grid,::Type{FT}) where FT
    band = something(band,_absco_bracketing_range(lut.ν,first(grid),last(grid)))
    return LinearSpectralStencil(_absco_spectral_stencil(view(lut.ν,band),grid,FT)...), band, 1
end
function _absco_band_stencil(scheme,lut,nodes,band,grid,::Type{FT}) where FT
    # Without a band, the grid must lie inside the table, as for the linear stencil.
    isnothing(band) && _absco_check_grid(nodes,lut,first(grid),last(grid))
    stencil = absco_spectral_stencil(scheme,_spectral_nodes(nodes,lut),_float64_vector(grid),FT)
    band = something(band,stencil_node_range(stencil))
    return stencil, band, first(band)
end
# Validated nodes were scanned for gaps once, so only the ends are compared
# (the stencil then rejects gaps); other nodes get the full bracketing check.
_absco_check_grid(nodes::SpectralNodes,lut,lower,upper) = _absco_check_coverage(nodes.ν,lower,upper)
_absco_check_grid(nodes,lut,lower,upper) = _absco_bracketing_range(lut.ν,lower,upper)
_spectral_nodes(::Nothing,lut) = SpectralNodes(lut.ν)
_spectral_nodes(nodes,lut) = SpectralNodes(nodes)
# The grid as Float64 values, copied only when it holds another type.
_float64_vector(x::AbstractVector{Float64}) = x
_float64_vector(x::AbstractVector) = Vector{Float64}(x)

# A host or device array on `backend`, and whether it is a temporary copy.
function _on_backend(backend, x::AbstractArray)
    typeof(KernelAbstractions.get_backend(x)) === typeof(backend) && return x, false
    copy = KernelAbstractions.allocate(backend,eltype(x),size(x))
    copyto!(copy,x)
    return copy, true
end

# Adapt.jl adaptor that moves every array of a structure to `backend` with
# `_on_backend`, in both directions, keeping arrays already there. It records
# the temporary copies, of mixed array types, in a host-side list so that the
# caller frees them after a launch; the list never reaches a kernel.
struct _BackendCopier{B}
    backend::B
    copies::Vector{AbstractArray}
end
_BackendCopier(backend) = _BackendCopier(backend,AbstractArray[])

function Adapt.adapt_storage(to::_BackendCopier, x::AbstractArray)
    moved, copied = _on_backend(to.backend,x)
    copied && push!(to.copies,moved)
    return moved
end

@kernel function _interpolate_node_sums!(out, stencil, @Const(sums), shift)
    i,c = @index(Global,NTuple)
    @inbounds out[i,c] = stencil_value(k -> sums[k-shift,c],stencil,i)
end

"""
    interpolate_node_sums!(out, stencil::AbstractSpectralStencil, sums, first_node) -> out

Interpolate the node sums `sums` (row 1 is table node `first_node`, one column
per layer sum) to the queries of the single-grid `stencil`, writing `out[i,c]`
for `i` in `1:stencil_query_count(stencil)`. It runs on the backend of `out`,
which `sums` must share; `Adapt.adapt` moves the stencil there, copying only
the arrays held elsewhere, and those copies are freed after the launch. `sums`
must cover [`stencil_node_range`](@ref). Any stencil type with the methods of
[`AbstractSpectralStencil`](@ref) works without a method of its own here.
"""
function interpolate_node_sums!(out::AbstractMatrix, stencil::AbstractSpectralStencil,
                                sums::AbstractMatrix, first_node::Integer)
    size(out,1) == stencil_query_count(stencil) || throw(DimensionMismatch("one output row per stencil query"))
    size(out,2) == size(sums,2) || throw(DimensionMismatch("one output column per node-sum column"))
    nodes = stencil_node_range(stencil)
    isempty(nodes) || first_node <= first(nodes) && last(nodes) <= first_node + size(sums,1) - 1 ||
        throw(ArgumentError("node sums do not cover the stencil's nodes $nodes"))
    backend = KernelAbstractions.get_backend(out)
    typeof(KernelAbstractions.get_backend(sums)) === typeof(backend) ||
        throw(ArgumentError("node sums and output on different backends"))
    isempty(out) && return out
    copier = _BackendCopier(backend)
    device_stencil = Adapt.adapt(copier,stencil)
    _interpolate_node_sums!(backend)(out,device_stencil,sums,Int32(first_node)-one(Int32);ndrange=size(out))
    foreach(KernelAbstractions.unsafe_free!,copier.copies)
    return out
end

"""
    weighted_absco_node_sums!(out, lut, corners, first_node) -> out

Evaluate every column of `corners` at the table nodes
`first_node:first_node+size(out,1)-1`, writing `out[i,c]` on the table's
architecture. Each sum is accumulated with compensated (Kahan) addition in the
table's value type, which keeps small signed corner contributions. `out` must
live on the table's device and have `ncorner_columns(corners)` columns, and
`corners` must come from a table with the same axes. The corner layout is
uploaded with 32-bit indices and freed after the launch.
"""
function weighted_absco_node_sums!(out::AbstractMatrix{FT}, lut::AbscoLUT{FT}, corners::AbscoCornerWeights{FT},
                                   first_node::Integer) where FT
    size(out,2) == ncorner_columns(corners) ||
        throw(DimensionMismatch("one output column per corner column"))
    corners.table == absco_axes_fingerprint(lut) ||
        throw(DimensionMismatch("corner weights of a table with other axes"))
    arch = lut.architecture
    typeof(KernelAbstractions.get_backend(out)) === typeof(devi(arch)) ||
        throw(ArgumentError("output is not on the table's architecture"))
    nν = size(lut.σ,1)
    1 <= first_node && first_node + size(out,1) - 1 <= nν ||
        throw(ArgumentError("node range outside the table"))
    isempty(out) && return out
    length(lut.σ) <= typemax(Int32) || throw(ArgumentError("table too large for 32-bit corner offsets"))
    AT = array_type(arch)
    starts, offsets, weights = AT(Int32.(corners.starts)), AT(Int32.(corners.offsets)), AT(corners.weights)
    _weighted_absco_nodes!(devi(arch))(out,lut.σ,starts,offsets,weights,Int32(first_node);ndrange=size(out))
    for temporary in (starts,offsets,weights)
        KernelAbstractions.unsafe_free!(temporary)
    end
    return out
end
