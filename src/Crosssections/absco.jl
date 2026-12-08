#=
ABSCO lookup table. AER's ABSCO files tabulate σ(ν, p, T, H₂O-broadener) on a grid whose temperature
nodes *slide with pressure* (T is stored per-pressure) and whose H₂O broadener VMR is a third axis.
Rather than resample onto a regular (p, T) cube — which wastes storage on the unphysical
(low-p/high-T) corners ABSCO never covers and loses exact recoverability — we keep the native grid
and interpolate at query time: bracket p, interpolate in each bracketing pressure's own T-axis, blend
in p and in the broadener VMR, then linear in ν. Querying at an original node returns the stored value
exactly. Read real ABSCO files with `read_absco` (needs NCDatasets). Like the other cross-section
models it is architecture-aware: the σ cube lives on `array_type(architecture)`, the blend is
an arch-generic broadcast and ν resampling uses KernelAbstractions. Mixed-precision spectral
coordinates stay on the host and queries return a cross-section array on the selected architecture.
=#

"""
    AbscoLUT{FT}

AER ABSCO tabulated cross-sections on their native grid: `σ[iν, ivmr, iT, ip]` [cm²/molecule] with
wavenumber nodes `ν` [cm⁻¹], ascending pressure nodes `p` [hPa], **per-pressure** temperature nodes
`T[iT, ip]` in K (the ABSCO temperature grid slides with pressure), and H₂O broadener VMR nodes `vmr`.
Query with `compute_cross_section(lut, grid, p, T; vmr, interp)`, interpolated in (p, T, vmr) and
linear in ν — querying at an original node is exact. The σ array lives on `architecture`. If the
wavenumbers have a different element type from σ, they stay on the host and only spectral bracket
indices and interpolation fractions are sent to the device. Build from a file with [`read_absco`](@ref).
"""
struct AbscoLUT{FT<:AbstractFloat,V<:AbstractVector{<:AbstractFloat},
                C<:AbstractArray{FT,4},A<:AbstractArchitecture} <: AbstractCrossSectionModel
    mol::Int
    iso::Int
    ν::V               # absolute wavenumber nodes [cm⁻¹]
    p::Vector{FT}      # pressure nodes [hPa], ascending (host — bracketed on host)
    T::Matrix{FT}      # T[iT, ip] temperature nodes [K] per pressure, ascending in iT (host)
    vmr::Vector{FT}    # H₂O broadener VMR nodes, ascending (host)
    σ::C               # σ[iν, ivmr, iT, ip] [cm²/molecule] (on the architecture)
    architecture::A
end

Base.eltype(::AbscoLUT{FT}) where {FT} = FT

"""
    AbscoLUT(mol, iso, ν, p, T, vmr, σ; architecture=default_architecture())

Assemble an [`AbscoLUT`](@ref), placing the cube `σ[iν, ivmr, iT, ip]` on `architecture`.
Wavenumbers with the same element type as σ also live on `architecture`. Wavenumbers of a different
type stay on the host for bracketing, like the per-pressure `T[iT, ip]`, `p` and broadener `vmr` axes.
"""
function AbscoLUT(mol::Integer, iso::Integer, ν::AbstractVector{VT}, p::AbstractVector{FT},
                  T::AbstractMatrix{FT}, vmr::AbstractVector{FT}, σ::AbstractArray{FT,4};
                  architecture::AbstractArchitecture = default_architecture()) where {VT<:AbstractFloat,FT}
    AT = array_type(architecture)
    nodes = Vector{VT}(ν)
    return AbscoLUT(Int(mol), Int(iso), VT === FT ? AT(nodes) : nodes, Vector{FT}(p), Matrix{FT}(T),
                    Vector{FT}(vmr), AT(σ), architecture)
end

_absco_host_bracketing(lut::AbscoLUT) = eltype(lut.ν) !== eltype(lut)

# Spectral indices and dimensionless fractions are independent of the layer.
# Preserve the stored node coordinates until after subtraction and division.
function _absco_spectral_stencil(ν, grid, ::Type{FT}) where {FT}
    lower = Vector{Int32}(undef,length(grid))
    fraction = Vector{FT}(undef,length(grid))
    first_node, last_node = first(ν), last(ν)
    @inbounds for (i,x) in enumerate(grid)
        if x < first_node || x > last_node
            lower[i], fraction[i] = Int32(0), zero(FT)
        else
            lo, _, f = _bracket(ν,x)
            lower[i], fraction[i] = Int32(lo), FT(f)
        end
    end
    return lower,fraction
end

@inline function _absco_stencil_value(values, lower, fraction, n)
    iszero(lower) && return zero(eltype(values))
    @inbounds begin
        a = values[lower]
        return n == 1 ? a : (1 - fraction) * a + fraction * values[lower+1]
    end
end

@kernel function _absco_stencil_resample!(out, @Const(lower), @Const(fraction), @Const(values))
    i = @index(Global)
    @inbounds out[i] = _absco_stencil_value(values,lower[i],fraction[i],length(values))
end

function _absco_resample(lut::AbscoLUT{FT}, values, grid) where {FT}
    _absco_host_bracketing(lut) || return _lut_resample(lut.architecture,lut.ν,values,grid)
    arch = lut.architecture
    AT = array_type(arch)
    out = AT{FT}(undef,length(grid))
    isempty(grid) && return out
    lower,fraction = _absco_spectral_stencil(lut.ν,_absco_host_coordinates(grid),FT)
    _absco_stencil_resample!(devi(arch))(out,AT(lower),AT(fraction),values;ndrange=length(grid))
    synchronize_if_gpu(arch)
    return out
end

# σ(ν) at (pressure node ip, broadener node kvi), interpolated in temperature between index it and
# it1 (fraction ft). `:cubic` uses a uniform 4-point Catmull-Rom in the T-index (ABSCO's per-pressure
# T nodes are equally spaced) — node-exact like linear but smooth; `:linear` is the two-node blend.
# Pure broadcast over (device) views, so it runs on CPU or GPU.
@inline function _absco_interp_T(σ::AbstractArray{FT,4}, ip::Int, kvi::Int, it::Int, it1::Int,
                                 ft::FT, interp::Symbol) where {FT}
    if interp === :cubic
        nT = size(σ, 3)
        y0 = @view σ[:, kvi, max(it - 1, 1), ip]
        y1 = @view σ[:, kvi, it, ip]
        y2 = @view σ[:, kvi, it1, ip]
        y3 = @view σ[:, kvi, min(it1 + 1, nT), ip]
        return @. y1 + ft * (FT(0.5) * (y2 - y0) +
                  ft * ((y0 - FT(2.5) * y1 + FT(2) * y2 - FT(0.5) * y3) +
                  ft * (FT(0.5) * (y3 - y0) + FT(1.5) * (y1 - y2))))
    else
        y1 = @view σ[:, kvi, it, ip]
        y2 = @view σ[:, kvi, it1, ip]
        return @. (1 - ft) * y1 + ft * y2
    end
end

# σ(ν) at pressure node ip and temperature T, blended over the broadener bracket (kv, kv1, fv).
function _absco_at_p(lut::AbscoLUT{FT}, ip::Int, T::FT, kv::Int, kv1::Int, fv::FT,
                     interp::Symbol) where {FT}
    Taxis = @view lut.T[:, ip]
    it, it1, ft = _bracket(Taxis, clamp(T, first(Taxis), last(Taxis)))
    σ0 = _absco_interp_T(lut.σ, ip, kv, it, it1, ft, interp)
    kv == kv1 && return σ0
    σ1 = _absco_interp_T(lut.σ, ip, kv1, it, it1, ft, interp)
    return @. (1 - fv) * σ0 + fv * σ1
end

"""
    compute_cross_section(lut::AbscoLUT, grid, pressure, temperature; vmr=0, interp=:linear) -> array

Cross-section [cm²/molecule] on `grid` [cm⁻¹] at `pressure` [hPa], `temperature` [K] and H₂O broadener
`vmr`, looked up from the ABSCO table: interpolated in pressure, in each bracketing pressure's own
temperature axis, and in the broadener VMR (all clamped to the tabulated range), then linear in ν (zero
outside the table's ν range). `interp` selects the **temperature** interpolation — `:linear` (default)
or `:cubic` (smooth Catmull-Rom); both are exact at nodes. Runs on the table's architecture and returns
an array there; querying on the table's own `ν` skips the ν resample.
"""
function compute_cross_section(
    lut::AbscoLUT{FT},
    grid::AbstractVector,
    pressure::Real,
    temperature::Real,
    ::PointSampling;
    vmr::Real=0,
    interp::Symbol=:linear,
) where {FT}
    jp, jp1, fp = _bracket(lut.p, clamp(FT(pressure), first(lut.p), last(lut.p)))
    kv, kv1, fv = _bracket(lut.vmr, clamp(FT(vmr), first(lut.vmr), last(lut.vmr)))
    T = FT(temperature)
    σlo = _absco_at_p(lut, jp, T, kv, kv1, fv, interp)
    if jp == jp1
        σν = σlo
    else
        σhi = _absco_at_p(lut, jp1, T, kv, kv1, fv, interp)
        σν = @. (1 - fp) * σlo + fp * σhi
    end
    grid === lut.ν && return σν
    return _absco_resample(lut,σν,grid)
end

function _sampling_architecture_result(model::AbscoLUT, values)
    return array_type(model.architecture)(values)
end

"""
    read_absco(path; scale=1.0, FT=Float32, architecture=default_architecture(),
               wavenumber_range=nothing, broadener_vmr=:all, bracket_wavenumber=false,
               exact_wavenumbers=false) -> AbscoLUT

Read an AER ABSCO `.hdf` file into an [`AbscoLUT`](@ref) on `architecture`. **Requires NCDatasets**
(`using NCDatasets` to enable it — the `.hdf` files are HDF5, which NCDatasets reads natively); the
method lives in a package extension so AtmosphericAbsorption's core stays NetCDF-free.

`wavenumber_range=(νmin, νmax)` reads only that continuous HDF5 slab, which is strongly recommended
for the disjoint CO₂ and H₂O files. A selection that crosses an internal spectral gap is rejected.
Set `bracket_wavenumber=true` to include the source nodes that bracket both requested endpoints
and require the full range to lie inside one continuous band.
`broadener_vmr=:all` retains the complete H₂O foreign-broadening axis; passing an exact tabulated VMR
(for example `0`) extracts only that node. `FT=Float32` keeps the table and its interpolation
arithmetic in single precision. Set `exact_wavenumbers=true` to keep the source Float64 wavenumbers
for host-side bracketing and use `FT` interpolation weights, including on `GPU()`.
"""
function read_absco end

const _OCO2_ABSCO_WINDOWS = (
    o2 = (12_000.0, 14_000.0),
    wco2 = (6_000.0, 7_000.0),
    sco2 = (4_500.0, 5_500.0),
)

"""
    read_oco2_absco(path, band; kwargs...) -> AbscoLUT

Read the continuous ABSCO window corresponding to OCO-2 `band`, one of `:o2`, `:wco2`, or `:sco2`.
The broad bounds select the complete window present in the source gas file, so the same helper works
for O₂, CO₂, and H₂O files. Keyword arguments are forwarded to [`read_absco`](@ref); in particular,
the default retains all H₂O foreign-broadener nodes and `architecture=GPU()` loads the result on CUDA.
"""
function read_oco2_absco(path::AbstractString, band::Symbol; kwargs...)
    hasproperty(_OCO2_ABSCO_WINDOWS, band) || throw(ArgumentError(
        "OCO-2 band must be :o2, :wco2, or :sco2; got $band",
    ))
    return read_absco(path; wavenumber_range=getproperty(_OCO2_ABSCO_WINDOWS, band), kwargs...)
end

"""
    save_absco_lut(path, lut)

Persist an [`AbscoLUT`](@ref) via Julia `Serialization`. Device arrays are copied to the host so the
file can be restored on either CPU or GPU. The format is tied to the writing Julia version.
"""
function save_absco_lut(path::AbstractString, lut::AbscoLUT)
    cpu = AbscoLUT(lut.mol, lut.iso, Array(lut.ν), lut.p, lut.T, lut.vmr, Array(lut.σ),
                   Architectures.CPU())
    open(io -> Serialization.serialize(io, cpu), path, "w")
end

"""
    load_absco_lut(path; architecture=nothing, FT=nothing, exact_wavenumbers=false) -> AbscoLUT

Restore an [`AbscoLUT`](@ref) written by [`save_absco_lut`](@ref). Pass `architecture` to select
CPU or GPU and `FT` to convert the table and thermodynamic axes. To load a Float64 LUT as
`FT=Float32` while preserving its original absolute spectral coordinates, pass
`exact_wavenumbers=true`. This option requires a stored Float64 wavenumber axis. If the saved
LUT already has wavenumbers of a different precision from its table, that axis is preserved.
"""
function load_absco_lut(path::AbstractString; architecture=nothing,
                        FT::Union{Nothing,Type{<:AbstractFloat}}=nothing, exact_wavenumbers::Bool=false)
    lut = open(Serialization.deserialize, path)
    if exact_wavenumbers && eltype(lut.ν) !== Float64
        throw(ArgumentError("exact_wavenumbers requires stored Float64 ABSCO wavenumbers"))
    end
    architecture === nothing && FT === nothing && return lut
    arch = something(architecture,lut.architecture)
    T = something(FT,eltype(lut))
    # Serialization already owns the dense host arrays in a standard CPU LUT.
    if T === eltype(lut) && arch isa Architectures.CPU && lut isa AbscoLUT &&
       lut.architecture isa Architectures.CPU && lut.ν isa Vector && lut.σ isa Array
        return lut
    end
    ν = Array(lut.ν)
    if !(exact_wavenumbers || _absco_host_bracketing(lut) || eltype(ν) === T)
        ν = T.(ν)
    end
    σ = lut.σ isa Array ? lut.σ : Array(lut.σ)
    T === eltype(lut) && return AbscoLUT(lut.mol,lut.iso,ν,lut.p,lut.T,lut.vmr,σ;architecture=arch)
    return AbscoLUT(lut.mol,lut.iso,ν,T.(lut.p),T.(lut.T),T.(lut.vmr),T.(σ);architecture=arch)
end
