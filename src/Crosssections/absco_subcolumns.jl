# Experimental reduction for linear ABSCO layers with fixed thermodynamic profiles.
# Spectral and thermodynamic interpolation are separable, so a weighted sum of
# layer optical depths can be formed at the native spectral nodes.
function _weighted_absco_endpoints(nodes,value)
    lo,hi,f = _bracket(nodes,clamp(eltype(nodes)(value),first(nodes),last(nodes)))
    return ((lo,1-f),(hi,f))
end

"""
    AbscoCornerWorkspace()

Reusable host storage for accumulating the thermodynamic corner weights of a
single ABSCO lookup. Give each concurrently prepared sounding its own workspace.
Returned corner weights own their storage and remain valid when it is reused.
"""
struct AbscoCornerWorkspace
    totals::Vector{Float64}
end
AbscoCornerWorkspace() = AbscoCornerWorkspace(Float64[])

corner_totals(::Nothing, dims) = zeros(Float64,dims)
function corner_totals(work::AbscoCornerWorkspace, dims)
    n = prod(dims)
    length(work.totals) < n && resize!(work.totals,n)
    used = view(work.totals,1:n)
    fill!(used,0.0)
    return reshape(used,dims)
end

function _weighted_absco_corners(lut::AbscoLUT{FT}, pressure, temperature, broadener, columns,
                                 workspace=nothing) where {FT}
    nν,nv,nt,np = size(lut.σ)
    weights = corner_totals(workspace,(nv,nt,np,size(columns,2)))
    @inbounds for layer in eachindex(pressure)
        for (ip,wp) in _weighted_absco_endpoints(lut.p,pressure[layer]),
            (it,wt) in _weighted_absco_endpoints(view(lut.T,:,ip),temperature[layer]),
            (iv,wv) in _weighted_absco_endpoints(lut.vmr,broadener[layer])
            corner = Float64(wp)*Float64(wt)*Float64(wv)
            for j in axes(columns,2)
                weights[iv,it,ip,j] += corner*columns[layer,j]
            end
        end
    end
    # Keep only the thermodynamic corners reached by each subcolumn.
    input = reshape(weights,nv*nt*np,size(columns,2))
    offsets, values = Int[], FT[]
    starts = Int[1]
    for j in axes(input,2)
        @inbounds for k in axes(input,1)
            w = FT(input[k,j])
            iszero(w) && continue
            push!(offsets,(k-1)*nν)
            push!(values,w)
        end
        push!(starts,length(values)+1)
    end
    return starts,offsets,values
end

@kernel function _weighted_absco_nodes!(out, @Const(table), @Const(starts), @Const(offsets),
                                         @Const(weights), first_node)
    i,j = @index(Global,NTuple)
    node = first_node+i-1
    value = zero(eltype(out))
    correction = zero(value)
    @inbounds for k in starts[j]:starts[j+1]-1
        # Compensated addition retains small signed contributions across corners.
        delta = weights[k] * table[node+offsets[k]] - correction
        updated = value + delta
        correction = (updated-value) - delta
        value = updated
    end
    @inbounds out[i,j] = value
end

# `spectral_interpolation` selects the stencil; a given `spectral_band` must
# include every node the stencil reads (`stencil_node_range`), else it throws.
# `spectral_nodes` may pass the table's validated `SpectralNodes`, which a
# stencil reading beyond its brackets otherwise builds from `lut.ν`. The
# stencils are built on the host, so `lut.ν` must be a host vector; the node
# sums run on the table's architecture.
function compute_absco_subcolumns(lut::AbscoLUT{FT},grid,pressure,temperature,broadener,columns;
                                  spectral_band::Union{Nothing,UnitRange{Int}}=nothing,
                                  spectral_interpolation=LinearSpectralInterpolation(),
                                  spectral_nodes=nothing) where {FT}
    lut.ν isa Vector || throw(ArgumentError("compute_absco_subcolumns reads the table wavenumbers on the host: build the AbscoLUT " *
        "with architecture=CPU(), or keep its wavenumbers on the host by giving them another float type than the cross " *
        "sections (Float64 wavenumbers with Float32 cross sections on a GPU)"))
    layers, count = size(columns)
    layers == length(pressure) == length(temperature) == length(broadener) ||
        throw(DimensionMismatch("each gas column needs pressure, temperature and broadener"))
    all(p -> isfinite(p) && p > 0,pressure) || throw(ArgumentError("invalid layer pressure"))
    all(t -> isfinite(t) && t > 0,temperature) || throw(ArgumentError("invalid layer temperature"))
    all(x -> isfinite(x) && 0 <= x <= 1,broadener) || throw(ArgumentError("invalid broadener profile"))
    all(isfinite,columns) || throw(ArgumentError("invalid signed subcolumn weights"))
    issorted(grid) && all(x -> isfinite(x) && x > 0,grid) ||
        throw(ArgumentError("expected increasing positive finite wavenumbers"))
    arch = lut.architecture
    AT = array_type(arch)
    out = AT{FT}(undef,length(grid),count)
    isempty(out) && return out
    stencil, band, first_node = _absco_band_stencil(spectral_interpolation,lut,spectral_nodes,spectral_band,grid,FT)
    isempty(band) && return fill!(out,zero(FT))
    starts,offsets,weights = _weighted_absco_corners(lut,pressure,temperature,broadener,columns)
    native = AT{FT}(undef,length(band),count)
    _weighted_absco_nodes!(devi(arch))(native,lut.σ,AT(starts),AT(offsets),AT(weights),first(band);
        ndrange=size(native))
    # Row 1 of `native` is table node `first(band)`, which is `first_node` in
    # the stencil's node numbering (from the band or from the table start).
    interpolate_node_sums!(out,stencil,native,first_node)
    synchronize_if_gpu(arch)
    return out
end
