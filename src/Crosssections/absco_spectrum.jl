# An interval is a gap when it is wider than this multiple of its neighbours.
const ABSCO_GAP_RATIO = 2
# Neighbouring intervals compared on each side of a candidate gap.
const ABSCO_GAP_NEIGHBOURS = 2

# A concatenated source can contain several regularly sampled bands at
# different spacings. Compare interval `i` with the local spacings on either
# side, using the coarser band as reference when both sides are known. The
# first and last intervals are compared with their one known side, so a gap at
# either end of the node vector is flagged too.
function _absco_gap(ν, i)
    n = length(ν)
    1 <= i <= n-1 && n > 2 || return false
    spacing(j) = ν[j+1] - ν[j]
    # A missing side contributes zero, so `max` uses the other side alone.
    left = i > 1 ? minimum(spacing, max(1, i-ABSCO_GAP_NEIGHBOURS):i-1) : zero(spacing(i))
    right = i < n-1 ? minimum(spacing, i+1:min(n-1, i+ABSCO_GAP_NEIGHBOURS)) : zero(spacing(i))
    return spacing(i) > ABSCO_GAP_RATIO * max(left, right)
end

# Relative allowance, in units of eps, for range ends that a staged LUT
# rounded to its storage precision.
const ABSCO_COVERAGE_EPS = 4

# Whether the increasing nodes `ν` cover `[lower, upper]`; only the ends are
# read. Returns the end nodes as Float64.
function _absco_check_coverage(ν, lower, upper)
    isempty(ν) && throw(ArgumentError("ABSCO table has no spectral nodes"))
    firstν, lastν = Float64(first(ν)), Float64(last(ν))
    0 < firstν <= lastν < Inf || throw(ArgumentError("invalid ABSCO spectral nodes"))
    # The file stores the coordinates in Float64, but a staged LUT may
    # already have rounded them to its storage precision.
    FT = eltype(ν)
    (FT(lower) >= first(ν) || lower >= firstν - ABSCO_COVERAGE_EPS*eps(firstν)) &&
        (FT(upper) <= last(ν) || upper <= lastν + ABSCO_COVERAGE_EPS*eps(lastν)) ||
        throw(ArgumentError("requested wavenumber range is outside ABSCO coverage"))
    return firstν, lastν
end

# Include the two source nodes bracketing either endpoint so every requested
# point is interpolated against the original spectral grid, including edges.
function _absco_bracketing_range(ν, lower, upper)
    firstν, lastν = _absco_check_coverage(ν, lower, upper)
    lo = searchsortedlast(ν, clamp(lower, firstν, lastν))
    hi = searchsortedfirst(ν, clamp(upper, firstν, lastν))
    if length(ν) > 1
        spacing = minimum(i -> ν[i+1] - ν[i], 1:length(ν)-1)
        spacing > 0 || throw(ArgumentError("ABSCO spectral nodes must be strictly increasing"))
        # A band cut from a table ends wherever it was cut, so an end interval
        # of `ν` cannot tell a gap from the start of a coarser band. Linear
        # brackets judge interior intervals only; spectral stencils, which
        # validate `SpectralNodes`, also reject one-sided gaps at the ends.
        any(i -> _absco_gap(ν, i), max(lo, 2):min(hi-1, length(ν)-2)) &&
            throw(ArgumentError("requested wavenumber range crosses a gap in the ABSCO table"))
    end
    return lo:hi
end

function _absco_spectrum_bounds(lower, upper, coordinate)
    coordinate in (:wavelength_nm, :wavenumber_cm1) ||
        throw(ArgumentError("coordinate must be :wavelength_nm or :wavenumber_cm1"))
    lo, hi = Float64(lower), Float64(upper)
    isfinite(lo) && isfinite(hi) && 0 < lo < hi ||
        throw(ArgumentError("spectral bounds must be finite, positive and increasing"))
    νlo, νhi = coordinate === :wavelength_nm ? (1e7 / hi, 1e7 / lo) : (lo, hi)
    0 < νlo < νhi < Inf || throw(ArgumentError("invalid converted ABSCO wavenumber bounds"))
    return (lo, hi), (νlo, νhi)
end

struct AbscoSpectrum{L<:AbscoLUT}
    lut::L
    bounds::NTuple{2,Float64}
    coordinate::Symbol
    node_bounds_cm1::NTuple{2,Float64}
    source_path::Union{Nothing,String}
    version::Union{Nothing,VersionNumber}
end

struct FixedAbscoSpectrum{M<:AbscoSpectrum,S<:AbstractVector}
    model::M
    cross_section::S
end

function _absco_spectrum(lut, lower, upper, coordinate, source_path, version)
    bounds, (νlo, νhi) = _absco_spectrum_bounds(lower, upper, coordinate)
    ν = lut.ν isa Vector ? lut.ν : Array(lut.ν)
    indices = _absco_bracketing_range(ν, νlo, νhi)
    band = if length(indices) == length(ν)
        lut
    else
        AbscoLUT(lut.mol, lut.iso, lut.ν[indices], lut.p, lut.T, lut.vmr,
                 lut.σ[indices, :, :, :], lut.architecture)
    end
    node_bounds = (Float64(ν[first(indices)]), Float64(ν[last(indices)]))
    return AbscoSpectrum(band, bounds, coordinate, node_bounds, source_path, version)
end

"""
    generate_absorption_cross_section(lut::AbscoLUT, lower, upper; coordinate=:wavelength_nm)
    generate_absorption_cross_section(path, lower, upper; coordinate=:wavelength_nm, FT=Float64,
                                      version=nothing, kwargs...)
    generate_absorption_cross_section(gas, version, lower, upper; directory,
                                      coordinate=:wavelength_nm, FT=Float64, kwargs...)

Prepare a reusable ABSCO cross-section callable covering one continuous band.
With `coordinate=:wavelength_nm`, the bounds and query use vacuum wavelength
in nm. With `coordinate=:wavenumber_cm1`, both use vacuum wavenumber in cm⁻¹.
The band retains the original ABSCO spectral nodes and linear interpolation.
Queries outside its requested bounds throw `DomainError`.

Evaluate `model(x, pressure_hpa, temperature_k; vmr=0)` for scalar or vector
`x`, or compute a fixed-state spectrum once with
`σ = model(pressure_hpa, temperature_k; vmr=0)` and evaluate `σ(x)` repeatedly.
Results are in cm² molecule⁻¹. Interpolation and clamping in pressure, each
pressure's own temperature axis, and H₂O broadener mole fraction follow
[`compute_cross_section`](@ref) for [`AbscoLUT`](@ref). Vector results live on
the table's architecture. Pass host coordinate vectors for the usual query path.
Dense device coordinate vectors are copied to the host for bounds validation
and unit conversion. Scalar results are returned to the host. Broadcast over
host coordinates with `σ.(x)`.

The file overload reads only the band and its endpoint brackets and requires
`using NCDatasets`. For the gas-name overload, pass the directory of the local
ABSCO release. For example, `gas=:CO2, version=v"5.2"` or `version="5.2"` locates
`co2_v52.hdf`. The version denotes the distribution release, and source path
and release are available via `model.source_path` and `model.version`.
File keywords such as `architecture`, `broadener_vmr`, and `scale` are
forwarded to [`read_absco`](@ref).

To reuse the same band across orbits, persist the multi-state `model.lut` with
[`save_absco_lut`](@ref) and pass the [`load_absco_lut`](@ref) result to this
function. Record source and release with the saved product. A fixed-state
spectrum applies only to its supplied pressure, temperature and broadener.
"""
function generate_absorption_cross_section(lut::AbscoLUT, lower::Real, upper::Real;
                                           coordinate::Symbol=:wavelength_nm)
    return _absco_spectrum(lut, lower, upper, coordinate, nothing, nothing)
end

function generate_absorption_cross_section(path::AbstractString, lower::Real, upper::Real;
                                           coordinate::Symbol=:wavelength_nm,
                                           FT::Type{<:AbstractFloat}=Float64,
                                           version::Union{Nothing,VersionNumber}=nothing,
                                           kwargs...)
    _, limits = _absco_spectrum_bounds(lower, upper, coordinate)
    path = abspath(path)
    lut = read_absco(path; FT, wavenumber_range=limits, bracket_wavenumber=true, kwargs...)
    return _absco_spectrum(lut, lower, upper, coordinate, path, version)
end

function generate_absorption_cross_section(gas::Union{Integer,Symbol,AbstractString},
                                           release::Union{VersionNumber,AbstractString}, lower::Real, upper::Real;
                                           directory::AbstractString, kwargs...)
    version = release isa VersionNumber ? release : VersionNumber(release)
    isempty(version.prerelease) && isempty(version.build) ||
        throw(ArgumentError("pass the ABSCO file path directly for a release with suffixes"))
    molecule = resolve_molecule(gas)
    species = lowercase(String(molecule_symbol(molecule)))
    revision = version.patch == 0 ? "" : string(version.patch)
    path = joinpath(directory, species * "_v$(version.major)$(version.minor)$(revision).hdf")
    model = generate_absorption_cross_section(path, lower, upper; version, kwargs...)
    model.lut.mol == molecule ||
        throw(ArgumentError("ABSCO molecule $(model.lut.mol) does not match requested gas $gas"))
    return model
end

function (model::AbscoSpectrum)(pressure_hpa::Real, temperature_k::Real; vmr::Real=0)
    isfinite(pressure_hpa) && pressure_hpa > 0 && isfinite(temperature_k) && temperature_k > 0 ||
        throw(ArgumentError("pressure and temperature must be finite and positive"))
    0 <= vmr <= 1 || throw(ArgumentError("H₂O broadener VMR must be in [0, 1]"))
    lut = model.lut
    σ = compute_cross_section(lut, lut.ν, pressure_hpa, temperature_k; vmr)
    return FixedAbscoSpectrum(model, σ)
end

function _absco_query_wavenumber(model::AbscoSpectrum, x)
    lo, hi = model.bounds
    lo <= x <= hi || throw(DomainError(x, "spectral query is outside the requested ABSCO band"))
    ν = model.coordinate === :wavelength_nm ? 1e7 / Float64(x) : Float64(x)
    return clamp(ν, model.node_bounds_cm1...)
end

function (spectrum::FixedAbscoSpectrum)(x::Real)
    model = spectrum.model
    lut = model.lut
    ν = _absco_query_wavenumber(model, x)
    if lut.architecture isa Architectures.CPU
        if _absco_host_bracketing(lut)
            lo,_,f = _bracket(lut.ν,ν)
            return _absco_stencil_value(spectrum.cross_section,lo,eltype(lut)(f),length(lut.ν))
        end
        return _interp_linear(lut.ν, spectrum.cross_section, eltype(lut)(ν))
    end
    return only(Array(_absco_resample(lut,spectrum.cross_section,[ν])))
end

_absco_host_coordinates(x::Union{Vector,AbstractRange}) = x
_absco_host_coordinates(x::AbstractVector) = Array(x)

function (spectrum::FixedAbscoSpectrum)(x::AbstractVector{<:Real})
    model = spectrum.model
    lut = model.lut
    ν = [_absco_query_wavenumber(model, value) for value in _absco_host_coordinates(x)]
    return _absco_resample(lut,spectrum.cross_section,ν)
end

function (model::AbscoSpectrum)(x::Union{Real,AbstractVector{<:Real}}, pressure_hpa::Real,
                               temperature_k::Real; vmr::Real=0)
    return model(pressure_hpa, temperature_k; vmr)(x)
end
