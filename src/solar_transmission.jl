using .Crosssections: spectral_lower
using DataInterpolations: CubicSpline, derivative
import TOML

const TOON_EDITION = "20240731"
const SOLAR_TRANSMISSION_FORMAT = "# atmospheric-absorption-solar-transmission-v1"
const SOLAR_INTERPOLATION = "natural_cubic_spline"

"""
    SolarTransmission

Bounded solar pseudo-transmittance interpolant. Call it with a scalar or vector
of spectral coordinates. The `coordinate` field is `:wavelength_nm` or
`:wavenumber_cm1`, and `grid` and `transmission` hold the ascending nodes and
values. `metadata` records synthesis and source provenance. Treat the tables as
read-only so the interpolant can be shared across threads.
"""
struct SolarTransmission{M<:NamedTuple}
    coordinate::Symbol
    grid::Vector{Float64}
    transmission::Vector{Float64}
    metadata::M
    slopes::Vector{Float64}
end

function solar_interpolant(coordinate, grid, transmission, metadata)
    all(isfinite, grid) && first(grid) > 0 &&
        all(i -> grid[i-1] < grid[i], 2:length(grid)) ||
        throw(ArgumentError("solar grid must be finite, positive and strictly increasing"))
    all(t -> isfinite(t) && t >= 0, transmission) ||
        throw(ArgumentError("solar transmittance nodes must be finite and nonnegative"))
    spline = CubicSpline(transmission, grid)
    # Store the spline slopes once so evaluations use read-only data, independent
    # of the interpolation library's mutable search-position cache.
    slopes = [derivative(spline, x) for x in grid]
    all(isfinite, slopes) || throw(ArgumentError("solar spline slopes must be finite"))
    return SolarTransmission(coordinate, grid, transmission, metadata, slopes)
end

function check_solar_coordinate(spectrum::SolarTransmission, x)
    grid = spectrum.grid
    first(grid) <= x <= last(grid) ||
        throw(DomainError(x, "solar spectrum covers [$(first(grid)), $(last(grid))] $(spectrum.coordinate)"))
    return nothing
end

function (spectrum::SolarTransmission)(x::Real)
    check_solar_coordinate(spectrum,x)
    i = searchsortedlast(spectrum.grid,x)
    return solar_spline_value(spectrum,x,i)
end

@inline function solar_spline_value(spectrum::SolarTransmission,x,i)
    grid = spectrum.grid
    @inbounds begin
        left = spectrum.transmission[i]
        x == grid[i] && return left
        right = spectrum.transmission[i+1]
        width = grid[i+1] - grid[i]
        t = (x - grid[i]) / width
        u = 1 - t
        value = u * left + t * right + t*u *
            ((1 - 2t) * (left - right) +
             width * (u*spectrum.slopes[i] - t*spectrum.slopes[i+1]))
        # Preserve genuine emission above unity and guard against negative cubic
        # overshoot if an explicitly coarse grid undersamples a deep line.
        return max(zero(value), value)
    end
end
(spectrum::SolarTransmission)(x::AbstractVector{<:Real}) = map(spectrum, x)

"""
    solar_transmittance!(out, spectrum::SolarTransmission, coordinates)

Evaluate the solar spline at each coordinate into a caller-owned vector.
Coordinates use the spline's units and can be supplied as an iterator with a
known length. Successive queries reuse the preceding spectral bracket.
Spline arithmetic uses the original node precision before storing in `out`.
"""
function solar_transmittance!(out::AbstractVector, spectrum::SolarTransmission, coordinates)
    length(out) == length(coordinates) || throw(DimensionMismatch("one output per spectral coordinate"))
    k = 1
    for (j,x) in zip(eachindex(out),coordinates)
        check_solar_coordinate(spectrum,x)
        k = spectral_lower(spectrum.grid,x,k)
        @inbounds out[j] = solar_spline_value(spectrum,x,k)
    end
    return out
end


solar_coordinate_units(coordinate) =
    coordinate === :wavelength_nm ? "nm" :
    coordinate === :wavenumber_cm1 ? "cm^-1" :
    throw(ArgumentError("solar coordinate must be :wavelength_nm or :wavenumber_cm1"))

function solar_source_version(version::Union{AbstractString,Integer,Symbol}, local_source)
    label = strip(string(version))
    isempty(label) && throw(ArgumentError("solar line-list version must not be empty"))
    label in ("2024", TOON_EDITION) && return TOON_EDITION
    isnothing(local_source) &&
        throw(ArgumentError("the available Toon download is version $TOON_EDITION; pass linelist for other editions"))
    return label
end

function solar_source(lines::ToonLineList)
    # Parsed lists cannot recover discarded record fields, so hash only the
    # numeric parameters passed to the calculation, in file order.
    contents = IOBuffer()
    for line in lines.lines
        println(contents, join((line.center, line.strength..., line.wing_width..., line.doppler_width...), '\t'))
    end
    return lines, bytes2hex(sha256(take!(contents))), "parsed_line_parameters"
end

function solar_source(path::AbstractString)
    bytes = read(path)
    lines = read_toon_lines(IOBuffer(bytes), endswith(lowercase(path), ".gz"))
    return lines, bytes2hex(sha256(bytes)), "file_bytes"
end

function solar_spacing(list, νmin, νmax, disk_fraction, line_margin)
    area = disk_fraction^2
    rotation = toon_disk_rotation(disk_fraction)
    step = 0.005
    for line in list.lines
        νmin - line_margin <= line.center < νmax + line_margin || continue
        strength = toon_disk_blend(line.strength, area)
        iszero(strength) && continue
        wing = toon_disk_blend(line.wing_width, area)
        doppler = toon_disk_blend(line.doppler_width, area)
        cutoff = toon_line_cutoff(strength, wing, doppler)
        line.center - cutoff <= νmax && νmin <= line.center + cutoff || continue
        step = min(step, hypot(doppler, rotation*line.center) / 8)
    end
    return step
end

"""
    generate_solar_transmission(version, lower, upper, disk_fraction=1;
        coordinate=:wavelength_nm, spacing=nothing, linelist=nothing, line_margin=Inf)

Synthesize a continuum-normalized Toon solar spectrum once and return a callable
[`SolarTransmission`](@ref) for the closed interval `[lower, upper]`. Use
`:wavelength_nm` for vacuum wavelength in nm, or `:wavenumber_cm1` for vacuum
wavenumber in cm⁻¹. Bounds, queries and any explicit maximum grid spacing use
that coordinate. The grid includes both endpoints. Out-of-range queries throw
`DomainError`.

Use `2024` or `"20240731"` for the pinned JPL catalog. Supply a local `.108` /
`.108.gz` path or a parsed [`ToonLineList`](@ref) through `linelist` for offline
use or another edition. `disk_fraction` is the fraction of the solar diameter
viewed (0 for disk center, 1 for the full disk). `line_margin` is in cm⁻¹ and is
passed to [`solar_transmittance`](@ref).

By default the maximum spacing in wavenumber is 0.005 cm⁻¹ or one eighth of the
narrowest Doppler width including rotation among lines reaching the requested
interval, whichever is smaller. For
wavelength sampling the limit is converted at the lower wavelength bound.
Use a smaller `spacing` if required for the desired spectral accuracy.
"""
function generate_solar_transmission(version, lower::Real, upper::Real, disk_fraction::Real=1;
                                     coordinate::Symbol=:wavelength_nm, spacing::Union{Nothing,Real}=nothing,
                                     linelist::Union{Nothing,AbstractString,ToonLineList}=nothing, line_margin::Real=Inf)
    solar_coordinate_units(coordinate)
    lo, hi = Float64(lower), Float64(upper)
    0 < lo < hi < Inf || throw(ArgumentError("solar bounds must be finite, positive and increasing"))
    0 <= disk_fraction <= 1 || throw(ArgumentError("disk_fraction must be between 0 and 1"))
    line_margin > 0 || throw(ArgumentError("line_margin must be positive"))
    f, margin = Float64(disk_fraction), Float64(line_margin)
    version = solar_source_version(version, linelist)
    in_wavelength = coordinate === :wavelength_nm
    νmin, νmax = in_wavelength ? (1e7/hi, 1e7/lo) : (lo, hi)
    0 < νmin < νmax < Inf || throw(ArgumentError("solar wavenumber bounds must be representable in Float64"))
    if !isnothing(spacing)
        0 < Float64(spacing) < Inf || throw(ArgumentError("solar spacing must be finite and positive"))
    end
    lines, source_sha256, source_hash_kind = solar_source(isnothing(linelist) ? fetch_toon_lines() : linelist)
    step = if isnothing(spacing)
        step_cm1 = solar_spacing(lines, νmin, νmax, f, margin)
        in_wavelength ? (lo / νmax) * step_cm1 : step_cm1
    else
        Float64(spacing)
    end
    required_intervals = (hi-lo) / step
    0 < step && required_intervals < typemax(Int)-1 ||
        throw(ArgumentError("solar spacing produces too many samples"))
    intervals = max(2, ceil(Int, required_intervals))
    (hi-lo) / intervals >= eps(hi)/2 ||
        throw(ArgumentError("solar spacing is too small for distinct Float64 grid nodes"))
    grid = collect(range(lo, hi; length=intervals+1))
    ν = in_wavelength ? [1e7/x for x in Iterators.reverse(grid)] : grid
    transmission = solar_transmittance(lines, ν; disk_fraction=f, line_margin=margin)
    in_wavelength && reverse!(transmission)
    selected_spacing = (hi-lo)/intervals
    metadata = (; version, source_sha256, source_hash_kind, disk_fraction=f, spacing=selected_spacing,
                line_margin=margin, interpolation=SOLAR_INTERPOLATION)
    return solar_interpolant(coordinate, grid, transmission, metadata)
end

"""
    save_solar_transmission(path, spectrum::SolarTransmission)

Write a portable UTF-8 table of spectral nodes and transmittance with a TOML
comment header carrying the source hash, edition, diameter fraction, coordinate,
coverage, nominal spacing and interpolation. Return `path`. Use
[`load_solar_transmission`](@ref) to rebuild the spline without line synthesis.
"""
function save_solar_transmission(path::AbstractString, spectrum::SolarTransmission)
    destination = abspath(path)
    metadata = Dict{String,Any}(string(k) => v for (k,v) in pairs(spectrum.metadata))
    metadata["coordinate"] = string(spectrum.coordinate)
    metadata["units"] = solar_coordinate_units(spectrum.coordinate)
    metadata["lower"] = first(spectrum.grid)
    metadata["upper"] = last(spectrum.grid)
    metadata["samples"] = length(spectrum.grid)
    header = IOBuffer()
    TOML.print(header, metadata; sorted=true)
    seekstart(header)
    mktemp(dirname(destination)) do tmp, io
        println(io, SOLAR_TRANSMISSION_FORMAT)
        for line in eachline(header)
            println(io, "# ", line)
        end
        println(io, "# nodes")
        for (x,y) in zip(spectrum.grid, spectrum.transmission)
            println(io, x, '\t', y)
        end
        close(io)
        Base.Filesystem.rename(tmp, destination)
    end
    return path
end

"""
    load_solar_transmission(path) -> SolarTransmission
    load_solar_transmission(io::IO) -> SolarTransmission

Load nodes written by [`save_solar_transmission`](@ref) and rebuild their cubic
interpolant. The original line list and network access are unnecessary.
"""
load_solar_transmission(path::AbstractString) = open(load_solar_transmission, path)

function load_solar_transmission(io::IO)
    readline(io) == SOLAR_TRANSMISSION_FORMAT ||
        throw(ArgumentError("unrecognized solar transmission file format"))
    header = IOBuffer()
    while true
        eof(io) && throw(ArgumentError("solar transmission header is incomplete"))
        line = readline(io)
        line == "# nodes" && break
        startswith(line, "# ") || throw(ArgumentError("invalid solar transmission header"))
        println(header, SubString(line, 3))
    end
    record = TOML.parse(String(take!(header)))
    required = ("coordinate", "units", "version", "source_sha256", "source_hash_kind", "disk_fraction",
                "spacing", "line_margin", "interpolation", "samples", "lower", "upper")
    all(key -> haskey(record, key), required) || throw(ArgumentError("solar transmission metadata is incomplete"))
    record["coordinate"] isa String || throw(ArgumentError("invalid solar coordinate"))
    coordinate = Symbol(record["coordinate"])
    record["units"] == solar_coordinate_units(coordinate) || throw(ArgumentError("solar coordinate and units disagree"))
    version, source_sha256, source_hash_kind = record["version"], record["source_sha256"], record["source_hash_kind"]
    version isa String && !isempty(version) && source_sha256 isa String && occursin(r"^[0-9a-f]{64}$", source_sha256) &&
        source_hash_kind in ("file_bytes", "parsed_line_parameters") ||
        throw(ArgumentError("invalid solar transmission source provenance"))
    disk_fraction, spacing, line_margin = record["disk_fraction"], record["spacing"], record["line_margin"]
    disk_fraction isa Real && 0 <= disk_fraction <= 1 && spacing isa Real && 0 < spacing < Inf &&
        line_margin isa Real && line_margin > 0 || throw(ArgumentError("invalid solar synthesis parameters"))
    interpolation = record["interpolation"]
    interpolation == SOLAR_INTERPOLATION || throw(ArgumentError("unsupported solar interpolation method"))
    grid, transmission = Float64[], Float64[]
    for line in eachline(io)
        separator = findfirst(==('\t'), line)
        isnothing(separator) && throw(ArgumentError("expected two columns in solar transmission table"))
        x = tryparse(Float64, SubString(line, firstindex(line), prevind(line, separator)))
        y = tryparse(Float64, SubString(line, nextind(line, separator)))
        (isnothing(x) || isnothing(y)) && throw(ArgumentError("invalid number in solar transmission table"))
        push!(grid, x)
        push!(transmission, y)
    end
    record["samples"] == length(grid) >= 3 &&
        record["lower"] == first(grid) && record["upper"] == last(grid) ||
        throw(ArgumentError("solar transmission nodes do not match the declared coverage"))
    uniform = range(first(grid), last(grid); length=length(grid))
    nominal_spacing = (last(grid)-first(grid))/(length(grid)-1)
    isapprox(spacing, nominal_spacing; rtol=8eps(Float64)) &&
        all(i -> abs(grid[i]-uniform[i]) <= 4eps(uniform[i]), eachindex(grid)) ||
        throw(ArgumentError("solar transmission nodes do not match the declared spacing"))
    metadata = (; version, source_sha256, source_hash_kind, disk_fraction=Float64(disk_fraction),
                spacing=Float64(spacing), line_margin=Float64(line_margin), interpolation)
    return solar_interpolant(coordinate, grid, transmission, metadata)
end
