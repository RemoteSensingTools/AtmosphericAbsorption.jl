using CodecZlib: GzipDecompressorStream

struct ToonSolarLine
    center::Float64
    strength::NTuple{2,Float64}
    wing_width::NTuple{2,Float64}
    doppler_width::NTuple{2,Float64}
end

toon_disk_blend(pair, area) = (1 - area) * pair[1] + area * pair[2]
toon_disk_rotation(f) = 3.95e-6 * f / sqrt(0.538 + 0.462 * f^2.5)
toon_line_cutoff(strength, wing_width, doppler_width) =
    sqrt(abs(2strength * (doppler_width + wing_width) / 1e-5))

"""
    ToonLineList(path)
    ToonLineList(io)

Read Toon's fixed-width `.108` solar line list, optionally gzip-compressed on disk.
An IO argument supplies uncompressed records. The two sets of empirical parameters
describe disk-center and disk-integrated sunlight. The line centers and widths
are in cm⁻¹. Signed strengths allow solar emission features.
"""
struct ToonLineList
    lines::Vector{ToonSolarLine}
end

Base.length(list::ToonLineList) = length(list.lines)

function ToonLineList(io::IO)
    lines = ToonSolarLine[]
    for (i, record) in enumerate(eachline(io))
        # Columns 1:70 are ASCII. The optional comments can contain non-UTF-8 bytes.
        ncodeunits(record) >= 70 || throw(ArgumentError("short Toon record on line $i"))
        mass = tryparse(Int, SubString(record, 1, 3))
        mass === nothing && throw(ArgumentError("invalid Toon molecular mass on line $i"))
        function field(lo, hi)
            value = tryparse(Float64, SubString(record, lo, hi))
            (isnothing(value) || !isfinite(value)) && throw(ArgumentError("invalid Toon field in columns $lo:$hi on line $i"))
            return value
        end
        center = field(4, 16)
        strength = (field(17, 25), field(26, 34))
        wing = (field(35, 43), field(44, 52))
        doppler = (field(53, 61), field(62, 70))
        center > 0 && min(wing...) >= 0 && min(doppler...) > 0 ||
            throw(ArgumentError("invalid Toon line center or width on line $i"))
        push!(lines, ToonSolarLine(center, strength, wing, doppler))
    end
    isempty(lines) && throw(ArgumentError("empty Toon line list"))
    return ToonLineList(lines)
end

function ToonLineList(path::AbstractString)
    open(path) do io
        return read_toon_lines(io, endswith(lowercase(path), ".gz"))
    end
end

function read_toon_lines(io, gzip)
    gzip || return ToonLineList(io)
    stream = GzipDecompressorStream(io)
    try
        return ToonLineList(stream)
    finally
        close(stream)
    end
end

"""
    solar_transmittance(lines::ToonLineList, wavenumber; disk_fraction=1.0, line_margin=Inf)

Compute Toon's dimensionless solar pseudo-transmittance on a strictly increasing
positive vacuum wavenumber grid (cm⁻¹). `disk_fraction` is the fraction of the
solar **diameter** viewed, from disk center (0) to the full disk (1). The spectrum
contains Fraunhofer structure before atmospheric transport or instrument convolution.
Multiply by a solar continuum if absolute spectral irradiance is required.

For the standard merged line list, GGG interpolates the strength and both widths
in squared disk fraction and adds solar rotation in quadrature to the Doppler
width. It sums empirical line optical depths before exponentiation. This
implementation retains GGG's strength-dependent wing cutoff for each line. By
default it includes distant lines whose wings reach the requested grid, as
when computing a wide solar atlas. Set `line_margin=90` (cm⁻¹) to reproduce
GGG's additional window-level cutoff for a particular subwindow.

Reference: [TCCON GGG solar_pts.f](https://github.com/TCCON/GGG/blob/main/src/comn/solar_pts.f).
"""
function solar_transmittance(list::ToonLineList, wavenumber::AbstractVector{<:Real};
                             disk_fraction::Real=1.0, line_margin::Real=Inf)
    0 <= disk_fraction <= 1 || throw(ArgumentError("disk_fraction must be between 0 and 1"))
    line_margin > 0 || throw(ArgumentError("line_margin must be positive"))
    isempty(wavenumber) && throw(ArgumentError("empty wavenumber grid"))
    Base.require_one_based_indexing(wavenumber)
    lo, hi = first(wavenumber), last(wavenumber)
    lo > 0 && isfinite(hi) && all(i -> wavenumber[i-1] < wavenumber[i], 2:length(wavenumber)) ||
        throw(ArgumentError("wavenumbers must be finite, positive and strictly increasing"))

    f = Float64(disk_fraction)
    area = f^2
    rotation = toon_disk_rotation(f)
    depth = zeros(Float64, length(wavenumber))
    next_edge = length(wavenumber) == 1 ? hi : hi + (hi - wavenumber[end-1])

    # Published records have occasional out-of-order centers. Preserve file order.
    for line in list.lines
        lo - line_margin <= line.center < hi + line_margin || continue
        s = toon_disk_blend(line.strength, area)
        y = toon_disk_blend(line.wing_width, area)
        d = toon_disk_blend(line.doppler_width, area)
        wing = toon_line_cutoff(s, y, d)
        lower = line.center - wing
        upper = line.center + wing
        (lower > hi && lower >= next_edge || upper < lo) && continue
        # GGG rounds both cutoff positions down to grid indices. On an irregular
        # grid take the preceding sample, which reduces to the same rule.
        i1 = max(1, searchsortedlast(wavenumber, lower))
        i2 = searchsortedlast(wavenumber, upper)
        doppler4 = (d^2 + (rotation * line.center)^2)^2
        @inbounds for i in i1:i2
            x = wavenumber[i] - line.center
            x2 = x^2
            exponent = x2 / sqrt(doppler4 + y^2 * x2 * (1 + abs(x) / (y + 0.07)))
            depth[i] += s * exp(-exponent)
        end
    end
    return map!(x -> exp(-x), depth, depth)
end
