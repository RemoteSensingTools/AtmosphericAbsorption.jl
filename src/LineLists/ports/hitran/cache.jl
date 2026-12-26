#=
The cache of line lists from hitran.org. Each file holds one molecule and one wavenumber range
and is named after both and the HITRAN edition, such as

    HITRAN2024/O2_HITRAN2024_12885-13030.par

so a request for another range never replaces a file that another process is reading. The
`.meta.toml` file beside it records where the data came from and their SHA-256.
=#

"""
The edition hitran.org serves. Its API has no way to ask for another one, and does not say which
one it sent.
"""
const HITRAN_EDITION = "HITRAN2024"

_hitran_dir() = @get_scratch!("hitran")

const _PROVENANCE = ".meta.toml"

_sha256(path) = bytes2hex(open(SHA.sha256, path))

"""Wavenumber [cm⁻¹] as written in file names and requests: `12885` for `12885.0`."""
_wavenumber_label(ν::Real) = isinteger(ν) ? string(Int(ν)) : string(Float64(ν))

_line_list_name(molecule, edition, numin, numax) =
    "$(molecule)_$(edition)_$(_wavenumber_label(numin))-$(_wavenumber_label(numax))"

"""
    cached_line_list(dir, extension, numin, numax; required...) -> path or nothing

The file with the narrowest range that covers `[numin, numax]` and whose record holds the
`required` entries. A file that no longer has its recorded checksum is not used.
"""
function cached_line_list(dir, extension, numin, numax; required...)
    covering = Tuple{Float64,String,String}[]
    for record_path in filter(endswith(extension * _PROVENANCE), readdir(dir; join = true))
        record = TOML.parsefile(record_path)
        all(((key, value),) -> get(record, String(key), nothing) == value, pairs(required)) || continue
        record["numin"] ≤ numin && numax ≤ record["numax"] || continue
        push!(covering, (record["numax"] - record["numin"], chopsuffix(record_path, _PROVENANCE), record["sha256"]))
    end
    for (_, path, sha256) in sort!(covering)
        isfile(path) && _sha256(path) == sha256 && return path
        @warn "$path is missing or was changed after its download and is not used"
    end
    return nothing
end

"""
    line_list(download, root, molecule, edition, numin, numax; extension, force=false, required...) -> path

The cached file of `molecule` that covers `[numin, numax]` cm⁻¹. If there is none, or with
`force`, `download(partial)` writes a new one and returns further entries for its record.
"""
function line_list(download, root, molecule, edition, numin, numax; extension, force = false, required...)
    dir = mkpath(joinpath(root, edition))
    if !force
        cached = cached_line_list(dir, extension, numin, numax; molecule, required...)
        isnothing(cached) || return cached
    end
    startswith(edition, HITRAN_EDITION) ||
        @warn "hitran.org serves $HITRAN_EDITION; the download is only labelled $edition"
    path = joinpath(dir, _line_list_name(molecule, edition, numin, numax) * extension)
    source = install_file(download, path)
    record = (; molecule, edition, numin = Float64(numin), numax = Float64(numax), required..., source...,
              sha256 = _sha256(path), fetched = string(Dates.today()))
    install_file(path * _PROVENANCE) do partial
        open(io -> TOML.print(io, Dict(String(k) => v for (k, v) in pairs(record)); sorted = true), partial, "w")
    end
    return path
end

"""Download `url` to `path` and refuse an error page or an incomplete line list; `what` names it in errors."""
function download_records(url, path, what)
    result = open(out -> Downloads.request(url; output = out, throw = false), path, "w")
    status = _response(result).status
    status == 403 && error("HITRAN API rate limit exceeded (HTTP 403) for $what — try again later.")
    status ≥ 400 && error("HITRAN API request failed (HTTP $status) for $what.")
    _is_complete(result, path) ||
        error("HITRAN download for $what is incomplete ($(filesize(path)) bytes received): $(result.message)")
    _looks_like_par(path) || error("HITRAN download for $what returned no valid line data.")
    return nothing
end

_response(response::Downloads.Response) = response
_response(failure::Downloads.RequestError) = failure.response

"""
Whether all records arrived. hitran.org announces two bytes per line break but sends one, so a
complete download also ends in an error, with exactly one byte per line missing.
"""
_is_complete(::Downloads.Response, path) = true
function _is_complete(failure::Downloads.RequestError, path)
    lengths = [parse(Int, value) for (name, value) in failure.response.headers if lowercase(name) == "content-length"]
    return !isempty(lengths) && last(lengths) - filesize(path) == countlines(path)
end

"""Whether the first non-empty line looks like a 160-character HITRAN record (not an error page)."""
function _looks_like_par(path)
    return open(path) do io
        for ln in eachline(io)
            isempty(strip(ln)) && continue
            return length(ln) ≥ 160 && tryparse(Int, strip(ln[1:2])) !== nothing
        end
        return false
    end
end
