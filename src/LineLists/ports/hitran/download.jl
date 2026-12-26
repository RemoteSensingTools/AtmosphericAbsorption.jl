#=
HITRAN direct download (HAPI's `fetch()` equivalent): standard 160-character `.par` records
(Voigt parameters) from hitran.org's public line-by-line API, kept in the cache of cache.jl.

Non-Voigt (Hartmann-Tran / speed-dependent / line-mixing) parameters require the
authenticated HITRANonline API and a user API key; see nonvoigt.jl.
=#

const _HITRAN_LBL_API = "https://hitran.org/lbl/api"

# Global isotopologue ids for a HITRAN molecule (from the iso_info table).
_hitran_iso_ids(mol::Integer) =
    [Int(_ISO_COLUMNS.global_id[k]) for k in eachindex(_ISO_COLUMNS.mol) if _ISO_COLUMNS.mol[k] == mol]

"""
    fetch_hitran(molecule; numin=0, numax=150000, edition="HITRAN2024", force=false) -> path

Download HITRAN `.par` line data for `molecule` (all isotopologues) over `[numin, numax]`
cm⁻¹ from hitran.org and return the local path. The file is cached under a name with the
molecule, edition and range, such as `O2_HITRAN2024_12885-13030.par`, with its provenance
beside it. A cached file that covers a wider range is returned as it is, so it may hold lines
outside `[numin, numax]`; `force=true` downloads the range again. An incomplete download is an
error. `edition` is a label; the public API serves the current HITRAN.
Wrap the result in a `HitranPort` to load it.
"""
function fetch_hitran(molecule::Union{Integer,Symbol,AbstractString}; numin::Real = 0,
                      numax::Real = 150000, edition::AbstractString = HITRAN_EDITION,
                      force::Bool = false)
    id = resolve_molecule(molecule)
    id < 1 && error("fetch_hitran needs a specific molecule (e.g. :CO2), not :ALL")
    name = String(molecule_symbol(id))     # canonical cache key, so :CO2/"CO2"/2 share a file
    ids = _hitran_iso_ids(id)
    isempty(ids) && error("no HITRAN isotopologues found for $name")
    return line_list(_hitran_dir(), name, edition, numin, numax; extension = ".par", force) do partial
        lower, upper = _wavenumber_label.((numin, numax))
        url = "$(_HITRAN_LBL_API)?iso_ids_list=$(join(ids, ','))&numin=$lower&numax=$upper"
        download_records(url, partial, "$name [$lower, $upper]")
        return (; source = url)
    end
end

"""
    load_hitran(molecule; numin=0, numax=150000, edition="HITRAN2024",
                iso=:ALL, min_strength=0.0, force=false, FT=Float64) -> LineDatabase{FT}

One-call HITRAN fetch + parse: download `molecule` over `[numin, numax]` from the named edition
(cached) and return a `LineDatabase`. Sugar for
`load_lines(HitranPort(; edition); mol=molecule, ν_min=numin, ν_max=numax, …)` — use the explicit
two-step when you want to reuse one `HitranPort(; edition)` handle across several molecules/bands.
"""
load_hitran(molecule::Union{Integer,Symbol,AbstractString}; numin::Real = 0,
            numax::Real = 150000, edition::AbstractString = HITRAN_EDITION, iso = -1,
            min_strength::Real = 0.0, force::Bool = false,
            FT::Type{<:AbstractFloat} = Float64) =
    load_lines(HitranPort(; edition); mol = molecule, iso, ν_min = numin, ν_max = numax,
               min_strength, force, FT)
