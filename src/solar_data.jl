using Downloads: download
using Scratch: @get_scratch!
using SHA: sha256

"""
    fetch_toon_lines() -> String

Cache JPL's 2024 empirical solar line list and return the local gzip path.
The SHA-256 pins the published data used to validate `solar_transmittance`.
An existing verified copy is usable offline.
"""
function fetch_toon_lines()
    directory = @get_scratch!("toon_solar_20240731")
    filename = "solar_merged.108.gz"
    path = joinpath(directory, filename)
    digest = "4713d3c20b86b6d74f0ebf017067a953584ea56ee9456cd74c56197ffc1a1e5c"
    verified(file) = isfile(file) && bytes2hex(open(sha256, file)) == digest
    verified(path) && return path
    mktempdir(directory) do staging
        tmp = download("https://mark4sun.jpl.nasa.gov/toon/solar/" * filename, joinpath(staging, filename))
        verified(tmp) || error("SHA-256 mismatch for the 2024 Toon solar line list")
        Base.Filesystem.rename(tmp, path)
    end
    return path
end
