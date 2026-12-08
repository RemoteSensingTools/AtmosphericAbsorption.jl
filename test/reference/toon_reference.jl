# Research validation of the Toon 2024 merged .108 solar line list.
# Usage: julia --project=. test/reference/toon_reference.jl JPL_DIR GGG_SRC_COMN
# JPL_DIR holds the uncompressed list and the two original gzipped spectra from
# https://mark4sun.jpl.nasa.gov/toon/solar/ . GGG_SRC_COMN is src/comn from
# https://github.com/TCCON/GGG/tree/c00c09d28e934f3702611daad0e0fff29b0e9108 .
# A local gfortran is required. The harness downloads nothing.
using AtmosphericAbsorption: ToonLineList, solar_transmittance
using CodecZlib: GzipDecompressorStream
using Printf: @printf
using SHA: sha256
using Test

const FULL = 600.00:0.01:33300.00
const EXTENDED = 600.00:0.01:33630.00  # includes every line center in the 2024 list
const OCO = 12925.00:0.01:13250.00  # includes 755–773 nm in the O₂ A band
const OCO_ROWS = searchsortedfirst(FULL, first(OCO)):searchsortedlast(FULL, last(OCO))

function checked(dir, name, digest)
    file = abspath(dir, name)
    bytes2hex(open(sha256, file)) == digest || error("unexpected SHA-256 for $file")
    return file
end

function posted(path, grid)
    values = Vector{Float64}(undef, length(grid))
    open(path) do raw
        io = GzipDecompressorStream(raw)
        try
            nheader, ncol = parse.(Int, split(readline(io)))
            ncol == 2 || error("unexpected JPL column count")
            for _ in 2:nheader
                readline(io)
            end
            for i in eachindex(grid)
                fields = split(readline(io))
                length(fields) == 2 || error("malformed JPL row $i")
                parse(Float64, fields[1]) == grid[i] || error("JPL grid mismatch at row $i")
                values[i] = parse(Float64, fields[2])
            end
            eof(io) || error("excess JPL data")
        finally
            close(io)
        end
    end
    return values
end

function metrics(label, actual, expected, grid)
    axes(actual) == axes(expected) || error("incompatible output sizes")
    residual = actual .- expected
    rms = sqrt(sum(abs2, residual) / length(residual))
    worst = argmax(abs.(residual))
    maximum_error = abs(residual[worst])
    @printf("%-47s n=%7d  max_abs=%.8g  rms=%.8g  worst_wn=%.2f\n", label, length(actual), maximum_error, rms, grid[worst])
    return maximum_error
end

function compile_reference(tmp, src)
    sources = [
        checked(src, "solar_pts.f", "58e8565b97bc5f9f09e86da16192190b13501543fb2aa0db3c669699fb7b3ad6"),
        checked(src, "posnall.f", "434b6e6746ce2ee54bd6cd354dbb655626cdd54941a8596882ffdbee436ebea9"),
        checked(src, "file_size_in_bytes.f", "3cb16fb6a3374f9a3e17ac71157a48523463b99d7668e04e9ba87e9ff8bbe7f6"),
        checked(src, "lnbc.f", "25225daddf0fa6fd249757194c997474df9c5b8cd07f0b644606fd3abfe09718"),
    ]
    driver = joinpath(tmp, "driver.f90")
    write(driver, """
        program reference
          implicit none
          character(4096) :: lines, output, arg
          integer :: ifsp, n
          real(8) :: frac
          real(4), allocatable :: transmission(:)
          call get_command_argument(1, lines)
          call get_command_argument(2, output)
          call get_command_argument(3, arg)
          read(arg,*) ifsp
          call get_command_argument(4, arg)
          read(arg,*) n
          call get_command_argument(5, arg)
          read(arg,*) frac
          allocate(transmission(n))
          call solar_pts(11, trim(lines), ifsp, 0.01d0, frac, transmission, n)
          open(12,file=trim(output),form='unformatted',access='stream',status='replace')
          write(12) transmission
          close(12)
        end program
        """)
    exe = joinpath(tmp, "ggg_solar")
    run(`gfortran -O2 -std=legacy -o $exe $driver $sources`)
    return exe
end

function ggg_spectrum(exe, path, grid, fraction)
    bin = joinpath(dirname(exe), "spectrum.bin")
    first_index = round(Int, first(grid) / step(grid))
    run(`$exe $path $bin $first_index $(length(grid)) $fraction`)
    filesize(bin) == sizeof(Float32) * length(grid) || error("incomplete GGG spectrum")
    return open(io -> read!(io, Vector{Float32}(undef, length(grid))), bin)
end

function validate(data_dir, src)
    line_path = checked(data_dir, "solar_merged.108", "452c70934207786259a5b3774fc0485198b7e046ba996f031d778f1db9181721")
    lines = ToonLineList(line_path)
    @test length(lines) == 53050
    mktempdir() do tmp
        exe = compile_reference(tmp, src)
        for (fraction, suffix, digest) in (
            (0.0, "000", "8c05ec42d52ca56f98ff4809c8275597042deb52ef5af0c1ade0b78648714e67"),
            (1.0, "100", "3e0689e9ae3fcf713fc4cb978de3022f6c189f8e3a48794ae0b0073a8daa756d"),
        )
            name = "solar_merged_20240731_600_33300_$(suffix).out.gz"
            reference = posted(checked(data_dir, name, digest), FULL)
            # GGG selects centers within 90 cm⁻¹ of the requested interval.
            # To reproduce the posted atlas, match that domain and line margin.
            julia_full = solar_transmittance(lines, FULL; disk_fraction=fraction, line_margin=90)
            ggg_full = ggg_spectrum(exe, line_path, FULL, fraction)
            @test metrics("GGG historical full f=$fraction", julia_full, ggg_full, FULL) < 1e-6
            @test metrics("GGG full vs JPL f=$fraction", ggg_full, reference, FULL) < 5.01e-6
            @test metrics("JPL historical full f=$fraction", julia_full, reference, FULL) < 6e-6
            @test metrics("JPL historical OCO slice f=$fraction", view(julia_full, OCO_ROWS), view(reference, OCO_ROWS), OCO) < 6e-6

            # By default Julia includes broad line wings from outside the grid.
            # Extend GGG past the last line center for an independent comparison.
            all_ggg = ggg_spectrum(exe, line_path, EXTENDED, fraction)
            all_julia = solar_transmittance(lines, FULL; disk_fraction=fraction)
            @test metrics("GGG all-line full f=$fraction", all_julia, view(all_ggg, eachindex(FULL)), FULL) < 1e-6
            metrics("JPL vs all-line full f=$fraction", all_julia, reference, FULL)
            local_julia = solar_transmittance(lines, OCO; disk_fraction=fraction)
            @test metrics("GGG all-line OCO f=$fraction", local_julia, view(all_ggg, OCO_ROWS), OCO) < 1e-6
            @test metrics("JPL vs all-line OCO f=$fraction", local_julia, view(reference, OCO_ROWS), OCO) < 6e-6
        end
        for fraction in (0.0, 0.25, 0.5, 0.75, 1.0)
            ggg = ggg_spectrum(exe, line_path, OCO, fraction)
            julia_local = solar_transmittance(lines, OCO; disk_fraction=fraction, line_margin=90)
            @test metrics("GGG independently synthesized OCO f=$fraction", julia_local, ggg, OCO) < 1e-6
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("expected JPL_DIR GGG_SRC_COMN (see script header)")
    @testset "Toon 2024 solar reference spectra" begin
        validate(ARGS...)
    end
end
