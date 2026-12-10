using AtmosphericAbsorption: ToonLineList, solar_transmittance, generate_solar_transmission,
                            save_solar_transmission, load_solar_transmission, solar_transmittance!
using CodecZlib: GzipCompressorStream
using JET: @test_opt
using SHA: sha256
using Test

@testset "Toon solar pseudo-transmittance" begin
    # GGG solar_pts.f reference values (Float32 output), with two absorption
    # lines and one emission line. Includes a pure Doppler disk-center profile.
    records = [
        " 16 12949.820000  0.70000  0.25000  0.07000  0.11000  0.12000  0.16000",
        " 56 12950.100000  0.45000  0.37000  0.22000  0.25000  0.14000  0.20000",
        " 12 12950.280000 -0.14000 -0.10000  0.00000  0.02000  0.07000  0.09000",
    ]
    source = join(records, '\n')
    list = ToonLineList(IOBuffer(source))
    ν = 12949.7:0.1:12950.4
    @test length(list) == 3
    expected = [
        0.631203830 0.640773356 0.745181918
        0.424255788 0.472690016 0.661639810
        0.495757103 0.519909918 0.655945659
        0.600485563 0.600186467 0.660658062
        0.586649477 0.594805479 0.653463125
        0.712946355 0.719477355 0.749049187
        0.876409411 0.868084848 0.859761238
        0.828594387 0.833284318 0.853117228
    ]
    for (i, f) in enumerate((0.0, 0.5, 1.0))
        actual = solar_transmittance(list, ν; disk_fraction=f)
        @test maximum(abs, actual - expected[:, i]) < 6e-8
        @test solar_transmittance(list, ν[[1, 3, 8]]; disk_fraction=f) ≈ actual[[1, 3, 8]]
    end
    @test_opt solar_transmittance(list, ν; disk_fraction=0.5)
    @test solar_transmittance(ToonLineList(IOBuffer(records[3])), [12950.28]; disk_fraction=0) ≈ [exp(0.14)]

    # GGG floors the weak-line cutoff to a detector-independent grid index.
    faint = ToonLineList(IOBuffer(" 56  1000.000000  0.00001  0.00001  0.60000  0.60000  0.15000  0.15000"))
    edges = solar_transmittance(faint, 998.6:0.1:1001.4; disk_fraction=0)
    @test edges[1] == edges[end-1] == edges[end] == 1
    @test edges[2] < 1 && edges[end-2] < 1

    # GGG's optional subwindow margin can omit broad lines present in the atlas.
    wide = ToonLineList(IOBuffer(" 56  1000.000000  1.90000  1.90000 12.00000 12.00000  2.00000  2.00000"))
    @test solar_transmittance(wide, [1091.0])[] < 0.95
    @test solar_transmittance(wide, [1091.0]; line_margin=90) == [1]

    mktempdir() do dir
        path = joinpath(dir, "solar.108")
        # The actual catalog includes non-UTF-8 bytes in the comment column.
        body = vcat(codeunits(source), 0xbd, UInt8('\n'))
        write(path, body)
        open(path * ".gz", "w") do file
            stream = GzipCompressorStream(file)
            write(stream, body)
            close(stream)
        end
        for file in (path, path * ".gz")
            @test solar_transmittance(ToonLineList(file), ν) == solar_transmittance(list, ν)
        end
    end
    @test_throws ArgumentError ToonLineList(IOBuffer("truncated record"))
    @test_throws ArgumentError ToonLineList(IOBuffer(""))
    @test_throws ArgumentError ToonLineList(IOBuffer(replace(records[1], "0.12000" => "0.00000")))
    for grid in (Float64[], [0.0], [NaN], [Inf], [1.0, 1.0], [2.0, 1.0])
        @test_throws ArgumentError solar_transmittance(list, grid)
    end
    @test_throws ArgumentError solar_transmittance(list, ν; disk_fraction=1.01)
    @test_throws ArgumentError solar_transmittance(list, ν; line_margin=-1)
end

@testset "Reusable solar transmission spline" begin
    record = " 56 12950.100000  0.45000  0.37000  0.22000  0.25000  0.14000  0.20000"
    emission = " 12 12950.580000 -0.14000 -0.10000  0.00000  0.02000  0.07000  0.09000"
    list = ToonLineList(IOBuffer(record * "\n" * emission))
    ν = range(12949.9, 12950.8; length=18002)
    λ = reverse(1e7 ./ ν)
    for fraction in (0, 0.4, 1)
        truth = solar_transmittance(list, ν; disk_fraction=fraction)
        wn = generate_solar_transmission(2024, first(ν), last(ν), fraction;
                                         coordinate=:wavenumber_cm1, linelist=list)
        wl = generate_solar_transmission("20240731", first(λ), last(λ), fraction; linelist=list)
        @test wn.metadata.version == wl.metadata.version == "20240731"
        @test wn.metadata.disk_fraction == wl.metadata.disk_fraction == fraction
        @test wn.metadata.source_sha256 == wl.metadata.source_sha256
        @test wn.metadata.source_hash_kind == "parsed_line_parameters"
        @test wn(wn.grid) == wn.transmission
        @test wl.(wl.grid) == wl.transmission
        @test first(wl.grid) == first(λ) && last(wl.grid) == last(λ)
        @test maximum(abs, wn(ν) .- truth) < 4e-6
        @test maximum(abs, wl.(λ) .- reverse(truth)) < 4e-6
        @test @inferred(wn(12950.1)) < 1
        for x in (prevfloat(first(λ)), nextfloat(last(λ)), NaN, Inf)
            @test_throws DomainError wl(x)
        end
    end
    emission_only = generate_solar_transmission(2024, 12950.3, 12950.8, 1;
        coordinate=:wavenumber_cm1, linelist=ToonLineList(IOBuffer(emission)))
    @test emission_only(12950.58) ≈ exp(0.1) rtol=1e-7

    # A line outside the covered interval still contributes its narrow shoulder.
    narrow = ToonLineList(IOBuffer(" 56  1000.000000  1.90000  1.90000  0.00000  0.00000  0.01000  0.01000"))
    νnarrow = range(1000.005, 1000.025; length=2001)
    shoulder = generate_solar_transmission(2024, first(νnarrow), last(νnarrow), 0;
                                           coordinate=:wavenumber_cm1, linelist=narrow)
    @test shoulder.metadata.spacing <= 0.01/8
    truth = solar_transmittance(narrow, νnarrow; disk_fraction=0)
    @test maximum(abs, shoulder(νnarrow) .- truth) < 7e-4
    resolved = generate_solar_transmission(2024, first(νnarrow), last(νnarrow), 0;
        coordinate=:wavenumber_cm1, linelist=narrow, spacing=0.0002)
    @test maximum(abs, resolved(νnarrow) .- truth) < 3e-5

    mktempdir() do dir
        input = joinpath(dir, "solar.108")
        write(input, record)
        spectrum = generate_solar_transmission("fixture", first(λ), last(λ); spacing=0.0001, linelist=input)
        @test spectrum.metadata.source_hash_kind == "file_bytes"
        @test spectrum.metadata.source_sha256 == bytes2hex(sha256(read(input)))
        @test spectrum.metadata.spacing <= 0.0001
        file = joinpath(dir, "transmission.tsv")
        # Dense descending and mixed queries exercise both the bracket walk and
        # binary-search fallback. The caller stores the samples in Float32.
        queries = [last(spectrum.grid), first(spectrum.grid), reverse(spectrum.grid[2:11])...]
        output = Vector{Float32}(undef,length(queries))
        @test solar_transmittance!(output,spectrum,(x for x in queries)) === output
        @test isequal(output,Float32.(spectrum.(queries)))
        midpoints = [(x+y)/2 for (x,y) in zip(spectrum.grid[1:end-1],spectrum.grid[2:end])]
        output64 = similar(midpoints)
        @test isequal(solar_transmittance!(output64,spectrum,midpoints),spectrum.(midpoints))
        @test_throws DimensionMismatch solar_transmittance!(zeros(1),spectrum,midpoints)
        @test_throws DomainError solar_transmittance!(zeros(1),spectrum,[first(spectrum.grid)-1])
        @test save_solar_transmission(file, spectrum) == file
        bytes = read(file)
        rm(input)
        for loaded in (load_solar_transmission(file), load_solar_transmission(IOBuffer(bytes)))
            @test loaded.metadata == spectrum.metadata
            @test loaded.coordinate == :wavelength_nm
            @test loaded.grid == spectrum.grid
            @test loaded.transmission == spectrum.transmission
            @test loaded(λ) == spectrum(λ)
        end
        inconsistent = replace(String(bytes), "units = \"nm\"" => "units = \"cm^-1\"")
        @test_throws ArgumentError load_solar_transmission(IOBuffer(inconsistent))
        for (coordinate,lo,hi,spacing) in ((:wavelength_nm,771.5,772.9,0.0001),
                                           (:wavenumber_cm1,4800.033,4801.033,0.01))
            atlas = generate_solar_transmission(2024,lo,hi; coordinate,spacing,linelist=list)
            restored = load_solar_transmission(save_solar_transmission(file,atlas))
            @test restored.grid == atlas.grid
            @test restored.metadata == atlas.metadata
        end
    end
    @test_throws ArgumentError generate_solar_transmission(2024, 0, 773; linelist=list)
    @test_throws ArgumentError generate_solar_transmission(2024, 771, 773, 1.1; linelist=list)
    @test_throws ArgumentError generate_solar_transmission(2024, 771, 773; spacing=Inf, linelist=list)
    @test_throws ArgumentError generate_solar_transmission(2024, 771, 773; coordinate=:angstrom, linelist=list)
    @test_throws ArgumentError generate_solar_transmission(1900, 771, 773)
end
