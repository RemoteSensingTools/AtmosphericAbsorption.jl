using AtmosphericAbsorption
using NCDatasets
using Test

@testset "Reusable ABSCO spectrum with native spectral brackets" begin
    # The pressure columns deliberately have different temperature axes.
    ν = [4780.0, 4780.01, 4780.02, 4780.03, 4780.04, 6200.0, 6200.01]
    p = [30.0, 980.0]
    T = [180.0 245.0; 225.0 270.0; 255.0 310.0]
    v = [0.0, 0.03, 0.06]
    σ = [Float32(sin(i) + j^2 + 4k + 5m) * 1.0f-25
         for i in eachindex(ν), j in eachindex(v), k in axes(T, 1), m in eachindex(p)]
    lut = AbscoLUT(2, -1, ν, p, T, v, Float64.(σ); architecture=CPU())
    νlo, νhi = 4780.012, 4780.031
    grid = [νhi, 4780.029, 4780.013, νlo]
    P, temperature, vmr = 775.0, 231.1, 0.023
    expected = compute_cross_section(lut, grid, P, temperature; vmr)

    model = generate_absorption_cross_section(lut, νlo, νhi; coordinate=:wavenumber_cm1)
    @test model.lut.ν == ν[2:5]
    @test model.lut.σ == lut.σ[2:5, :, :, :]
    @test model(grid, P, temperature; vmr) == expected
    fixed = model(P, temperature; vmr)
    @test fixed(grid) == expected
    @test fixed.(grid) == expected
    @test fixed(view(grid, 1:3)) == expected[1:3]
    @test model(νlo, P, temperature; vmr) == last(expected)
    @test isempty(fixed(Float64[]))
    @test_throws DomainError fixed(prevfloat(νlo))
    @test_throws DomainError fixed([first(grid), nextfloat(νhi)])
    @test_throws DomainError fixed(NaN)
    @test_throws ArgumentError model(-1, temperature)
    @test_throws ArgumentError model(P, Inf)
    @test_throws ArgumentError model(P, temperature; vmr=1.5)
    @test_throws ArgumentError generate_absorption_cross_section(lut, νhi, νlo; coordinate=:wavenumber_cm1)
    @test_throws ArgumentError generate_absorption_cross_section(lut, -1.0, 2.0)
    @test_throws ArgumentError generate_absorption_cross_section(lut, νlo, νhi; coordinate=:frequency)
    @test_throws ArgumentError generate_absorption_cross_section(lut, 5000, 5001; coordinate=:wavenumber_cm1)
    @test_throws ArgumentError generate_absorption_cross_section(lut, 4779, 4780.005; coordinate=:wavenumber_cm1)

    mixed_ν = [4800.0, 4800.002, 4800.004, 4800.006, 6200.0, 6200.01, 6200.02]
    mixed = AbscoLUT(2, -1, mixed_ν, p, T, v, Float64.(σ); architecture=CPU())
    coarse = generate_absorption_cross_section(mixed, 6200, 6200.02; coordinate=:wavenumber_cm1)
    @test coarse.lut.ν == mixed_ν[5:7]
    @test_throws ArgumentError generate_absorption_cross_section(mixed, 5000, 5001;
                           coordinate=:wavenumber_cm1)
    continuous_ν = [4800.0, 4800.002, 4800.004, 4800.006, 4800.016, 4800.026, 4800.036]
    continuous = AbscoLUT(2, -1, continuous_ν, p, T, v, Float64.(σ); architecture=CPU())
    cropped = generate_absorption_cross_section(continuous, 4800.003, 4800.009; coordinate=:wavenumber_cm1)
    reloaded = generate_absorption_cross_section(cropped.lut, 4800.003, 4800.009; coordinate=:wavenumber_cm1)
    @test reloaded.lut === cropped.lut
    collapsed = AbscoLUT(2, -1, Float32.([4850, 4850.0001, 4850.0002]), Float32.(p),
                         Float32.(T), Float32.(v), σ[1:3,:,:,:]; architecture=CPU())
    @test_throws ArgumentError generate_absorption_cross_section(collapsed, 4850, 4850.0002;
                           coordinate=:wavenumber_cm1)

    λ = 1e7 ./ grid
    wave = generate_absorption_cross_section(lut, first(λ), last(λ))
    @test wave(λ, P, temperature; vmr) == compute_cross_section(lut, 1e7 ./ λ, P, temperature; vmr)

    mktempdir() do dir
        path = joinpath(dir, "co2_v52.hdf")
        NCDataset(path, "c") do ds
            defDim(ds, "nu", length(ν)); defDim(ds, "b", length(v))
            defDim(ds, "t", size(T, 1)); defDim(ds, "p", length(p))
            defVar(ds, "Wavenumber", ν, ("nu",))
            defVar(ds, "Pressure", p .* 100, ("p",))
            defVar(ds, "Temperature", T, ("t", "p"))
            defVar(ds, "Broadener_01_VMR", v, ("b",))
            defVar(ds, "Gas_02_Absorption", σ, ("nu", "b", "t", "p"))
            ds.attrib["version"] = "5.0" # Release metadata may differ from data revision.
        end

        from_disk = generate_absorption_cross_section(:CO2, "5.2", νlo, νhi;
                            directory=dir, coordinate=:wavenumber_cm1, architecture=CPU())
        @test_throws ArgumentError read_absco(path; bracket_wavenumber=true)
        @test from_disk.source_path == path
        @test from_disk.version == v"5.2"
        @test from_disk(grid, P, temperature; vmr) == expected
        @test eltype(from_disk.lut) === Float64

        # A Float32 source node can round towards the interior of the requested band.
        single = generate_absorption_cross_section(path, ν[2], ν[4]; FT=Float32,
                            coordinate=:wavenumber_cm1, architecture=CPU())
        @test single([ν[2], ν[4]], P, temperature; vmr) ==
            compute_cross_section(single.lut, Float32.([ν[2], ν[4]]), P, temperature; vmr)
        @test_throws ArgumentError generate_absorption_cross_section(path, 5000, 5001;
                            coordinate=:wavenumber_cm1)
        @test_throws ArgumentError generate_absorption_cross_section(path, 4779, 4780.005;
                            coordinate=:wavenumber_cm1)

        cache = joinpath(dir, "co2_band_v52.absco")
        save_absco_lut(cache, from_disk.lut)
        stored = load_absco_lut(cache)
        reused = generate_absorption_cross_section(stored, νlo, νhi; coordinate=:wavenumber_cm1)
        @test reused.lut === stored
        @test reused(grid, P, temperature; vmr) == expected
        @test reused(grid, 847.0, 265.0; vmr=0.039) ==
            compute_cross_section(lut, grid, 847.0, 265.0; vmr=0.039)
    end
end
