using AtmosphericAbsorption, Test

@testset "Shifted lines wholly outside the grid add no endpoint absorption" begin
    pressure, temperature = 1013.25, 296.0
    for FT in (Float32,Float64)
        grid = FT[1000.01,1000.18,1000.60]
        partition = TabulatedPF(FT[200,296,350],ones(FT,3))
        for (center,shift) in [(999.,-0.7),(1001.31,0.7)]
            db = LineDatabase(;mol=Int32[1],iso=Int32[1],ν0=FT[center],S=FT[1e-21],
                E_lower=FT[0],g_upper=FT[1],γ_air=FT[0.05],γ_self=FT[0.1],
                n_air=FT[0.7],δ_air=FT[shift],molar_mass=FT[18],
                meta=SourceMetadata("synthetic",296.,1013.25))
            model = LineByLineModel(db,partition;profile=Lorentz(),wing_cutoff=FT(0.4),architecture=CPU())
            @test all(iszero,compute_cross_section(model,grid,pressure,temperature))
            # An endpoint that belongs to the actual wing is still included.
            shifted = FT(center) + FT(shift)
            interior_grid = FT[shifted - FT(0.4), shifted - FT(0.11), shifted, shifted + FT(0.4)]
            @test all(>(0),compute_cross_section(model,interior_grid,pressure,temperature))
        end
    end
end
