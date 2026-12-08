using AtmosphericAbsorption
using AtmosphericAbsorption.Architectures: CPU, MetalGPU
using Test

function check_line_profiles(architecture, ::Type{FT}) where {FT}
    db = LineDatabase(; mol = fill(Int32(1),5), iso = Int32[1, 1, 2, 1, 1],
                      ν0 = FT[997.9, 999.2, 1000, 1000.65, 1002.05],
                      S = FT[2e-22, 1e-21, 2e-21, 3e-22, 5e-22],
                      E_lower = FT[0, 100, 20, 40, 200], g_upper = ones(FT,5),
                      γ_air = FT[0.1, 0.07, 0.08, 0.06, 0.09], γ_self = fill(FT(0.15),5),
                      n_air = fill(FT(0.7),5), n_self = fill(FT(0.5),5),
                      δ_air = FT[0.09, -0.03, 0.03, -0.01, -0.95], δ_self = fill(FT(-0.7),5),
                      molar_mass = FT[18, 18, 20, 18, 18],
                      γ2_air = fill(FT(0.007),5), δ2_air = fill(FT(0.002),5),
                      νVC = fill(FT(0.03),5), η = fill(FT(0.2),5), Y_LM = fill(FT(0.1),5),
                      meta = SourceMetadata("synthetic",296.,1013.25))
    pf = TabulatedPF(FT[100, 300, 500], FT[100, 320, 700])
    # Keep grid values in Float64 for both model precisions, including points
    # near the shifted wing bounds and an irregular extension of the grid.
    grid = [999.37; [999.39 + (k/421)^2 * 1.9 for k in 1:421]; 1001.325]
    p, t, v = FT[0.25, 1100, 432, 985], FT[230, 301, 260, 248], FT[0, 0.2, 0.01, 0.12]
    for profile in (Voigt(), Lorentz(), Doppler(), SpeedDependentVoigt(), HartmannTran())
        model = LineByLineModel(db,pf;profile,wing_cutoff=FT(0.48),vmr=FT(0.045),architecture)
        # The preliminary active set must change with p and the shifted bounds.
        starts = AtmosphericAbsorption.Crosssections.prepare_lines(model,grid,p[1],t[1],v[1],identity)
        ends = AtmosphericAbsorption.Crosssections.prepare_lines(model,grid,p[2],t[2],v[2],identity)
        @test starts.n != ends.n
        default = hcat([Array(compute_cross_section(model,grid,p[k],t[k])) for k in eachindex(p)]...)
        broadened = hcat([Array(compute_cross_section(model,grid,p[k],t[k];vmr=v[k])) for k in eachindex(p)]...)
        subject = Array(compute_cross_section_profile(model,grid,p,t;vmr=v))
        @test eltype(subject) === FT
        @test subject == broadened
        @test Array(compute_cross_section_profile(model,grid,p,t)) == default
        @test subject != default
        @test size(compute_cross_section_profile(model,grid,p[1:1],t[1:1])) == (length(grid),1)
        @test size(compute_cross_section_profile(model,grid,FT[],FT[])) == (length(grid),0)
        @test size(compute_cross_section_profile(model,Float64[],p,t;vmr=v)) == (0,length(p))
        @test all(iszero,Array(compute_cross_section_profile(model,grid.+100,p,t;vmr=v)))
        # A low-pressure column can have no prepared lines while another
        # column in the same launch has a pressure-shifted line in range.
        gap = [1001.20,1001.237,1001.27]
        gap_result = Array(compute_cross_section_profile(model,gap,p,t;vmr=v))
        @test all(iszero,gap_result[:,1])
        @test gap_result == hcat([Array(compute_cross_section(model,gap,p[k],t[k];vmr=v[k])) for k in eachindex(p)]...)
        @test_throws ArgumentError compute_cross_section_profile(model,grid,p,t[1:1])
        @test_throws ArgumentError compute_cross_section_profile(model,grid,p,t;vmr=v[1:1])
    end
end
