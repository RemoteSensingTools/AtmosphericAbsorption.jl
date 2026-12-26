using AtmosphericAbsorption
using Aqua: test_undefined_exports
using Test
using LazyArtifacts

# HAPI golden references and other reference data live in a lazy Pkg artifact (kept out of
# the package tree). Resolve it once; if it can't be fetched (offline), skip the tests that
# need it rather than fail. `GOLDEN`/`COPAR` are shared by the golden test files below.
const GOLDEN = try
    joinpath(artifact"reference_data", "golden")
catch err
    @warn "reference_data artifact unavailable — skipping golden/reference tests" exception = (err, catch_backtrace())
    nothing
end
const COPAR = GOLDEN === nothing ? "" : joinpath(GOLDEN, "co_2100_2200.par")

@testset "AtmosphericAbsorption" begin
    test_undefined_exports(AtmosphericAbsorption)
    include("solar.jl")
    include("test_cpf.jl")
    include("test_profiles.jl")
    include("test_crosssection.jl")
    include("test_wing_edges.jl")
    include("test_line_profiles.jl")
    @testset "Batched line profiles match the scalar CPU oracle" begin
        foreach(FT -> check_line_profiles(AtmosphericAbsorption.CPU(),FT),(Float32,Float64))
    end
    include("test_sampling.jl")
    include("test_advanced_profiles.jl")
    include("test_xsc.jl")
    include("test_hitran_cache.jl")
    include("test_interpolation.jl")
    include("test_absco.jl")
    include("test_absco_exact_wavenumbers.jl")
    include("test_absco_subcolumns.jl")
    include("test_absco_layer_sums.jl")
    include("test_absco_spectrum.jl")
    include("test_profile_batch.jl")
    include("test_continuum.jl")
    if GOLDEN !== nothing
        include("test_pcqsdhc.jl")
        include("test_partition.jl")
        include("test_species.jl")
        include("test_hitran_golden.jl")
        include("test_exomol.jl")
    end
end
