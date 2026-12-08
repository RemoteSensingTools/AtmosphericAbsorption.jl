using AtmosphericAbsorption
using Test

const AbscoCPU = AtmosphericAbsorption.Architectures.CPU()

function check_exact_absco(arch)
    ν = 6234.5013 .+ 0.002 .* collect(0:7)
    p = [300.,900.]
    temperatures = [200. 220.; 240. 260.; 280. 300.]
    vmr = [0.,0.05]
    σ = reshape([1.0 + (k % 13)^2/100 for k in 1:96],8,2,3,2)
    reference = AbscoLUT(2,-1,ν,p,temperatures,vmr,σ;architecture=AbscoCPU)
    q = vcat(prevfloat(first(ν)),ν, (ν[2]+ν[3])/2, nextfloat(last(ν)))
    p_query, T_query, vmr_query = [350.,810.], [240.,275.], [0.001,0.025]
    mktempdir() do directory
        original_path = joinpath(directory,"original.jls")
        preserve_path = joinpath(directory,"preserved.jls")
        rounded_path = joinpath(directory,"rounded.jls")
        save_absco_lut(original_path,reference)
        lut = load_absco_lut(original_path;architecture=arch,FT=Float32,exact_wavenumbers=true)
        @test lut.ν isa Vector{Float64} && lut.ν == ν
        @test eltype(lut.σ) === Float32 && Array(lut.σ) == Float32.(σ)
        @test lut.vmr == Float32.(vmr)
        @test Array(compute_cross_section(lut,copy(ν),p[1],temperatures[1,1])) == Float32.(σ[:,1,1,1])
        for interp in (:linear,:cubic)
            profile = compute_cross_section_profile(lut,q,p_query,T_query;vmr=vmr_query,interp)
            reference_profile = compute_cross_section_profile(reference,q,p_query,T_query;vmr=vmr_query,interp)
            @test eltype(profile) === Float32
            @test Array(profile) ≈ reference_profile rtol=5e-7
            @test all(iszero,Array(profile)[[1,length(q)],:])
            for k in eachindex(p_query)
                scalar_profile = compute_cross_section(lut,q,p_query[k],T_query[k];vmr=vmr_query[k],interp)
                @test eltype(scalar_profile) === Float32
                @test Array(scalar_profile) ≈ Array(profile)[:,k] rtol=4e-7
            end
        end
        @test size(compute_cross_section_profile(lut,Float64[],p_query,T_query)) == (0,2)
        @test size(compute_cross_section_profile(lut,q,Float64[],Float64[])) == (length(q),0)
        save_absco_lut(preserve_path,lut)
        relut = load_absco_lut(preserve_path;architecture=arch)
        @test relut.ν == ν && eltype(relut.σ) === Float32
        @test Array(relut.σ) == Float32.(σ)
        rounded = load_absco_lut(original_path;architecture=AbscoCPU,FT=Float32)
        @test rounded.ν == Float32.(ν)
        save_absco_lut(rounded_path,rounded)
        @test eltype(load_absco_lut(rounded_path;architecture=arch).σ) === Float32
        @test_throws ArgumentError load_absco_lut(rounded_path;architecture=arch,FT=Float32,exact_wavenumbers=true)

        once = generate_absorption_cross_section(lut,ν[2],ν[end-1];coordinate=:wavenumber_cm1)(350.,240.)
        x = (ν[2]+ν[3])/2
        @test once(x) isa Float32
        @test only(Array(once([x]))) ≈ once(x)
        @test_throws DomainError once(prevfloat(ν[2]))
        discrete = AbscoLUT(2,-1,ν[1:1],Float32.(p),Float32.(temperatures),Float32.(vmr),
            Float32.(σ[1:1,:,:,:]);architecture=arch)
        at_node = [prevfloat(ν[1]),ν[1],nextfloat(ν[1])]
        expected = [0f0,σ[1,1,1,1],0f0]
        @test Array(compute_cross_section(discrete,at_node,p[1],temperatures[1,1])) ≈ expected rtol=2e-8
        @test vec(Array(compute_cross_section_profile(discrete,at_node,p[1:1],temperatures[1:1,1]))) ≈ expected rtol=2e-8
        disjoint = AbscoLUT(2,-1,vcat(ν[1:4],ν[5:end].+100.),Float32.(p),Float32.(temperatures),
            Float32.(vmr),Float32.(σ);architecture=arch)
        @test_throws ArgumentError generate_absorption_cross_section(disjoint,ν[1],ν[end]+100.;coordinate=:wavenumber_cm1)
    end
end

@testset "Exact wavenumber CPU stencil" begin
    check_exact_absco(AbscoCPU)
    # A mixed-coordinate lookup must apply its bounds to the query before any conversion.
    narrow = AbscoLUT(2,-1,Float32[6235.0,6235.002],[300.],reshape([270.],1,1),[0.],
        reshape([1.,2.],2,1,1,1);architecture=AbscoCPU)
    edge = Float64(last(narrow.ν))
    q = [edge,nextfloat(edge)]
    @test compute_cross_section(narrow,q,300.,270.) == [2.,0.]
    @test vec(compute_cross_section_profile(narrow,q,[300.],[270.])) == [2.,0.]
end

if "--cuda" in ARGS
    using CUDA
    CUDA.allowscalar(false)
    @testset "Exact wavenumber CUDA stencil" begin
        check_exact_absco(AtmosphericAbsorption.Architectures.GPU())
    end
end
