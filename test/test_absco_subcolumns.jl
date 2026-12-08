using AtmosphericAbsorption
using Test

function check_absco_subcolumns(arch)
    ν = 6234.5013 .+ 0.002 .* collect(0:7)
    p = [300.,900.]
    t = [200. 220.; 240. 260.; 280. 300.]
    v = [0.,0.05]
    σ = reshape([1.0 + (k % 13)^2/100 for k in 1:96],8,2,3,2)
    reference = AbscoLUT(2,-1,ν,p,t,v,σ;architecture=AtmosphericAbsorption.Architectures.CPU())
    lut = AbscoLUT(2,-1,ν,Float32.(p),Float32.(t),Float32.(v),Float32.(σ);architecture=arch)
    q = vcat(ν[2],(ν[2]+ν[3])/2,(ν[5]+ν[6])/2,ν[6])
    pressure = [350.,810.,920.,280.,350.]
    temperature = [241.,275.,310.,195.,241.]
    broadener = [0.001,0.025,0.08,0.0,0.001]
    columns = [2.0 0.0 0.0; 0.0 3.0 0.0; 1.5 0.0 0.0; 0.0 -4.0 0.0; -1.99 0.0 0.0]
    absco_subcolumns = AtmosphericAbsorption.Crosssections.compute_absco_subcolumns
    expected = compute_cross_section_profile(reference,q,pressure,temperature;vmr=broadener) * columns
    candidate = absco_subcolumns(lut,q,pressure,temperature,broadener,columns;spectral_band=2:6)
    @test eltype(candidate) === Float32
    @test size(candidate) == size(expected)
    @test Array(candidate) ≈ expected rtol=4e-7
    @test all(iszero,Array(candidate)[:,3])
    @test Array(candidate) == Array(absco_subcolumns(lut,q,pressure,temperature,broadener,columns))
    @test size(absco_subcolumns(lut,Float64[],pressure,temperature,broadener,columns)) == (0,3)
    @test_throws DimensionMismatch absco_subcolumns(lut,q,pressure[1:1],temperature,broadener,columns)
    @test_throws ArgumentError absco_subcolumns(lut,reverse(q),pressure,temperature,broadener,columns)
end

@testset "Signed linear ABSCO subcolumns" begin
    check_absco_subcolumns(AtmosphericAbsorption.Architectures.CPU())
end
