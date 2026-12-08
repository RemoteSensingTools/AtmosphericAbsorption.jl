using AtmosphericAbsorption: HumlicekWeideman32, ErfcxCPF, w, dw
using JET
using InteractiveUtils
using AtmosphericAbsorption: LineShapes

# `ErfcxCPF` is the gold reference; `HumlicekWeideman32` is the production strategy.
@testset "complex probability function w(z)" begin
    ref  = ErfcxCPF()
    fast = HumlicekWeideman32()

    @testset "HumlicekWeideman32 ≈ erfcx reference ($FT)" for FT in (Float32, Float64)
        rtol = FT === Float64 ? 1e-4 : 1e-3
        xs = FT.(-30:0.37:30)
        ys = FT.(10.0 .^ (-3:0.5:1.5))      # spans Weideman (small) and Humlíček (large) regions
        @test all(
            isapprox(w(fast, x + im * y), w(ref, x + im * y); rtol)
            for x in xs, y in ys
        )
    end

    @testset "w is type stable and FT-preserving ($FT)" for FT in (Float32, Float64)
        z = FT(1.2) + im * FT(0.3)
        @test @inferred(w(fast, z)) isa Complex{FT}
        @test @inferred(w(ref, z))  isa Complex{FT}
    end

    @test_opt w(fast, 1.2 + 0.3im)

    # w′ matches central differences of each strategy's own w, in both regions.
    @testset "dw is the derivative of w ($(nameof(typeof(cpf))))" for cpf in (fast, ref)
        for x in -20:0.73:20, y in (1e-3, 0.05, 0.7, 3.0, 9.0)
            z = x + im * y
            h = 1e-6 * max(1, abs(z))
            fd = (w(cpf, z + h) - w(cpf, z - h)) / (2h)
            @test isapprox(dw(cpf, z), fd; rtol=1e-6, atol=1e-9 * abs(fd) + 1e-12)
        end
    end
    @test @inferred(dw(fast, 1.2f0 + 0.3f0im)) isa ComplexF32
    @test_opt dw(fast, 12.0 + 0.3im)

    # Base divides, inverts and takes abs of ComplexF32 in Float64, which GPU
    # kernels would execute in double precision. The LLVM IR of the Float32
    # methods must contain no `double`; the Float64 methods are the positive
    # control for the pattern.
    has_double(g, types) = occursin(r"\bdouble\b",
        sprint(io -> InteractiveUtils.code_llvm(io, g, types; debuginfo=:none, dump_module=false)))
    shape_types(FT) = Tuple{HumlicekWeideman32, ntuple(_ -> FT, 9)...}
    @testset "Float32 kernels compile without Float64" begin
        @test !has_double(w, Tuple{HumlicekWeideman32, ComplexF32})
        @test !has_double(dw, Tuple{HumlicekWeideman32, ComplexF32})
        @test !has_double(LineShapes.pcqsdhc, shape_types(Float32))
        @test has_double(LineShapes.pcqsdhc, shape_types(Float64))
    end

    # Float32 against Float64 at the same (Float32-rounded) argument, with Re and
    # Im compared separately: Re w is the Voigt profile, Re w′ and Im w′ its
    # Δν and width derivatives, and in the wings Im w ≫ Re w, so a complex
    # comparison would hide Re errors behind Im. The bounds are set just above
    # the maxima measured on this grid (2026-12-07, HumlicekWeideman32 with the
    # scaled Float32 `_cdiv`), given in parentheses.
    # Region II (|x| + y ≥ 8) evaluates a rational in r = 1/t: relative bounds.
    CPF32_II_RE_W_RTOL = 4e-7     # (3.7e-7)
    CPF32_II_IM_W_RTOL = 3.5e-7   # (3.1e-7)
    CPF32_II_RE_DW_RTOL = 5e-7    # (4.6e-7)
    # Im w′ ≈ -(x² - y²)/(√π |z|⁴) crosses zero on x = ±y, where its relative
    # error peaks (at x = 9.045, y = 9).
    CPF32_II_IM_DW_RTOL = 1.7e-5  # (1.57e-5)
    # Values below the normal Float32 range (|z| ≳ 1e15 wings) agree to one
    # subnormal spacing (measured 0.6 spacing).
    CPF32_SUBNORMAL_ATOL = Float64(nextfloat(0f0))
    # The Weideman rational is accurate in absolute, not relative, terms: for
    # y → 0 off the line centre Re w = exp(-x²) falls far below its Float32
    # error (relative error 9e-4 at y = 1e-3, unbounded at y = 0), so Re w is
    # bounded relative to the line-centre value Re w(iy) = erfcx(y).
    CPF32_WEIDEMAN_RE_W_PEAK_RTOL = 6e-7  # (5.4e-7)
    CPF32_WEIDEMAN_IM_W_RTOL = 7e-7       # (6.5e-7)
    # w′ = 2i/√π − 2zw carries the absolute error of w amplified by 2|z|, so
    # both components of w′ are bounded by this times 1 + 2|z|.
    CPF32_WEIDEMAN_DW_ATOL = 2.2e-7       # (Re 1.5e-7, Im 2.0e-7)
    same_point(z) = (ComplexF32(z), ComplexF64(ComplexF32(z)))
    f32_close(a, b, rtol) = isapprox(a, b; rtol, atol=CPF32_SUBNORMAL_ATOL)
    function cpf32_matches(z32, z64)
        w32, w64, dw32, dw64 = w(fast, z32), w(fast, z64), dw(fast, z32), dw(fast, z64)
        if LineShapes._humlicek_region2_point(z64)
            return (f32_close(real(w32), real(w64), CPF32_II_RE_W_RTOL),
                    f32_close(imag(w32), imag(w64), CPF32_II_IM_W_RTOL),
                    f32_close(real(dw32), real(dw64), CPF32_II_RE_DW_RTOL),
                    f32_close(imag(dw32), imag(dw64), CPF32_II_IM_DW_RTOL))
        end
        peak = real(w(fast, complex(0.0, imag(z64))))
        dw_atol = CPF32_WEIDEMAN_DW_ATOL * (1 + 2 * abs(z64))
        return (isapprox(real(w32), real(w64); atol=CPF32_WEIDEMAN_RE_W_PEAK_RTOL * peak),
                isapprox(imag(w32), imag(w64); rtol=CPF32_WEIDEMAN_IM_W_RTOL),
                isapprox(real(dw32), real(dw64); atol=dw_atol),
                isapprox(imag(dw32), imag(dw64); atol=dw_atol))
    end
    @testset "Float32 w and dw match Float64 (Re and Im)" begin
        for x in vcat(collect(-30:0.137:30), [-1e19, -1e6, -300.0, 1e3, 1e6, 1e10, 1e15, 1e19]),
            y in (0.0, 1e-3, 0.05, 0.7, 3.0, 9.0, 1e4)
            z32, z64 = same_point(x + im * y)
            @test isfinite(w(fast, z32)) && isfinite(dw(fast, z32))
            @test all(cpf32_matches(z32, z64))
        end
    end

    @testset "axes, region boundary and nonfinite input" begin
        # Real and imaginary axes and both sides of |x| + y = 8, against erfcx.
        for z in (0.0 + 0.0im, 0.0 + 0.5im, 0.0 + 8.0im, 0.0 + 100.0im, 3.0 + 0.0im,
                  7.9999 + 0.0im, 8.0 + 0.0im, -8.0 + 0.0im, 0.0 + 7.9999im, 4.0 + 4.0im)
            @test isapprox(w(fast, z), w(ref, z); rtol=1e-4)
            @test isapprox(dw(fast, z), dw(ref, z); rtol=1e-3, atol=1e-6)
            @test all(cpf32_matches(same_point(z)...))
        end
        # w and w′ vanish at complex infinity in the upper half plane; NaN propagates.
        for z in (ComplexF32(Inf, 0), ComplexF32(-Inf, 1), ComplexF32(0, Inf), ComplexF32(Inf, Inf))
            @test iszero(w(fast, z)) && iszero(dw(fast, z))
        end
        for z in (ComplexF32(NaN, 1), ComplexF32(1, NaN))
            @test isnan(w(fast, z)) && isnan(dw(fast, z))
        end
    end

    @testset "Float32 complex helpers" begin
        _cdiv, _cinv, _cabs = LineShapes._cdiv, LineShapes._cinv, LineShapes._cabs
        for (a, b) in ((1f0 + 2f0im, 3f0 - 1f0im), (1f-30 + 0f0im, 1f-30 + 1f-30im),
                       (1f30 + 1f30im, 2f30 - 1f30im), (1f0 + 0f0im, 1f20 + 1f20im))
            @test isapprox(_cdiv(a, b), ComplexF32(ComplexF64(a) / ComplexF64(b)); rtol=4 * eps(Float32))
        end
        @test iszero(_cdiv(1f0 + 1f0im, ComplexF32(Inf, 0)))
        @test isnan(_cdiv(ComplexF32(Inf, 0), ComplexF32(Inf, 0)))
        @test !isfinite(_cdiv(1f0 + 0f0im, 0f0 + 0f0im))
        @test _cinv(2f0 + 0f0im) == 0.5f0 + 0f0im
        @test _cabs(3f0 + 4f0im) == 5f0 && _cabs(ComplexF32(1f30, 1f30)) ≈ sqrt(2f0) * 1f30
        @test iszero(_cabs(0f0 + 0f0im)) && isinf(_cabs(ComplexF32(Inf, 1)))
        @test _cdiv(1.0 + 2.0im, 3.0 - 1.0im) === (1.0 + 2.0im) / (3.0 - 1.0im)  # Float64 is Base
    end

    # Subnormal and near-floatmax divisors, against a BigFloat quotient; the
    # quotients are normal numbers, so each component is a few ulp. An
    # unscaled |b|², or a scale applied to |c|² before dividing, underflows to
    # the subnormal grid or overflows to Inf for these divisors.
    @testset "extreme divisors and IEEE hypot ($FT)" for FT in (Float32, Float64)
        _cdiv, _cabs = LineShapes._cdiv, LineShapes._cabs
        exact(a, b) = Complex{FT}(Complex{BigFloat}(a) / Complex{BigFloat}(b))
        tiny, fmin, fmax = nextfloat(zero(FT)), floatmin(FT), floatmax(FT)
        for (a, b) in ((complex(fmin, 3fmin), complex(8tiny, -5tiny)),         # subnormal divisor
                       (complex(fmin, -fmin), complex(tiny, zero(FT))),        # smallest divisor
                       (complex(fmax / 4, -fmax / 8), complex(fmax / 4 * 3, fmax / 4 * 3)),  # near floatmax
                       (complex(FT(1e3), FT(2e3)), complex(-fmax / 2, fmax)))
            q, ref = _cdiv(a, b), exact(a, b)
            @test isapprox(real(q), real(ref); rtol=4 * eps(FT))
            @test isapprox(imag(q), imag(ref); rtol=4 * eps(FT))
            @test _cabs(b) ≈ FT(abs(Complex{BigFloat}(b))) rtol=4 * eps(FT)
        end
        # An infinite component makes |z| infinite even beside a NaN.
        @test _cabs(complex(FT(Inf), FT(NaN))) === FT(Inf)
        @test _cabs(complex(FT(NaN), -FT(Inf))) === FT(Inf)
        @test isnan(_cabs(complex(FT(NaN), one(FT))))
    end

    # pCqSDHC (SDV/Rautian/HT engine) in Float32 against Float64 at the same
    # arguments, Re (the profile) and Im separately; bounds just above the
    # measured maxima (2026-12-07), given in parentheses. Part 1 is one CPF
    # value. Part 4 subtracts two (W1 − W2), which cancels in the
    # speed-dependent wing: there Re loses about four digits (see `pcqsdhc`).
    # Part 2 (Γ2 → 0) loses X in X + Y below Float32 resolution and is not
    # tested here.
    PCQ_PART1_RTOL = 4e-7          # (Re 3.1e-7, Im 3.4e-7)
    PCQ_PART4_CORE_RE_RTOL = 3e-7  # |Δ| ≤ 0.01 cm⁻¹ (2.5e-7)
    PCQ_PART4_WING_RE_RTOL = 9e-4  # |Δ| ≥ 0.5 cm⁻¹ (8.0e-4 at Δ = 9 cm⁻¹)
    PCQ_PART4_IM_RTOL = 1.7e-6     # (1.5e-6)
    function pcq32_matches(a, Δ, re_rtol, im_rtol)
        a32 = Float32.((a..., a[1] + Δ))
        v32 = LineShapes.pcqsdhc(fast, a32...)
        v64 = LineShapes.pcqsdhc(fast, Float64.(a32)...)
        return v32 isa ComplexF32 && isfinite(v32) &&
            isapprox(real(v32), real(v64); rtol=re_rtol) && isapprox(imag(v32), imag(v64); rtol=im_rtol)
    end
    @testset "pcqsdhc Float32, part 1, no speed dependence" begin
        a = (10.0, 0.003, 0.02, 0.0, -0.001, 0.0, 0.005, 0.0)
        for Δ in (-3.0, -0.01, 0.0, 0.004, 0.5, 9.0)
            @test pcq32_matches(a, Δ, PCQ_PART1_RTOL, PCQ_PART1_RTOL)
        end
    end
    @testset "pcqsdhc Float32, part 4, Hartmann-Tran" begin
        a = (10.0, 0.003, 0.02, 0.002, -0.001, 1e-4, 0.005, 0.2)
        for Δ in (-0.01, 0.0, 0.004)
            @test pcq32_matches(a, Δ, PCQ_PART4_CORE_RE_RTOL, PCQ_PART4_IM_RTOL)
        end
        for Δ in (-3.0, 0.5, 9.0)
            @test pcq32_matches(a, Δ, PCQ_PART4_WING_RE_RTOL, PCQ_PART4_IM_RTOL)
        end
    end
end
