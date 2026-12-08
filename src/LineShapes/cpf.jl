#=
Complex probability function w(z) = exp(-z²)·erfc(-iz), the kernel of the Voigt
profile. We expose ONE production strategy (`HumlicekWeideman32`, GPU-proven) plus
`ErfcxCPF` as a CPU-only reference for validation. `w` returns the FULL complex value
so line-mixing (which needs Im w) can reuse the same evaluation.
=#

"""Strategy for evaluating the complex probability function `w(z)`. Internal detail."""
abstract type AbstractCPF end

"""
    HumlicekWeideman32()

Region-split `w(z)`: Humlíček (1982) region-II rational for |x|+y ≥ 8, Weideman (1994)
32-term rational otherwise. Allocation-free and GPU-safe — the default everywhere.

Float32 against Float64 at the same argument (measured on the test grid, |x| ≤ 1e19):
in region II, Re w and Im w agree to 4e-7 relative wherever the value is a normal
Float32. The Weideman rational is accurate in absolute terms: Re w agrees to 6e-7 of
the line-centre value Re w(iy) = erfcx(y), so for y → 0 the relative error of Re w
grows without bound off the centre, where Re w = exp(−x²) is tiny (9e-4 at y = 1e-3);
Im w agrees to 7e-7 relative.
"""
struct HumlicekWeideman32 <: AbstractCPF end

"""
    ErfcxCPF()

Reference `w(z) = erfcx(-iz)` via SpecialFunctions. Accurate but **CPU-only**
(scalar special function) — used to validate `HumlicekWeideman32`.
"""
struct ErfcxCPF <: AbstractCPF end

@inline w(::ErfcxCPF, z::Complex{FT}) where {FT} = erfcx(-im * z)

# Humlíček (1982) region II, |x| + y ≥ HUMLICEK_REGION2_THRESHOLD, uses
# w = N(t)/M(t) with t = -iz, u = t², N = t(HUMLICEK_N0 + u/√π) and
# M = HUMLICEK_M0 + u(HUMLICEK_M1 + u). It is evaluated in r = 1/t,
#   w = r(HUMLICEK_N0 r² + 1/√π) / (HUMLICEK_M0 r⁴ + HUMLICEK_M1 r² + 1),
# whose denominator stays near one: N and M grow as |z|³ and |z|⁴ and would
# overflow Float32 beyond |z| ≈ 4 × 10⁹.
const HUMLICEK_REGION2_THRESHOLD = 8
const HUMLICEK_N0 = 1.410474
const HUMLICEK_M0 = 0.75
const HUMLICEK_M1 = 3
const INV_SQRT_PI = 1 / sqrt(π)

@inline _humlicek_region2_point(z) = abs(real(z)) + imag(z) ≥ HUMLICEK_REGION2_THRESHOLD

"""
    _cdiv(a, b)

Complex quotient `a/b` in the working precision. Base evaluates `ComplexF32`
division and inversion in Float64, which puts double-precision instructions in
GPU kernels, so the Float32 methods stay in Float32 with the scaled form

    s = max(|re b|, |im b|),  c = b/s,  a/b = (a · conj(c)/|c|²) / s.

The scaled divisor `c` has its larger component exactly one, so `|c|²` lies in
[1, 2] and `conj(c)/|c|²` has components of at most one: no intermediate
overflows or underflows for any finite nonzero divisor, subnormal and
near-`floatmax` ones included, and the scale is removed by one final, correctly
rounded division. Domain: a finite, nonzero divisor gives the quotient to a few
units in the last place whenever the quotient is a normal Float32 and the
numerator's components are below `floatmax(Float32)/2`; an infinite divisor
with a finite numerator gives zero; a zero divisor, a NaN or an infinite
numerator gives a nonfinite result, as Base does. Other precisions use Base,
which scales the same way.
"""
@inline _cdiv(a, b) = a / b
@inline function _cdiv(a::ComplexF32, b::ComplexF32)
    scale = max(abs(real(b)), abs(imag(b)))
    # An infinite divisor scales to NaN; the limit for a finite numerator is zero.
    isinf(scale) && return ifelse(isfinite(a), zero(a), complex(NaN32, NaN32))
    c = b / scale
    return (a * (conj(c) / abs2(c))) / scale
end
@inline _cdiv(a::Float32, b::ComplexF32) = _cdiv(complex(a), b)
"""
    _cabs(z)

`abs(z)` in the working precision. Base computes the `Float32` hypotenuse in
Float64; this method scales by the larger component instead. Zero gives zero;
as IEEE `hypot`, an infinite component gives `Inf32` even when the other is
NaN, and otherwise a NaN gives NaN.
"""
@inline _cabs(z) = abs(z)
@inline function _cabs(z::ComplexF32)
    # Checked first: `max` propagates NaN, which would hide an infinite component.
    (isinf(real(z)) || isinf(imag(z))) && return Inf32
    m = max(abs(real(z)), abs(imag(z)))
    iszero(m) && return m
    return m * sqrt(abs2(z / m))
end
"""`_cinv(b)`: `inv(b)` in the working precision, with the domain of [`_cdiv`](@ref)."""
@inline _cinv(b) = inv(b)
@inline _cinv(b::ComplexF32) = _cdiv(one(b), b)

@inline function w(::HumlicekWeideman32, z::Complex{FT}) where {FT}
    return _humlicek_region2_point(z) ? _humlicek_region2(z) : _weideman32(z)
end

"""
    dw(cpf, z) -> Complex

Derivative w′(z) of the complex probability function, consistent with `w(cpf, z)`.
Where the strategy evaluates an exact or near-exact `w`, it uses the identity
w′(z) = 2i/√π − 2z·w(z). In the Humlíček region-II wing of `HumlicekWeideman32`,
where that identity cancels and amplifies the rational's error by about 2|z|²,
it differentiates the rational itself. For the Voigt profile `V ∝ Re w(z)` with
`z = s(Δν + iγ)`, `∂V/∂Δν ∝ s·Re w′` and `∂V/∂γ ∝ −s·Im w′`.

In Float32 the Weideman-region identity carries the absolute error of `w` amplified by
2|z|: both components of w′ agree with Float64 to about 2e-7·(1 + 2|z|). In region II
they agree to 5e-7 relative, except near the zero of Im w′ on x = ±y.
"""
@inline dw(cpf::AbstractCPF, z::Complex{FT}) where {FT} =
    complex(zero(FT), 2 * FT(INV_SQRT_PI)) - 2 * z * w(cpf, z)
@inline function dw(cpf::HumlicekWeideman32, z::Complex{FT}) where {FT}
    _humlicek_region2_point(z) || return complex(zero(FT), 2 * FT(INV_SQRT_PI)) - 2 * z * _weideman32(z)
    # w = P(r)/Q(r) with r = 1/t and t = -iz, so dr/dz = i r² and
    # w′(z) = i r² (P′ − wQ′)/Q.
    r, P, Q = _humlicek_region2_terms(z)
    r2 = r^2
    dP = 3 * FT(HUMLICEK_N0) * r2 + FT(INV_SQRT_PI)
    dQ = r * (4 * FT(HUMLICEK_M0) * r2 + 2 * FT(HUMLICEK_M1))
    return im * r2 * _cdiv(dP - _cdiv(P, Q) * dQ, Q)
end

# r = 1/t with t = -iz, and the region-II numerator P(r) and denominator Q(r).
@inline function _humlicek_region2_terms(z::Complex{FT}) where {FT}
    r = _cinv(imag(z) - im * real(z))
    r2 = r^2
    P = r * (FT(HUMLICEK_N0) * r2 + FT(INV_SQRT_PI))
    Q = muladd(r2, muladd(FT(HUMLICEK_M0), r2, FT(HUMLICEK_M1)), one(FT))
    return r, P, Q
end

"""Humlíček (1982) region-II rational approximation (large |x|+y)."""
@inline function _humlicek_region2(z::Complex{FT}) where {FT}
    _, P, Q = _humlicek_region2_terms(z)
    return _cdiv(P, Q)
end

"""Weideman (1994) 32-term rational approximation, SIAM J. Numer. Anal. 31, 1497."""
@inline function _weideman32(z::Complex{FT}) where {FT}
    L = FT(sqrt(32 / sqrt(2)))
    a = (FT(2.5722534081245696), FT(2.2635372999002676), FT(1.8256696296324824),
         FT(1.3455441692345453), FT(9.0192548936480144e-1), FT(5.4601397206393498e-1),
         FT(2.9544451071508926e-1), FT(1.4060716226893769e-1), FT(5.7304403529837900e-2),
         FT(1.9006155784845689e-2), FT(4.5195411053501429e-3), FT(3.9259136070122748e-4),
         FT(-2.4532980269928922e-4), FT(-1.3075449254548613e-4), FT(-2.1409619200870880e-5),
         FT(6.8210319440412389e-6), FT(4.4015317319048931e-6), FT(4.2558331390536872e-7),
         FT(-4.1840763666294341e-7), FT(-1.4813078891201116e-7), FT(2.2930439569075392e-8),
         FT(2.3797557105844622e-8), FT(8.1248960947953431e-10), FT(-3.2080150458594088e-9),
         FT(-5.2310170266050247e-10), FT(4.1537465934749353e-10), FT(1.1658312885903929e-10),
         FT(-5.5441820344468828e-11), FT(-2.1542618451370239e-11), FT(8.0314997274316680e-12),
         FT(3.7424975634801558e-12), FT(-1.3031797863050087e-12))

    iz       = im * real(z) - imag(z)
    rec_lmiz = _cinv(L - iz)
    Z        = (L + iz) * rec_lmiz
    p = complex(a[32])                  # Complex{FT} from the start: keeps the Horner loop GPU-safe
    for k in 31:-1:1
        @inbounds p = a[k] + p * Z
    end
    return (FT(INV_SQRT_PI) + 2 * p * rec_lmiz) * rec_lmiz
end
