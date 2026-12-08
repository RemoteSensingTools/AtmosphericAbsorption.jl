#=
The pCqSDHC line shape (partially-Correlated quadratic-Speed-Dependent Hard-Collision,
Tran/Ngo/Hartmann, JQSRT 2013) — the engine behind the Hartmann-Tran (HTP) and
speed-dependent Voigt profiles. Ported from HAPI's `pcqsdhc`. Returns the FULL complex
normalized shape; the real part is the profile, the imaginary part feeds line mixing.

Parameters (all cm⁻¹ except η): Γ0/Δ0 speed-averaged width/shift, Γ2/Δ2 their speed
dependence, νVC velocity-changing frequency, η correlation. With Γ2=Δ2=νVC=η=0 this
reduces exactly to the Voigt profile.
=#

# Shared A/B-term pattern of PART 2 and PART 4 (two CPF evaluations at Z1, Z2).
@inline _aterm(rpi, cte, W1, W2) = rpi * cte * (W1 - W2)
@inline function _bterm(rpi, csqrtY, c2t, Z1, W1, Z2, W2)
    h = _cdiv(rpi, 2 * csqrtY)
    return _cdiv(-1 + h * (1 - Z1^2) * W1 - h * (1 - Z2^2) * W2, c2t)
end

"""
    pcqsdhc(cpf, ν0, γd, Γ0, Γ2, Δ0, Δ2, νVC, η, ν) -> Complex

Complex normalized pCqSDHC line shape at wavenumber `ν` for a line at `ν0` with Doppler
HWHM `γd`. `real` is the line profile (cm), `imag` is used by first-order line mixing.
All arithmetic is in the argument type `FT`.

Known Float32 limits, not corrected here:
1. The detuning `Δν = ν − ν0` is formed from `ν` and `ν0` in Float32, so it carries
   their rounding: one ulp is 9.8e-4 cm⁻¹ at 13100 cm⁻¹ (O₂ A band), a sizeable
   fraction of a Doppler half width there. Pass Float64 where the detuning must be
   finer.
2. With speed dependence (`Γ2` or `Δ2` nonzero), the shape is built from the
   difference W1 − W2 of two CPF values, which cancels in the line wings; the
   Float32 profile `real` then has relative errors of 1e-4 to 1.5e-2 there (about
   8e-4 nine wavenumbers from a 0.02 cm⁻¹-wide Hartmann-Tran line), while the line
   core keeps a few 1e-7. Without speed dependence the profile is a single CPF
   value and stays within a few 1e-7.
"""
@inline function pcqsdhc(cpf::AbstractCPF, ν0::FT, γd::FT, Γ0::FT, Γ2::FT,
                         Δ0::FT, Δ2::FT, νVC::FT, η::FT, ν::FT) where {FT}
    cte = FT(SQRT_LN2) / γd
    rpi = FT(SQRT_PI)
    c0  = complex(Γ0, Δ0)
    c2  = complex(Γ2, Δ2)
    c0t = (1 - η) * (c0 - FT(1.5) * c2) + νVC
    c2t = (1 - η) * c2
    Δ   = ν0 - ν

    if iszero(c2t)                                        # PART 1: no speed-dependent width
        Z1 = (im * Δ + c0t) * cte
        W1 = w(cpf, im * Z1)
        Aterm = rpi * cte * W1
        Bterm = _cabs(Z1) ≤ 4000 ?
            rpi * cte * ((1 - Z1^2) * W1 + Z1 / rpi) :
            cte * (rpi * W1 + _cdiv(FT(0.5), Z1) - _cdiv(FT(0.75), Z1^3))
    else
        X      = _cdiv(im * Δ + c0t, c2t)
        Y      = _cinv((2 * cte * c2t)^2)
        csqrtY = (Γ2 - im * Δ2) / (2 * cte * (1 - η) * (Γ2^2 + Δ2^2))
        if _cabs(X) ≤ FT(3e-8) * _cabs(Y)                     # PART 2
            Z1 = (im * Δ + c0t) * cte
            Z2 = sqrt(X + Y) + csqrtY
            W1, W2 = w(cpf, im * Z1), w(cpf, im * Z2)
            Aterm = _aterm(rpi, cte, W1, W2)
            Bterm = _bterm(rpi, csqrtY, c2t, Z1, W1, Z2, W2)
        elseif _cabs(Y) ≤ FT(1e-15) * _cabs(X)                # PART 3: large-c2t asymptotic (unphysical for real spectra)
            sqrtXY = sqrt(X + Y)
            W1 = w(cpf, im * sqrtXY)
            if _cabs(sqrt(X)) ≤ 4000
                sqrtX = sqrt(X)
                Wb = w(cpf, im * sqrtX)
                Aterm = _cdiv(2rpi, c2t) * (1 / rpi - sqrtX * Wb)
                Bterm = _cinv(c2t) * (-1 + 2rpi * (1 - X - 2Y) * (1 / rpi - sqrtX * Wb)
                                        + 2rpi * sqrtXY * W1)
            else
                Aterm = _cinv(c2t) * (_cinv(X) - _cdiv(FT(1.5), X^2))
                Bterm = _cinv(c2t) * (-1 + (1 - X - 2Y) * (_cinv(X) - _cdiv(FT(1.5), X^2))
                                        + 2rpi * sqrtXY * W1)
            end
        else                                              # PART 4 (the general case)
            Z1 = sqrt(X + Y) - csqrtY
            Z2 = Z1 + 2 * csqrtY
            W1, W2 = w(cpf, im * Z1), w(cpf, im * Z2)
            Aterm = _aterm(rpi, cte, W1, W2)
            Bterm = _bterm(rpi, csqrtY, c2t, Z1, W1, Z2, W2)
        end
    end

    # Complex quotients go through `_cdiv`/`_cinv` so Float32 shapes stay in Float32.
    return _cdiv(Aterm, FT(π) * (1 - (νVC - η * (c0 - FT(1.5) * c2)) * Aterm + η * c2 * Bterm))
end

# Uniform per-line entry points (see profiles.jl). Each profile is pCqSDHC with a subset
# of its terms switched off: SDV zeroes νVC and η; Rautian zeroes the speed dependence
# (Γ2, Δ2) and correlation η; SD-Rautian keeps the speed dependence but zeroes η; HT keeps
# all. First-order (Rosenkranz) line mixing folds in as real(LS) + Y·imag(LS), reusing the
# complex shape — free, and zero when the line list carries no mixing coefficient (Y=0).
@inline function evaluate(::SpeedDependentVoigt, cpf::AbstractCPF, νI::FT, ν0::FT, p) where {FT}
    LS = pcqsdhc(cpf, ν0, p.γd, p.Γ0, p.Γ2, p.Δ0, p.Δ2, zero(FT), zero(FT), νI)
    return real(LS) + p.Y * imag(LS)
end
@inline function evaluate(::Rautian, cpf::AbstractCPF, νI::FT, ν0::FT, p) where {FT}
    LS = pcqsdhc(cpf, ν0, p.γd, p.Γ0, zero(FT), p.Δ0, zero(FT), p.νVC, zero(FT), νI)
    return real(LS) + p.Y * imag(LS)
end
@inline function evaluate(::SpeedDependentRautian, cpf::AbstractCPF, νI::FT, ν0::FT, p) where {FT}
    LS = pcqsdhc(cpf, ν0, p.γd, p.Γ0, p.Γ2, p.Δ0, p.Δ2, p.νVC, zero(FT), νI)
    return real(LS) + p.Y * imag(LS)
end
@inline function evaluate(::HartmannTran, cpf::AbstractCPF, νI::FT, ν0::FT, p) where {FT}
    LS = pcqsdhc(cpf, ν0, p.γd, p.Γ0, p.Γ2, p.Δ0, p.Δ2, p.νVC, p.η, νI)
    return real(LS) + p.Y * imag(LS)
end
