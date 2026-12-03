# CrossSections.jl
#
# Differential and total DM-nucleus cross-sections from a squared matrix element.
#
# Every function here and in Rates.jl takes the physics as a squared matrix element `M2`, a
# function (or callable object) of the target isotope, the momentum transfer and the DM
# velocity,
#
#     M2(i::Isotope, q::Unitful.Energy, v; δ::Unitful.Energy)
#
# returning the spin-averaged nonrelativistic |𝓜|² (mass dimension -4, e.g. GeV⁻⁴), with `v`
# a speed or (for direction-dependent physics) a velocity vector. See the package docstring.

@inline _dσTdq2(M2, i, q, v; δ) = M2(i, q, v; δ = δ) / (4π * _β(v)^2)
@inline _dσTdER(M2, i, mTi, q, v; δ) = 2mTi * _dσTdq2(M2, i, q, v; δ = δ)

"""
    dσTdq2(M2, i::Isotope, q::Unitful.Energy, v; δ = 0u"keV")

The differential cross-section per squared momentum transfer,
``\\frac{d\\sigma_T}{dq^2} = \\frac{|\\mathcal{M}|^2}{4\\pi v^2}``, in cm² keV⁻², for the squared
matrix element `M2(i, q, v; δ)` (see [`DMDDUtilities`](@ref)).
"""
dσTdq2(M2, i::Isotope, q::Unitful.Energy, v; δ::Unitful.Energy = 0.0u"keV") =
    uconvert(_USQ2, _dσTdq2(M2, i, q, v; δ) * _ħ2c2)
"ASCII alias of [`dσTdq2`](@ref)."
difcxq2(args...; kwargs...) = dσTdq2(args...; kwargs...)

"""
    dσTdcosθ(M2, i::Isotope, mχ::Unitful.Energy, q::Unitful.Energy, v; δ = 0u"keV")

The differential cross-section per cosine of the center-of-mass scattering angle,
``\\frac{d\\sigma_T}{d\\cos\\theta_\\text{cm}} = \\frac{\\mu_T^2}{2\\pi}|\\mathcal{M}|^2`` (from
``q^2 = 2\\mu_T^2v^2(1 - \\cos\\theta_\\text{cm})`` in elastic scattering), in cm².
"""
dσTdcosθ(
    M2,
    i::Isotope,
    mχ::Unitful.Energy,
    q::Unitful.Energy,
    v;
    δ::Unitful.Energy = 0.0u"keV",
) = uconvert(_USC, μ(i, mχ)^2 * M2(i, q, v; δ) / 2π * _ħ2c2)
"ASCII alias of [`dσTdcosθ`](@ref)."
difcxcos(args...; kwargs...) = dσTdcosθ(args...; kwargs...)

"""
    dσTdER(M2, i::Isotope, eR::Unitful.Energy, v; δ = 0u"keV")

The differential cross-section per recoil energy,
``\\frac{d\\sigma_T}{dE_R} = 2m_T\\frac{d\\sigma_T}{dq^2} = \\frac{m_T}{2\\pi v^2}|\\mathcal{M}|^2``,
in cm² keV⁻¹.
"""
function dσTdER(M2, i::Isotope, er::Unitful.Energy, v; δ::Unitful.Energy = 0.0u"keV")
    mTi = mT(i)
    return uconvert(_USE, _dσTdER(M2, i, mTi, _qR(mTi, er), v; δ) * _ħ2c2)
end
"ASCII alias of [`dσTdER`](@ref)."
difcxER(args...; kwargs...) = dσTdER(args...; kwargs...)

"""
    σT(M2, i::Isotope, mχ::Unitful.Energy, v; δ = 0u"keV", eRmin = 0u"keV", eRmax = Inf*u"keV",
       efficiency = nothing, alg = QuadGKJL(), kwargs...)

The total cross-section off isotope `i` at speed (or velocity) `v`, in cm²: the integral of
[`dσTdq2`](@ref) over the momentum transfers kinematically open at `v`, intersected with the
recoil range `[eRmin, eRmax]` and weighted by the detection `efficiency(eR)` if one is given.
Further `kwargs` (`reltol`, `abstol`, ...) go to the Integrals.jl `solve`; a warning is
issued if the integral does not converge.
"""
function σT(
    M2,
    i::Isotope,
    mχ::Unitful.Energy,
    v;
    δ::Unitful.Energy = 0.0u"keV",
    eRmin::Unitful.Energy = 0.0u"keV",
    eRmax::Unitful.Energy = (Inf)u"keV",
    efficiency = nothing,
    alg = QuadGKJL(),
    kwargs...,
)
    mTi = mT(i)
    q2lo = ustrip(_UQ2, 2mTi * eRmin)
    q2hi = ustrip(_UQ2, 2mTi * eRmax)
    I, ok =
        _σT(M2, i, mTi, μ(mTi, mχ), v, δ, q2lo, q2hi, efficiency, alg, NamedTuple(kwargs))
    ok || _warnunconverged("σT", 1, 1)
    return uconvert(_USC, I * _ħ2c2)
end
"ASCII alias of [`σT`](@ref)."
cxT(args...; kwargs...) = σT(args...; kwargs...)

# the detection efficiency at recoil energy e (1 without one)
@inline _eff(::Nothing, e) = true
@inline _eff(f, e) = f(e)

# The q² integral of dσ/dq² over the kinematic range at v (intersected with [q2lo, q2hi]),
# in natural units. Returns (σ, converged): it runs once per speed node inside the rate
# integrals, so convergence is tallied by the caller rather than warned per call.
function _σT(M2, i, mTi, μT, v, δ, q2lo::Real, q2hi::Real, eff, alg, kw)
    μ, β, d = ustrip(_UE, μT), _β(v), ustrip(_UE, δ)
    qm2, qp2 = if iszero(d)
        (0.0, 4μ^2 * β^2)                       # elastic: [0, 2μβ]
    else
        disc = 1 - 2d / (μ * β^2)               # q± = μβ(1 ± √(1 - 2δ/μβ²))
        if isfinite(disc) && disc >= 0
            s = sqrt(disc)
            ((μ * β * (1 - s))^2, (μ * β * (1 + s))^2)
        else
            (q2lo, q2lo)                        # below threshold: zero width
        end
    end
    lo = max(q2lo, qm2)
    hi = max(lo, min(q2hi, qp2))
    lo == hi && return zero(float(lo)) * (_UM2 * _UQ2), true
    k = function (q2, _)
        q = sqrt(q2 * _UQ2)
        w = _eff(eff, uconvert(_UE, q^2 / 2mTi))
        iszero(w) && return 0.0
        return w * ustrip(_UM2, _dσTdq2(M2, i, q, v; δ = δ))
    end
    sol = solve(IntegralProblem(k, (lo, hi)), alg; kw...)
    return sol.u * (_UM2 * _UQ2), _converged(sol, kw)
end
