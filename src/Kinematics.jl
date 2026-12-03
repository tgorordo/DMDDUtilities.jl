# Kinematics.jl
#
# Units, constants, isotope helpers and the nonrelativistic kinematics of (in)elastic
# DM-nucleus scattering: recoil energy and momentum transfer, the minimum DM speed for a
# recoil, and the recoil-energy window open to a halo.

## Units and constants ================================================================

const _c = 1u"c"
const _ħ2c2 = (1u"ħ" * 1u"c")^2

const _UM = u"GeV"
const _UV = u"km/s"
const _UE = u"keV"                    # E_R
const _UQ2 = u"keV^2"                 # q²
const _UM2 = u"GeV^-4"                # |𝓜|²
const _UNSE = u"GeV^-3"               # dσ/dE_R (natural units)
const _USQ2 = u"cm^2*keV^-2"          # dσ/dq²
const _USC = u"cm^2"                  # σ, dσ/dcos θ
const _USE = u"cm^2*keV^-1"           # dσ/dE_R
const _UDRDE = u"keV^-1*kg^-1*d^-1"   # dR/dE_R
const _UR = u"kg^-1*d^-1"             # R

"The unit of rate spectra ``dR/dE_R``: events per keV per kg of target per day."
const SPECTRUMUNIT = _UDRDE
"The unit of rates ``R``: events per kg of target per day."
const RATEUNIT = _UR

# speed as a fraction of c
@inline _β(v::Unitful.Velocity) = ustrip(NoUnits, v / _c)
@inline _β(v::AbstractVector{<:Unitful.Velocity}) = ustrip(NoUnits, norm(v) / _c)

## Isotopes ===========================================================================

"""
    getisotopes(element)

All isotopes of an element, given as an `Element`, a symbol or string (`:Xe`), an atomic
number, or one of its isotopes.
"""
getisotopes(i::Isotope) = isotopes[elements[i.symbol]]
getisotopes(e::Element) = isotopes[e]
getisotopes(s::Symbol) = isotopes[elements[s]]
getisotopes(s::AbstractString) = getisotopes(Symbol(s))
getisotopes(n::Integer) = isotopes[elements[n]]

"""
    getmostabundant(element)

The most abundant natural isotope of an element (any argument of [`getisotopes`](@ref)).
"""
getmostabundant(t) = argmax(i -> value(i.abundance), getisotopes(t))

"""
    ζT(i::Isotope)

The mass fraction of isotope `i` in its natural element,
``\\zeta_T = f_T m_T/\\sum_{T'} f_{T'} m_{T'}`` with ``f`` the natural abundances: the weight
of the isotope in a rate per unit mass of the natural element. Carries the abundances'
uncertainties (a `Measurement`); use `value` for the central value.
"""
ζT(i::Isotope) =
    i.abundance * value(i.mass) / sum(j -> j.abundance * value(j.mass), getisotopes(i))

"""
    mT(i::Isotope)

The mass of isotope `i` (its atomic mass), in GeV.
"""
mT(i::Isotope) = uconvert(_UM, value(i.mass) * _c^2)

## Kinematics =========================================================================

"""
    μ(m1, m2)
    μ(i::Isotope, m)

The reduced mass ``m_1m_2/(m_1 + m_2)``, in the units of `m1`; with an isotope, of its mass
[`mT`](@ref) and `m`.
"""
μ(m1, m2) = uconvert(unit(m1), m1 * m2 / (m1 + m2))
μ(i::Isotope, m) = μ(mT(i), m)

"""
    eR(i::Isotope, q::Unitful.Energy)
    eR(i::Isotope) -> q -> eR(i, q)

The recoil energy ``E_R = q^2/2m_T`` of isotope `i` for momentum transfer `q`, in keV.
"""
eR(i::Isotope, q::Unitful.Energy) = uconvert(_UE, q^2 / 2mT(i))
eR(i::Isotope) = q -> eR(i, q)

"""
    qR(i::Isotope, eR::Unitful.Energy)
    qR(i::Isotope) -> eR -> qR(i, eR)

The momentum transfer ``q = \\sqrt{2m_TE_R}`` for recoil energy `eR` of isotope `i`, in keV.
"""
qR(i::Isotope, er::Unitful.Energy) = uconvert(_UE, sqrt(2mT(i) * er))
qR(i::Isotope) = er -> qR(i, er)

@inline _qR(mTi, er) = uconvert(_UE, sqrt(2mTi * er))

"""
    vmin(i::Isotope, mχ::Unitful.Energy, eR::Unitful.Energy; δ = 0u"keV")

The minimum DM speed (in the detector frame) that can produce a recoil of energy `eR` off
isotope `i`, for DM of mass `mχ` with mass splitting `δ` between the outgoing and the
incoming DM state (``\\delta > 0`` endothermic, ``\\delta < 0`` exothermic):

```math
v_\\text{min} = \\frac{1}{\\sqrt{2m_TE_R}}\\left|\\frac{m_TE_R}{\\mu_T} + \\delta\\right| .
```

It is `Inf` at `eR == 0` when `δ != 0`.
"""
function vmin(
    i::Isotope,
    mχ::Unitful.Energy,
    er::Unitful.Energy;
    δ::Unitful.Energy = 0.0u"keV",
)
    mTi = mT(i)
    return _vmin(mTi, μ(mTi, mχ), er, δ)
end

@inline _vmin(mTi, μT, eR, δ) = uconvert(
    _UV,
    _βmin(ustrip(_UE, mTi), ustrip(_UE, μT), ustrip(_UE, eR), ustrip(_UE, δ)) * _c,
)

@inline function _βmin(mt::Real, mu::Real, e::Real, d::Real)
    e <= zero(e) && return iszero(d) ? zero(float(e)) : oftype(float(e), Inf)
    return abs(mt * e / mu + d) / sqrt(2mt * e)
end

# vmin for the halo integrals, capped at the halo's support, where the integral vanishes
@inline _vminlab(mTi, μT, e, δ, vmax) = min(_vmin(mTi, μT, e, δ), vmax)

# the largest lab-frame speed with halo support, as a plain integration limit
# (StandardHaloModelsPP.vmaxlab follows the halo's precision; limits want its value)
@inline _vmaxlab(halo::HaloModel, time) = value(vmaxlab(halo, time))

"""
    vminwindow(i::Isotope, mχ::Unitful.Energy, eRmin::Unitful.Energy, eRmax::Unitful.Energy;
               δ = 0u"keV")

The smallest [`vmin`](@ref) over the recoil window `[eRmin, eRmax]`: DM slower than this
cannot produce any recoil in the window. ``v_\\text{min}(E_R)`` falls to its minimum at
``E_R^* = \\mu_T|\\delta|/m_T`` (where it is ``\\sqrt{2\\delta/\\mu_T}`` for ``\\delta > 0``, and
zero for ``\\delta < 0``) and rises after it, so this is ``v_\\text{min}`` at ``E_R^*`` clamped to
the window. Rate integrals over a window start their speed integral here.
"""
function vminwindow(
    i::Isotope,
    mχ::Unitful.Energy,
    lo::Unitful.Energy,
    hi::Unitful.Energy;
    δ::Unitful.Energy = 0.0u"keV",
)
    mTi = mT(i)
    return _vminwindow(mTi, μ(mTi, mχ), lo, hi, δ)
end
function _vminwindow(mTi, μT, lo, hi, δ)
    estar = uconvert(_UE, μT * abs(δ) / mTi)
    return _vmin(mTi, μT, clamp(estar, lo, max(lo, hi)), δ)
end

"""
    q2max(i::Isotope, mχ::Unitful.Energy, v)

The largest squared momentum transfer ``(2\\mu_Tv)^2`` of elastic scattering at speed (or
velocity) `v`, in keV².
"""
q2max(i::Isotope, mχ::Unitful.Energy, v) = uconvert(_UQ2, 4_β(v)^2 * μ(i, mχ)^2)

"""
    eRmax(i::Isotope, mχ::Unitful.Energy, v)

The largest recoil energy ``2\\mu_T^2v^2/m_T`` of elastic scattering at speed (or velocity)
`v`, in keV.
"""
eRmax(i::Isotope, mχ::Unitful.Energy, v) = uconvert(_UE, q2max(i, mχ, v) / 2mT(i))

"""
    eRwindow(i::Isotope, mχ::Unitful.Energy; δ = 0u"keV", halo = SHM, time = T0)
    eRwindow(i::Isotope, mχ::Unitful.Energy, v; δ = 0u"keV")

The recoil-energy window `(eRlo, eRhi)`, in keV, of the recoils that DM within the halo's
reach can produce: those with ``v_\\text{min}(E_R)`` at most the halo's largest lab-frame
speed (`vmaxlab(halo, time)`), or at most the speed `v` if one is given. The window has zero
width when the process is kinematically forbidden. `time` is any `TimeLike` of
StandardHaloModelsPP.
"""
function eRwindow(
    i::Isotope,
    mχ::Unitful.Energy;
    δ::Unitful.Energy = 0.0u"keV",
    halo::HaloModel = SHM,
    time::TimeLike = T0,
)
    return eRwindow(i, mχ, _vmaxlab(halo, time); δ)
end
function eRwindow(i::Isotope, mχ::Unitful.Energy, v; δ::Unitful.Energy = 0.0u"keV")
    mTi = mT(i)
    lo, hi = _eRwindow(ustrip(_UE, mTi), ustrip(_UE, μ(mTi, mχ)), _β(v), ustrip(_UE, δ))
    return (lo * _UE, hi * _UE)
end

# the roots of (m_T E/μ_T + δ)² = 2 m_T E β², between which v_min(E) ≤ β (all in keV)
@inline function _eRwindow(mT::Real, mu::Real, βmax::Real, d::Real)
    a = mT / mu
    A = a^2
    B = 2 * (a * d - mT * βmax^2)
    C = d^2
    D = B^2 - 4A * C
    z = zero(float(D))
    D < z && return (z, z)
    s = sqrt(D)
    return (max(z, (-B - s) / 2A), max(z, (-B + s) / 2A))
end

# the kinematic window intersected with [eRmin, eRmax], in plain keV
@inline function _eRintersect(mTi, μT, βmax, δ, eRmin, eRmax)
    lo, hi = _eRwindow(ustrip(_UE, mTi), ustrip(_UE, μT), βmax, ustrip(_UE, δ))
    lo = max(lo, ustrip(_UE, eRmin))
    hi = min(hi, ustrip(_UE, eRmax))
    return (lo, max(lo, hi))
end

"""
    mχthreshold(i::Isotope, eRmin::Unitful.Energy, eRmax::Unitful.Energy; δ = 0u"keV",
                halo = SHM, time = T0, lo = 0.1u"GeV", hi = 1e5u"GeV")

The smallest DM mass whose kinematic window ([`eRwindow`](@ref)) overlaps the recoil window
`[eRmin, eRmax]` of isotope `i`, found by bisection in ``\\log m_\\chi`` between `lo` and `hi`:
lighter DM cannot produce a recoil in the window at all, and its rate there is exactly zero.
Returns `lo` if already `lo` reaches the window and `Inf` GeV if not even `hi` does. For a
[`Detector`](@ref), the smallest over its target's isotopes.
"""
function mχthreshold(
    i::Isotope,
    eRmin::Unitful.Energy,
    eRmax::Unitful.Energy;
    δ::Unitful.Energy = 0.0u"keV",
    halo::HaloModel = SHM,
    time::TimeLike = T0,
    lo::Unitful.Energy = 0.1u"GeV",
    hi::Unitful.Energy = 1e5u"GeV",
)
    vmax = _vmaxlab(halo, time)
    function open(m)
        wlo, whi = eRwindow(i, m, vmax; δ)
        return max(wlo, eRmin) < min(whi, eRmax)
    end
    open(hi) || return Inf * _UM
    open(lo) && return uconvert(_UM, lo)
    x, y = log(ustrip(_UM, lo)), log(ustrip(_UM, hi))   # bisect in log mχ
    for _ = 1:60
        z = (x + y) / 2
        open(exp(z) * _UM) ? (y = z) : (x = z)
    end
    return exp(y) * _UM
end
