# Rates.jl
#
# Differential and total event rates: the cross-sections of CrossSections.jl integrated
# against the halo of StandardHaloModelsPP, for single isotopes and for targets.

## Option and convergence helpers ======================================================

# the keyword options actually given (not `nothing`), so that StandardHaloModelsPP's own
# defaults apply to the rest
_given(; kw...) = (; (k => v for (k, v) in pairs(kw) if v !== nothing)...)

# The halo the integrals use: its central values unless uncertainties are requested, as in
# StandardHaloModelsPP's integrators, so that a rate's prefactor (ρ₀) and its halo integral
# follow the same policy.
_halo(halo::HaloModel, uncertainty::Bool) = uncertainty ? halo : value(halo)

# Whether a raw Integrals.jl solution converged. Its QuadGK and HCubature wrappers report
# ReturnCode.Success even when the solver stopped at `maxiters` short of the tolerance;
# those solvers only stop once the error estimate meets max(abstol, reltol·|u|) or the
# budget runs out, so the estimate tells. `kw` holds the solve's tolerances (Integrals.jl's
# defaults otherwise). StandardHaloModelsPP applies the same check to its own solutions.
function _converged(sol, kw)
    successful_retcode(sol.retcode) || return false
    sol.resid === nothing && return true
    tol = max(get(kw, :abstol, 0.0), get(kw, :reltol, sqrt(eps())) * abs(value(sol.u)))
    return value(sol.resid) ≤ tol * (1 + 1e-6)
end

_warnunconverged(name, nbad, n) =
    @warn "$name: $nbad of $n integrals did not converge, so the result may be " *
          "inaccurate. Loosen `reltol`/`abstol` or raise `maxiters`."

## Prefactors ===========================================================================

# Rate integrals default to a purely relative tolerance: their magnitude scales with the
# cross-section, so any fixed absolute tolerance in stripped units would either dominate or
# mean nothing. A `Quantity` abstol, in the result's units, can still be passed.
const _RATE_ABSTOL = 0.0

_measure(speedonly::Bool) = speedonly ? :speed : :velocity

# n_χ n_T c (ħc)² for a (precision-resolved) halo and target mass
_rateprefactor(halo, mχ, mTi) =
    uconvert(u"cm^-3", halo.ρ₀ / mχ) * uconvert(u"kg^-1", _c^2 / mTi) * _c * _ħ2c2

## Rate spectra ==========================================================================

"""
    dRTdER(M2, i::Isotope, mχ::Unitful.Energy, eR::Unitful.Energy; δ = 0u"keV", halo = SHM,
           time = T0, efficiency = nothing, speedonly = true, uncertainty = false,
           alg = nothing, reltol = nothing, abstol = 0, kwargs...)
    dRTdER(M2, i::Isotope, mχ::Unitful.Energy, eRs::AbstractVector; ...,
           ensemblealg = EnsembleThreads())
    dRTdER(M2, t::Target, mχ, eR or eRs; ...)

The differential event rate per recoil energy, in events per keV per kg of target per day
([`SPECTRUMUNIT`](@ref)),

```math
\\frac{dR_T}{dE_R} = \\frac{\\rho_0}{m_\\chi}\\frac{1}{m_T}\\int_{v > v_\\text{min}(E_R)}
v\\,f_\\text{lab}(\\vec v, t)\\,\\frac{d\\sigma_T}{dE_R}\\,d^3v ,
```

zero outside the kinematic window ([`eRwindow`](@ref)), times the detection
`efficiency(eR)` if one is given. For a [`Target`](@ref) it is the weighted sum over its
isotopes.

`M2(i, q, v; δ)` is the squared matrix element (see [`DMDDUtilities`](@ref)). By default
(`speedonly = true`) it is called with speeds and integrated against the speed
distribution; set `speedonly = false` if it depends on the direction of the DM velocity,
which it then receives as a 3-vector.

Given a vector of recoil energies, the spectrum is a SciML ensemble of halo integrals, on
threads by default (start Julia with `-t auto`); one warning reports any points that did
not converge. `alg` and `reltol` default to StandardHaloModelsPP's for the halo integral
(`QuadGKJL` and 1e-6 for speeds, `HCubatureJL` and 1e-4 for velocities); `abstol` defaults to
0, a purely relative tolerance. `halo` is any `HaloModel` and `time` any `TimeLike` of
StandardHaloModelsPP. With `uncertainty = true` the uncertainties of a `Measurement` halo
are propagated (typically 30-90 times slower); otherwise its central values are used.
"""
function dRTdER(
    M2,
    i::Isotope,
    mχ::Unitful.Energy,
    er::Unitful.Energy;
    δ::Unitful.Energy = 0.0u"keV",
    halo::HaloModel = SHM,
    time::TimeLike = T0,
    efficiency = nothing,
    speedonly::Bool = true,
    uncertainty::Bool = false,
    alg = nothing,
    reltol = nothing,
    abstol = _RATE_ABSTOL,
    kwargs...,
)
    w = _eff(efficiency, er)
    iszero(w) && return zero(1.0 * _UDRDE)
    halo = _halo(halo, uncertainty)
    mTi = mT(i)
    q = _qR(mTi, er)
    vm = _vminlab(mTi, μ(mTi, mχ), er, δ, _vmaxlab(halo, time))
    kern = v -> _β(v) * _dσTdER(M2, i, mTi, q, v; δ = δ)
    integrate = speedonly ? speedint : velint
    I = integrate(
        halo,
        time,
        kern;
        vmin = vm,
        uncertainty,
        _given(; alg, reltol, abstol)...,
        kwargs...,
    )
    return uconvert(_UDRDE, w * _rateprefactor(halo, mχ, mTi) * I)
end

function dRTdER(
    M2,
    i::Isotope,
    mχ::Unitful.Energy,
    eRs::AbstractVector{<:Unitful.Energy};
    δ::Unitful.Energy = 0.0u"keV",
    halo::HaloModel = SHM,
    time::TimeLike = T0,
    efficiency = nothing,
    speedonly::Bool = true,
    uncertainty::Bool = false,
    alg = nothing,
    abstol = _RATE_ABSTOL,
    ensemblealg = EnsembleThreads(),
    kwargs...,
)
    isempty(eRs) && return typeof(1.0 * _UDRDE)[]
    halo = _halo(halo, uncertainty)
    mTi = mT(i)
    μT = μ(mTi, mχ)
    vmax = _vmaxlab(halo, time)
    # one problem, remade per energy: E_R enters as the kernel parameter, and sets vmin
    kern = (v, e) -> _β(v) * _dσTdER(M2, i, mTi, _qR(mTi, e), v; δ = δ)
    hp = HaloIntegralProblem(
        halo,
        time,
        kern;
        measure = _measure(speedonly),
        uncertainty,
        vmin = _vminlab(mTi, μT, first(eRs), δ, vmax),
        p = first(eRs),
    )
    ens = EnsembleProblem(
        hp;
        prob_func = (prob, ctx) -> begin
            e = eRs[ctx.sim_id]
            remake(prob; vmin = _vminlab(mTi, μT, e, δ, vmax), p = e)
        end,
    )
    sols = solve(ens, alg, ensemblealg; trajectories = length(eRs), abstol, kwargs...)
    nbad = count(!successful_retcode, sols.u)
    nbad > 0 && _warnunconverged("dRTdER", nbad, length(eRs))
    pre = _rateprefactor(halo, mχ, mTi)
    return [
        uconvert(_UDRDE, _eff(efficiency, e) * pre * s.u) for (e, s) in zip(eRs, sols.u)
    ]
end

dRTdER(M2, t::Target, mχ::Unitful.Energy, er::Unitful.Energy; kwargs...) =
    sum(w * dRTdER(M2, i, mχ, er; kwargs...) for (i, w) in t)
dRTdER(
    M2,
    t::Target,
    mχ::Unitful.Energy,
    eRs::AbstractVector{<:Unitful.Energy};
    kwargs...,
) = sum(w .* dRTdER(M2, i, mχ, eRs; kwargs...) for (i, w) in t)

## Total rates ===========================================================================

"""
    RT(M2, i::Isotope, mχ::Unitful.Energy; δ = 0u"keV", eRmin = 0u"keV", eRmax = Inf*u"keV",
       efficiency = nothing, halo = SHM, time = T0, speedonly = true, uncertainty = false,
       order = :velocity, alg = nothing, inneralg = nothing, innerkwargs = (),
       reltol = nothing, abstol = nothing, kwargs...)
    RT(M2, t::Target, mχ; ...)

The total event rate per kg of target per day ([`RATEUNIT`](@ref)) of recoils in
`[eRmin, eRmax]`, weighted by the detection `efficiency(eR)` if one is given: the integral of
[`dRTdER`](@ref) over recoil energy. For a [`Target`](@ref) it is the weighted sum over its
isotopes. `M2`, `speedonly`, `halo`, `time` and `uncertainty` are as for [`dRTdER`](@ref).

The double integral can be done in three orders:
- `:velocity` (default): the halo integral outermost, of ``v\\,\\sigma_T(v)`` with the
  cross-section [`σT`](@ref) an inner ``q^2`` quadrature (`inneralg`, `innerkwargs`, by default
  `QuadGKJL` a decade tighter than the outer tolerance). The speed integral starts at
  [`vminwindow`](@ref), below which the window is closed; a `vmin` keyword overrides it.
- `:energy`: a recoil-energy quadrature outermost, of ``dR/dE_R``, each a halo integral (one
  `HaloIntegralProblem`, remade per node; `inneralg`, `innerkwargs` for it).
- `:cubature`: a joint ``(E_R, v)`` cubature against the frozen speed distribution (speed-only
  `M2` only; `inneralg`, `innerkwargs` for the distribution's angular integral when it is
  not analytic).

Inner integrals that do not converge are tallied and reported in one warning, as is the
outer one. The rate is exactly zero, with no integration, when the window is closed (see
[`mχthreshold`](@ref)).
"""
function RT(
    M2,
    i::Isotope,
    mχ::Unitful.Energy;
    δ::Unitful.Energy = 0.0u"keV",
    eRmin::Unitful.Energy = 0.0u"keV",
    eRmax::Unitful.Energy = (Inf)u"keV",
    efficiency = nothing,
    halo::HaloModel = SHM,
    time::TimeLike = T0,
    speedonly::Bool = true,
    uncertainty::Bool = false,
    order::Symbol = :velocity,
    alg = nothing,
    inneralg = nothing,
    innerkwargs = (),
    reltol = nothing,
    abstol = nothing,
    vmin = nothing,
    kwargs...,
)
    order in (:velocity, :energy, :cubature) ||
        throw(ArgumentError("order must be :velocity, :energy or :cubature, got :$order"))
    halo = _halo(halo, uncertainty)
    mTi = mT(i)
    μT = μ(mTi, mχ)
    vmax = _vmaxlab(halo, time)
    pre = _rateprefactor(halo, mχ, mTi)

    # a closed window: exactly zero, without integrating
    lo, hi = _eRintersect(mTi, μT, _β(vmax), δ, eRmin, eRmax)
    lo < hi || return zero(1.0 * _UR)

    if order === :velocity
        q2lo = ustrip(_UQ2, 2mTi * eRmin)
        q2hi = ustrip(_UQ2, 2mTi * eRmax)
        ia = something(inneralg, QuadGKJL())
        # explicit tolerances, to set the inner (q²) ones a decade tighter
        _reltol = something(reltol, speedonly ? 1e-6 : 1e-4)
        _abstol = something(abstol, _RATE_ABSTOL)
        _innerkw =
            isempty(innerkwargs) ? (reltol = _reltol / 10, abstol = _abstol / 10) :
            NamedTuple(innerkwargs)
        nbad = Threads.Atomic{Int}(0)   # inner q² integrals that did not converge
        kern = function (v)
            σ, ok = _σT(M2, i, mTi, μT, v, δ, q2lo, q2hi, efficiency, ia, _innerkw)
            ok || Threads.atomic_add!(nbad, 1)
            return _β(v) * σ
        end
        vlo = something(vmin, _vminwindow(mTi, μT, lo * _UE, hi * _UE, δ))
        integrate = speedonly ? speedint : velint
        I = integrate(
            halo,
            time,
            kern;
            vmin = min(vlo, vmax),
            uncertainty,
            reltol = _reltol,
            abstol = _abstol,
            _given(; alg)...,
            kwargs...,
        )
        nbad[] > 0 && @warn "RT(order = :velocity): $(nbad[]) inner cross-section " *
              "integrals did not converge, so the result may be inaccurate."
        return uconvert(_UR, pre * I)

    elseif order === :energy
        # one halo problem, remade per energy node, quiet: convergence is tallied once
        kern = (v, e) -> _β(v) * _dσTdER(M2, i, mTi, _qR(mTi, e), v; δ = δ)
        hp = HaloIntegralProblem(
            halo,
            time,
            kern;
            measure = _measure(speedonly),
            uncertainty,
            p = 1.0 * _UE,
        )
        nbad = Threads.Atomic{Int}(0)
        dR = function (e)
            w = _eff(efficiency, e)
            iszero(w) && return zero(1.0 * _UDRDE)
            s = solve(
                remake(hp; vmin = _vminlab(mTi, μT, e, δ, vmax), p = e),
                inneralg;
                abstol = _RATE_ABSTOL,
                innerkwargs...,
            )
            successful_retcode(s) || Threads.atomic_add!(nbad, 1)
            return uconvert(_UDRDE, w * pre * s.u)
        end
        oa = something(alg, QuadGKJL())
        kw =
            (; reltol = something(reltol, 1e-6), abstol = something(abstol, 0.0), kwargs...)
        sol = solve(
            IntegralProblem((e, _) -> ustrip(_UDRDE, dR(e * _UE)), (lo, hi)),
            oa;
            kw...,
        )
        _converged(sol, kw) || _warnunconverged("RT(order = :energy)", 1, 1)
        nbad[] > 0 && @warn "RT(order = :energy): $(nbad[]) inner halo integrals did " *
              "not converge, so the result may be inaccurate."
        return uconvert(_UR, sol.u * (_UDRDE * _UE))

    else # :cubature
        speedonly || throw(
            ArgumentError(
                "order = :cubature requires speedonly = true; " *
                "use order = :velocity or :energy for a directional M2",
            ),
        )
        _cubreltol = something(reltol, 1e-4)
        _cubabstol = something(abstol, 0.0)
        _fkw =
            isempty(innerkwargs) ?
            (;
                _given(; alg = inneralg)...,
                reltol = _cubreltol / 10,
                abstol = _cubabstol / 10,
            ) : (; _given(; alg = inneralg)..., innerkwargs...)
        # the speed distribution frozen once (frame and normalizations), quiet inside
        fs = fχspeed(halo, time; uncertainty, _fkw...)
        k = function (x, _)
            e = x[1] * _UE
            w = _eff(efficiency, e)
            iszero(w) && return 0.0
            vlo = _vminlab(mTi, μT, e, δ, vmax)
            Δv = vmax - vlo
            v = vlo + x[2] * Δv
            f = ustrip(NoUnits, Δv * fs(v))
            return ustrip(_UNSE, w * f * _β(v) * _dσTdER(M2, i, mTi, _qR(mTi, e), v; δ = δ))
        end
        kw = (; reltol = _cubreltol, abstol = _cubabstol, kwargs...)
        sol = solve(
            IntegralProblem(k, (SA[lo, 0.0], SA[hi, 1.0])),
            something(alg, HCubatureJL());
            kw...,
        )
        _converged(sol, kw) || _warnunconverged("RT(order = :cubature)", 1, 1)
        return uconvert(_UR, pre * sol.u * (_UNSE * _UE))
    end
end

RT(M2, t::Target, mχ::Unitful.Energy; kwargs...) =
    sum(w * RT(M2, i, mχ; kwargs...) for (i, w) in t)
