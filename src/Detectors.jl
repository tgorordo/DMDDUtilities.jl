# Detectors.jl
#
# Detectors (a target, a recoil window, an exposure and a signal-event limit), expected
# event counts, and the limits on couplings or cross-sections they imply.

"""
    Detector(name, target; eRmin, eRmax, exposure, nlimit, efficiency = nothing)

An experiment, as far as a signal-only exclusion needs it: a [`Target`](@ref) (or a single
`Isotope`), the recoil window `[eRmin, eRmax]` of the analysis, the `exposure` (target mass
times live time, any mass × time unit, e.g. `4.2u"Mg" * 365u"d"` or `200u"Mg*yr"`), an
optional detection `efficiency(eR)`, and `nlimit`, the number of signal events the result
excludes. For instance, with no events observed and no background, `nlimit = 2.3` excludes
at 90% confidence (the Poisson mean with probability 0.1 of zero events); for a projection,
it is the signal the experiment is expected to be sensitive to.

See [`events`](@ref) for the expected number of signal events and [`couplinglimit`](@ref) for
the limit they imply.
"""
struct Detector{F}
    name::String
    target::Target
    eRmin::typeof(1.0u"keV")
    eRmax::typeof(1.0u"keV")
    exposure::typeof(1.0u"kg*d")
    nlimit::Float64
    efficiency::F
    function Detector(
        name::AbstractString,
        target::Target;
        eRmin::Unitful.Energy,
        eRmax::Unitful.Energy,
        exposure::Unitful.Quantity,
        nlimit::Real,
        efficiency = nothing,
    )
        eRmin < eRmax || throw(ArgumentError("Detector: need eRmin < eRmax"))
        nlimit > 0 || throw(ArgumentError("Detector: need nlimit > 0"))
        new{typeof(efficiency)}(
            String(name),
            target,
            uconvert(u"keV", float(eRmin)),
            uconvert(u"keV", float(eRmax)),
            uconvert(u"kg*d", float(exposure)),
            Float64(nlimit),
            efficiency,
        )
    end
end
Detector(name::AbstractString, i::Isotope; kwargs...) = Detector(name, Target(i); kwargs...)

Base.show(io::IO, d::Detector) = print(io, "Detector(", d.name, ")")
function Base.show(io::IO, ::MIME"text/plain", d::Detector)
    print(
        io,
        "Detector ",
        d.name,
        ": ",
        d.target,
        ", E_R ∈ [",
        d.eRmin,
        ", ",
        d.eRmax,
        "], exposure ",
        uconvert(u"kg*yr", d.exposure),
        ", excludes ",
        d.nlimit,
        " events",
        d.efficiency === nothing ? "" : ", with an efficiency",
    )
end

"""
    events(M2, det::Detector, mχ::Unitful.Energy; kwargs...)
    events(rate, det::Detector)

The expected number of signal events in detector `det`: its exposure times the rate
[`RT`](@ref) over its window and with its efficiency, summed over its target's isotopes with
their weights. `kwargs` (`δ`, `halo`, `time`, tolerances, ...) go to [`RT`](@ref).

The second form takes the per-isotope rates from a function `rate(i::Isotope)`, which
should return the rate of isotope `i` over the detector's window, as a `Quantity` or as a
plain number in [`RATEUNIT`](@ref). That is the place to put a cache of isotope rates, which
detectors sharing a window can reuse.
"""
events(M2, det::Detector, mχ::Unitful.Energy; kwargs...) = events(
    i -> RT(
        M2,
        i,
        mχ;
        eRmin = det.eRmin,
        eRmax = det.eRmax,
        efficiency = det.efficiency,
        kwargs...,
    ),
    det,
)
function events(rate, det::Detector)
    R = sum(w * _asrate(rate(i)) for (i, w) in det.target)
    return uconvert(NoUnits, det.exposure * R)
end
_asrate(r::Unitful.Quantity) = r
_asrate(r::Real) = r * _UR

"""
    couplinglimit(det::Detector, n; power = 2)
    couplinglimit(M2, det::Detector, mχ::Unitful.Energy; power = 2, kwargs...)

The limit that detector `det` sets on a coupling ``g`` on which the rate depends as
``g^\\text{power}``, given the expected number of events `n` at ``g = 1``: the value
``(n_\\text{lim}/n)^{1/\\text{power}}`` at which the expected signal reaches `det.nlimit`. With
`M2`, the events are computed at the model's couplings by [`events`](@ref) (with `kwargs`).

Use `power = 2` for a coupling in the amplitude (``|\\mathcal{M}|^2 \\propto g^2``),
`power = 4` for one that enters it squared, and `power = 1` for a cross-section: for a
reference cross-section ``\\sigma_0`` in `M2`, the limit is ``\\sigma_0`` times the result.
It is `Inf` when no events are expected.
"""
couplinglimit(det::Detector, n; power::Real = 2) = (det.nlimit / n)^(1 / power)
couplinglimit(M2, det::Detector, mχ::Unitful.Energy; power::Real = 2, kwargs...) =
    couplinglimit(det, events(M2, det, mχ; kwargs...); power)

mχthreshold(det::Detector; kwargs...) =
    minimum(mχthreshold(i, det.eRmin, det.eRmax; kwargs...) for i in det.target.isotopes)
