"""
    DMDDUtilities

Dark matter direct-detection phenomenology on top of the halo integrals of
StandardHaloModelsPP: kinematics, cross-sections and event rates for any squared matrix
element, multi-isotope targets, detectors and the limits they set, and disk caches for long
parameter scans.

The physics enters as a squared matrix element: a function (or callable object)

    M2(i::Isotope, q::Unitful.Energy, v; δ::Unitful.Energy)

of the target isotope `i`, the momentum transfer `q` and the DM-nucleus relative velocity
`v`, returning the spin-averaged nonrelativistic ``|\\mathcal{M}|^2`` with mass dimension
``-4`` (e.g. in GeV⁻⁴), in the normalization where
``d\\sigma/dq^2 = |\\mathcal{M}|^2/4\\pi v^2``. Here `v` is a speed, or a velocity 3-vector for
direction-dependent physics (`speedonly = false`), and `δ` is the DM mass splitting of
inelastic scattering. For `NRNucDMResponses`, with a nuclear response table `tabs[i]` per
isotope:

    M2(i, q, v; δ) = NRNucDMResponses.M2(eft, i, tabs[i], q, v; δ)

`NRNucDMResponses.helmM2` gives the coherent Helm-form-factor model, including the standard
spin-independent benchmark.

Division of labor: StandardHaloModelsPP owns the halo (velocity distributions, ephemeris,
lab frame, escape-speed support, uncertainties, and integrals of kernels against the
distribution); this package owns the particle and target physics (isotopes, kinematics,
cross-sections, rates, detectors and limits) and the choice of integration order.

Like StandardHaloModelsPP's integrators, every rate evaluates the central values of a
`Measurement` halo's parameters unless `uncertainty = true`, which propagates them (through
both the halo integral and the density prefactor) at typically 30-90 times the cost.
"""
module DMDDUtilities

using LinearAlgebra: norm
using Integrals
using Integrals.SciMLBase: successful_retcode
using StaticArrays: SA
using NaturallyUnitful, IsotopeTable
using Measurements: Measurement, value, uncertainty
using StandardHaloModelsPP

export SPECTRUMUNIT, RATEUNIT
export m_p, m_n, mN, α_em, e_em, g_p, g_n
export getisotopes, getmostabundant, ζT, mT
export μ, eR, qR, vmin, vminwindow, q2max, eRmax, eRwindow, mχthreshold
export Target
export dσTdq2, dσTdcosθ, dσTdER, σT, difcxq2, difcxcos, difcxER, cxT
export dRTdER, RT
export Detector, events, couplinglimit
export DiskCache, memo, fillcache!, purge!, save!, cached, canon, cachedir, cacheof
export @diskcache, @diskmemo, @cached

include("Kinematics.jl")
include("Constants.jl")
include("Targets.jl")
include("CrossSections.jl")
include("Rates.jl")
include("Detectors.jl")
include("Caches.jl")

end # module DMDDUtilities
