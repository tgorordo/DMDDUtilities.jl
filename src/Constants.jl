# Constants.jl
#
# Physical constants for DM-nucleon models: the CODATA 2022 recommended values, from
# PhysicalConstants.jl where it has them. The speed of light and ħ come from Unitful, where
# they are exact in the SI.

using PhysicalConstants: CODATA2022

"The proton mass ``m_p``, in GeV (CODATA 2022)."
const m_p = uconvert(_UM, float(CODATA2022.m_p) * _c^2)

"The neutron mass ``m_n``, in GeV (CODATA 2022)."
const m_n = uconvert(_UM, float(CODATA2022.m_n) * _c^2)

"""
    mN

The average nucleon mass ``m_N = (m_p + m_n)/2``, in GeV (CODATA 2022): the nucleon mass of
the nonrelativistic effective theory, which sets the scale of ``\\vec q/m_N`` in its
operators. It equals `NRNucDMResponses.mN`.
"""
const mN = (m_p + m_n) / 2

"The fine-structure constant ``\\alpha`` (CODATA 2022)."
const α_em = float(CODATA2022.α)

"""
    e_em

The elementary charge in natural Heaviside-Lorentz units, ``e = \\sqrt{4\\pi\\alpha}`` (with
``\\alpha`` of CODATA 2022): the coupling of the photon, and through kinetic mixing of a dark
photon, to unit charge.
"""
const e_em = sqrt(4π * α_em)

"""
    g_p

The proton g-factor ``g_p = 2\\mu_p/\\mu_N``, with ``\\mu_N`` the nuclear magneton: CODATA 2022,
``5.5856946893(16)`` (PhysicalConstants.jl does not carry it). With [`g_n`](@ref), it sets the
nucleons' magnetic couplings, e.g. to a dark photon.
"""
const g_p = 5.5856946893

"""
    g_n

The neutron g-factor ``g_n = 2\\mu_n/\\mu_N``: CODATA 2022, ``-3.82608552(90)``
(PhysicalConstants.jl does not carry it). See [`g_p`](@ref).
"""
const g_n = -3.82608552
