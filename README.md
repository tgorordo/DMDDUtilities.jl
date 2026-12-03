# DMDDUtilities.jl
*A julia package for DM DD calculation utilities and interop between [StandardHaloModelsPP.jl](https://github.com/tgorordo/StandardHaloModelsPP.jl)
and [NRNucDMResponses.jl](https://github.com/tgorordo/NRNucDMResponses.jl).*

`DMDDUtilities.jl` Provides an assortment of functions for Dark Matter (DM) Direct-Detection (DD) phenomenology analysis
by combining and building off of [StandardHaloModelsPP.jl](https://github.com/tgorordo/StandardHaloModelsPP.jl)
(DM Halo Model velocity integrations) and [NRNucDMResponses.jl](https://github.com/tgorordo/NRNucDMResponses.jl)
(providing a DM-Nuclear scattering matrix to be integrated). 

e.g. with the setup
```julia
using NaturallyUnitful, IsotopeTable
using DMDDUtilities, StandardHaloModelsPP
import NRNucDMResponses as NNDMR

# target isotope
const XE131 = isotopes[:Xe, 131]

# incident DM mass
mχ = 100.0u"GeV"

# reference SI NREFT model
σp = 1e-45u"cm^2" # cx
c1 = sqrt(π * σp / (1u"ħ" * 1u"c")^2) / NNDMR.μ(NNDMR.mN, mχ)

sieft = NNDMR.EFT(NNDMR.NUC_BASIS, NNDMR.EFTCoeffs((:O1_p, :O1_n) => q2 -> (c1, c1)), NNDMR.m_v;
            params = (; mχ, spin = 1 // 2))

# reference helm M2 independent of NRNucDMResponses.jl internals
m2(i, q, v; δ) = NNDMR.helmM2(si, i, q, v; δ)
```
`DMDDUtilities.jl` provides the following:

## Kinematics

```julia
vmin(Xe131, mχ, 10u"keV"; δ = 50u"keV")                 # in km/s
eRwindow(Xe131, mχ; δ = 50u"keV")                       # (eRlo, eRhi) open to the halo
vminwindow(Xe131, mχ, 5u"keV", 55u"keV"; δ = 50u"keV")  # slowest DM reaching the window
mχthreshold(Xe131, 5u"keV", 55u"keV"; δ = 120u"keV")    # lightest DM reaching the window
```

## Cross-Sections

docs TODO

## Spectra & Rates

```julia
dRTdER(m2, Xe131, mχ, 10u"keV")                          # one recoil energy, keV⁻¹ kg⁻¹ d⁻¹
dRTdER(m2, Xe131, mχ, range(1, 100, 200) .* u"keV")      # a spectrum, on threads
RT(m2, Xe131, mχ; eRmin = 5u"keV", eRmax = 55u"keV")     # total rate in a window, kg⁻¹ d⁻¹
```

## Utilities

### Constants & Targets
Constants are mostly derived from CODATA2022 values via [PhysicalConstants.jl](https://github.com/JuliaPhysics/PhysicalConstants.jl);
of note:

- `m_p`, `m_n` and `mN = (m_p + m_n)/2` in GeV. `mN` agrees with the nucleon mass used in `NRNucDMResponses.mN` for the EFT operators.
- `α_em` and `e_em = √(4πα)` provides the elementary charge in natural (Heaviside-Lorentz) units for EFT-coefficient building.
- Nucleon g-factors `g_p` and `g_n` are also available for coefficient building.

`Target`s provide grouped sets of isotopes from [IsotopeTable.jl](https://github.com/Gregstrq/IsotopeTable.jl)
weighted by mass-fraction
```julia
xe = Target(:Xe) # natural xenon, all 9 isotopes
xe7 = Target([isotopes[:Xe, A] for A in (128, 129, 130, 131, 132, 134, 136)])
```
and may be passed to `dRTdER` and `RT` for the appropriate weight-summed rate(spectra).

### Detectors & Limits
`Detector`s group together a `Target` with an energy-recoil sensitivity window, a detector exposure,
and an `nlimit` number of excluded events (e.g. w/ no background 2.3 events excludes at 90% confidence when no events are seen).


```julia
LZ = Detector("LZ", xe; eRmin = 5u"keV", eRmax = 55u"keV",
              exposure = 4.2u"Mg" * 365u"d", nlimit = 2.3)

n = events(m2, LZ, mχ) # expected signal events
```

Some limits on simple coupling parameters can be set using `couplinglimit(det, n; power)` where `power` provides the power-
dependence of the rate on the parameter (e.g. the reference SI cross-section is `power=1`):
```julia
σlim = 1e-45u"cm^2" * couplinglimit(LZ, n; power = 1)
```

### Cached Computations

Long/large parameter scans can be expensive, but follow some common patterns that allow for some caching
(to e.g. make notebooks and plotting more convenient). Functions are automatically multi-threaded where possible.

Cache utilities save their caches to disk at `cachedir()` which defaults to 
`ENV["DMDD_CACHEDIR"]` if that is set, and otherwise a `_cache` directory next to the active
project.

`DiskCache(name)` manages a dictionary saved to `name.jld2` that can be filled with
  `fillcache!(f, c, points)` evaluating `f(p...)` for argument tuples `p` not yet keyed into the cache.
  Individual values can be stored by the usual `c[args] = v`, and individual evaluations can be conditionally
  run (on a cache miss) using `memo(f, c, args...)`.
  To read out of the cache use `get(c, args, default)`, and entries may be pruned with `purge!(pred, c)`.

`cached(f, name; deps)` is helpful (esp. in notebooks) for cacheing a result to be re-evaluated only when `deps` change.

Macros `@diskcache "name"`, `@cached deps = (a, b) x = expr` and `@diskmemo f(...) = ... ` name their caches according
to the file/notebook they appear in and so can automatically avoid collisions.

docs TODO - esp. `@diskmemo` provides a bunch of additional options.

## Development

`just test` runs (multi-threaded) tests including Aqua, `just format` applies
JuliaFormatter, and `just bench` runs the benchmarks of `test/runbench.jl`.
