using DMDDUtilities
using NaturallyUnitful, IsotopeTable, StandardHaloModelsPP
using Measurements: Measurement, value
using Test

const D = DMDDUtilities
const Xe131 = isotopes[:Xe, 131]
const F19 = isotopes[:F, 19]

# The cache tests write here, never into a project directory.
const CACHE = mktempdir()
ENV["DMDD_CACHEDIR"] = CACHE

# @diskmemo defines a global constant, so it must be at top level.
const NCALLS = Threads.Atomic{Int}(0)
@diskmemo keep = isfinite gate = compute function slowsquare(
    x,
    y = 1;
    scale = 2,
    compute = true,
)
    Threads.atomic_add!(NCALLS, 1)
    return scale * x^2 + y
end

# The standard spin-independent benchmark, an independent check of the rates (the package
# leaves it to NRNucDMResponses.helmM2): a DM-proton cross-section σp, coherently enhanced and
# suppressed by the Helm form factor of Lewin & Smith,
#     |𝓜|² = (πσp/μp²)(Z + (A - Z)fn/fp)² F_H(q)².
function helmFF(A, q)
    c, a, s = (1.23 * A^(1 / 3) - 0.60)u"fm", 0.52u"fm", 0.9u"fm"
    rn = sqrt(c^2 + (7 / 3) * π^2 * a^2 - 5s^2)
    ħc = 1u"ħ" * 1u"c"
    x, z = ustrip(NoUnits, q * rn / ħc), ustrip(NoUnits, q * s / ħc)
    sph = abs(x) < 1e-3 ? 1 - x^2 / 10 : 3 * (sin(x) - x * cos(x)) / x^3    # 3j₁(x)/x
    return sph * exp(-z^2 / 2)
end
function siM2(σp, mχ; fnfp = 1)
    k = uconvert(u"GeV^-4", π * σp / (1u"ħ" * 1u"c")^2 / μ(mN, mχ)^2)
    return function (i, q, v; δ = 0u"keV")
        Z, A = i.atomic_number, i.mass_number
        return k * (Z + (A - Z) * fnfp)^2 * helmFF(A, q)^2
    end
end

# constant |𝓜|², for closed-form cross-sections
constM2(K) = (i, q, v; δ = 0u"keV") -> K

@testset "DMDDUtilities.jl" begin
    include("runaqua.jl")

    @testset "constants (CODATA 2022)" begin
        @test m_p ≈ 0.93827208943u"GeV" rtol = 1e-10
        @test m_n ≈ 0.93956542194u"GeV" rtol = 1e-10
        @test mN == (m_p + m_n) / 2
        @test α_em ≈ 1 / 137.035999177 rtol = 1e-10
        @test e_em ≈ sqrt(4π / 137.035999177) rtol = 1e-10
        @test (g_p, g_n) == (5.5856946893, -3.82608552)
    end

    @testset "kinematics" begin
        mχ = 50.0u"GeV"
        @test qR(Xe131, eR(Xe131, 30.0u"MeV")) ≈ 30.0u"MeV"
        @test eR(Xe131)(30.0u"MeV") == eR(Xe131, 30.0u"MeV")
        @test μ(1.0u"GeV", 1.0u"GeV") == 0.5u"GeV"
        @test μ(Xe131, mχ) ≈ mT(Xe131) * mχ / (mT(Xe131) + mχ)
        @test mT(Xe131) ≈ 121.9u"GeV" rtol = 1e-3
        # elastic: vmin = q/2μ
        q = qR(Xe131, 20.0u"keV")
        @test vmin(Xe131, mχ, 20.0u"keV") ≈ uconvert(u"km/s", q / (2μ(Xe131, mχ)) * 1u"c")
        @test vmin(Xe131, mχ, 0.0u"keV") == 0u"km/s"
        @test vmin(Xe131, mχ, 0.0u"keV"; δ = 50u"keV") == Inf * u"km/s"
        # the window edges are where vmin reaches the given speed
        v = 600.0u"km/s"
        for δ in [0.0, 30.0, -20.0]u"keV"
            lo, hi = eRwindow(Xe131, mχ, v; δ)
            @test vmin(Xe131, mχ, hi; δ) ≈ v rtol = 1e-9
            iszero(δ) || @test vmin(Xe131, mχ, lo; δ) ≈ v rtol = 1e-9
            @test vmin(Xe131, mχ, (lo + hi) / 2; δ) < v
        end
        @test eRwindow(Xe131, mχ, v)[2] ≈ eRmax(Xe131, mχ, v)
        @test q2max(Xe131, mχ, v) ≈ 2mT(Xe131) * eRmax(Xe131, mχ, v)
        @test eRwindow(Xe131, mχ; δ = 1u"MeV") == (0.0u"keV", 0.0u"keV")      # forbidden
        @test eRwindow(Xe131, mχ)[2] ≈ eRmax(Xe131, mχ, vmaxlab(SHM, T0))
        # vminwindow: vmin(lo) elastically, √(2δ/μ) when E* = μδ/m_T is inside the window
        @test vminwindow(Xe131, mχ, 5u"keV", 50u"keV") ≈ vmin(Xe131, mχ, 5u"keV")
        δ = 100.0u"keV"
        @test vminwindow(Xe131, mχ, 1u"keV", 100u"keV"; δ) ≈
              uconvert(u"km/s", sqrt(2δ / μ(Xe131, mχ)) * 1u"c") rtol = 1e-9
        @test vminwindow(Xe131, mχ, 80u"keV", 100u"keV"; δ) ≈ vmin(Xe131, mχ, 80u"keV"; δ)
        # the threshold mass is where the window first reaches the recoil range
        overlaps(m, δ) =
            ((a, b) = eRwindow(Xe131, m; δ); max(a, 5u"keV") < min(b, 55u"keV"))
        for δ in [0.0, 100.0]u"keV"
            m0 = mχthreshold(Xe131, 5u"keV", 55u"keV"; δ)
            @test overlaps(1.0001m0, δ) && !overlaps(0.9999m0, δ)
        end
        @test mχthreshold(Xe131, 5u"keV", 55u"keV"; δ = 10u"MeV") == Inf * u"GeV"
        @test getmostabundant(:Xe) == isotopes[:Xe, 132]
        @test getisotopes("Xe") == getisotopes(54) == getisotopes(Xe131)
        @test ζT(Xe131) isa Measurement && 0.2 < value(ζT(Xe131)) < 0.22
    end

    @testset "targets" begin
        nat = Target(:Xe)
        @test nat.name == "natXe" && length(nat) == 9
        @test sum(nat.weights) ≈ 1
        @test Target(Xe131).weights == [1.0] && Target(Xe131).name == "Xe131"
        sub = Target([isotopes[:Xe, 129], Xe131])
        @test sub.weights ≈ value.(ζT.(sub.isotopes)) && sum(sub.weights) < 1
        @test length(Target(:Xe; minabundance = 1)) == 7
        @test collect(sub) == collect(zip(sub.isotopes, sub.weights))
        @test_throws ArgumentError Target("x", [Xe131, Xe131], [0.5, 0.5])
        @test_throws ArgumentError Target("x", [Xe131], [0.5, 0.5])
        @test sprint(show, nat) == "Target(natXe)"
    end

    @testset "cross-sections" begin
        mχ, v = 50.0u"GeV", 300.0u"km/s"
        K = 1e-10u"GeV^-4"
        m2 = constM2(K)
        β = ustrip(NoUnits, v / 1u"c")
        ħc2 = (1u"ħ" * 1u"c")^2
        μT = μ(Xe131, mχ)
        q = 20.0u"MeV"
        @test dσTdq2(m2, Xe131, q, v) ≈ uconvert(u"cm^2/keV^2", K / (4π * β^2) * ħc2)
        @test dσTdER(m2, Xe131, eR(Xe131, q), v) ≈
              uconvert(u"cm^2/keV", 2mT(Xe131) * dσTdq2(m2, Xe131, q, v))
        @test dσTdcosθ(m2, Xe131, mχ, q, v) ≈ uconvert(u"cm^2", μT^2 * K / 2π * ħc2)
        # σ = ∫ dq² K/4πv² over [0, (2μv)²] = Kμ²/π, and over [q₋², q₊²] inelastically
        σ0 = uconvert(u"cm^2", K * μT^2 / π * ħc2)
        @test σT(m2, Xe131, mχ, v) ≈ σ0 rtol = 1e-8
        δ = 10.0u"keV"
        @test σT(m2, Xe131, mχ, v; δ) ≈ σ0 * sqrt(1 - 2 * ustrip(NoUnits, δ / μT) / β^2) rtol =
            1e-8
        @test σT(m2, Xe131, mχ, v; δ = 1u"MeV") == 0u"cm^2"                # below threshold
        # a recoil range, and an efficiency
        e1, e2 = 5.0u"keV", 20.0u"keV"
        @test σT(m2, Xe131, mχ, v; eRmin = e1, eRmax = e2) ≈
              σ0 * ustrip(NoUnits, (e2 - e1) / eRmax(Xe131, mχ, v)) rtol = 1e-8
        @test σT(m2, Xe131, mχ, v; efficiency = e -> 0.25) ≈ σ0 / 4 rtol = 1e-8
        @test difcxq2(m2, Xe131, q, v) == dσTdq2(m2, Xe131, q, v) &&
              cxT(m2, Xe131, mχ, v) == σT(m2, Xe131, mχ, v)
    end

    @testset "rates: the SI benchmark against the textbook formula" begin
        mχ, σp = 100.0u"GeV", 1e-45u"cm^2"
        m2 = siM2(σp, mχ)
        # dR/dE = ρ₀σ_p A²F²/(2mχμ_p²) g(vmin), with StandardHaloModelsPP's analytic g
        μp = μ(mN, mχ)
        textbook(E) = uconvert(
            SPECTRUMUNIT,
            value(SHM.ρ₀) * σp * 131^2 * helmFF(131, qR(Xe131, E))^2 / (2mχ * μp^2) *
            g(SHM, T0, vmin(Xe131, mχ, E)) *
            1u"c"^4,
        )
        Es = [1.0, 10.0, 40.0, 80.0]u"keV"
        spec = dRTdER(m2, Xe131, mχ, Es)
        for (E, s) in zip(Es, spec)
            @test s ≈ textbook(E) rtol = 1e-5
            @test dRTdER(m2, Xe131, mχ, E) ≈ s rtol = 1e-8
        end
        @test dRTdER(m2, Xe131, mχ, 500.0u"keV") == 0 * SPECTRUMUNIT        # outside the window
        @test dRTdER(m2, Xe131, mχ, Es; efficiency = e -> 0.5) ≈ spec ./ 2
        # the isospin-violating factor (Z + (A-Z) f_n/f_p)² at f_n = 0
        @test dRTdER(siM2(σp, mχ; fnfp = 0), Xe131, mχ, 10u"keV") ≈ spec[2] * (54 / 131)^2 rtol =
            1e-8

        # the three integration orders agree
        kw = (; eRmin = 5u"keV", eRmax = 55u"keV")
        Rv = RT(m2, Xe131, mχ; kw...)
        @test RT(m2, Xe131, mχ; kw..., order = :energy) ≈ Rv rtol = 1e-5
        @test RT(m2, Xe131, mχ; kw..., order = :cubature) ≈ Rv rtol = 1e-4
        @test_throws ArgumentError RT(m2, Xe131, mχ; order = :nope)
        # efficiencies: a constant scales, a step equals a narrower window
        @test RT(m2, Xe131, mχ; kw..., efficiency = e -> 0.3) ≈ 0.3Rv rtol = 1e-5
        step(e) = e < 20u"keV" ? 0.0 : 1.0
        @test RT(m2, Xe131, mχ; kw..., efficiency = step) ≈
              RT(m2, Xe131, mχ; eRmin = 20u"keV", eRmax = 55u"keV") rtol = 1e-4
        # inelastic: suppressed, and exactly zero below threshold
        δ = 50.0u"keV"
        Ri = RT(m2, Xe131, mχ; kw..., δ)
        @test 0 * RATEUNIT < Ri < Rv
        @test RT(m2, Xe131, mχ; kw..., δ, order = :energy) ≈ Ri rtol = 1e-5
        @test RT(m2, Xe131, 5.0u"GeV"; kw..., δ) === 0.0 * RATEUNIT
        # time dependence: the annual modulation is a few percent
        Rjun = RT(m2, Xe131, mχ; kw..., time = 152u"d")
        Rdec = RT(m2, Xe131, mχ; kw..., time = 335u"d")
        @test 0.9 < Rjun / Rdec < 1.1 && Rjun != Rdec

        # targets are the weighted sums of their isotopes
        t = Target([isotopes[:Xe, 129], Xe131])
        @test RT(m2, t, mχ; kw...) ≈ sum(w * RT(m2, i, mχ; kw...) for (i, w) in t)
        @test dRTdER(m2, t, mχ, Es) ≈ sum(w .* dRTdER(m2, i, mχ, Es) for (i, w) in t)

        # uncertainties of a Measurement halo propagate on request
        Ru = RT(m2, Xe131, mχ; kw..., halo = SHMerr, uncertainty = true)
        @test ustrip(Ru) isa Measurement
        @test value(ustrip(Ru)) ≈ ustrip(RT(m2, Xe131, mχ; kw..., halo = SHMerr)) rtol =
            1e-4
    end

    @testset "detectors and limits" begin
        mχ, σp = 100.0u"GeV", 1e-45u"cm^2"
        m2 = siM2(σp, mχ)
        t = Target([isotopes[:Xe, 129], Xe131])
        det = Detector(
            "toy",
            t;
            eRmin = 5u"keV",
            eRmax = 55u"keV",
            exposure = 1u"Mg*yr",
            nlimit = 2.3,
        )
        @test det.exposure ≈ 365.25e3u"kg*d"
        n = events(m2, det, mχ)
        @test n ≈ ustrip(
            NoUnits,
            det.exposure * RT(m2, t, mχ; eRmin = 5u"keV", eRmax = 55u"keV"),
        )
        # the per-isotope form, with quantities or plain numbers in RATEUNIT
        Ri = Dict(i => RT(m2, i, mχ; eRmin = 5u"keV", eRmax = 55u"keV") for i in t.isotopes)
        @test events(i -> Ri[i], det) ≈ n
        @test events(i -> ustrip(RATEUNIT, Ri[i]), det) ≈ n
        # a cross-section limit (power 1) gives exactly nlimit events
        σlim = σp * couplinglimit(det, n; power = 1)
        @test events(siM2(σlim, mχ), det, mχ) ≈ det.nlimit rtol = 1e-6
        @test couplinglimit(m2, det, mχ; power = 1) ≈ couplinglimit(det, n; power = 1)
        # a coupling in the amplitude (power 2): |𝓜|² ∝ g²
        g = couplinglimit(det, n)
        @test g ≈ sqrt(det.nlimit / n)
        scaled = (i, q, v; δ = 0u"keV") -> g^2 * m2(i, q, v; δ)
        @test events(scaled, det, mχ) ≈ det.nlimit rtol = 1e-6
        @test couplinglimit(det, 0.0) == Inf
        @test mχthreshold(det; δ = 120u"keV") ==
              minimum(mχthreshold(i, 5u"keV", 55u"keV"; δ = 120u"keV") for i in t.isotopes)
        @test Detector(
            "x",
            Xe131;
            eRmin = 1u"keV",
            eRmax = 2u"keV",
            exposure = 1u"kg*d",
            nlimit = 1,
        ).target.isotopes == [Xe131]
        @test_throws ArgumentError Detector(
            "x",
            t;
            eRmin = 5u"keV",
            eRmax = 1u"keV",
            exposure = 1u"kg*d",
            nlimit = 1,
        )
        @test sprint(show, det) == "Detector(toy)"
    end

    @testset "caches" begin
        # canonical keys
        @test canon(1000.0u"MeV") == canon(1.0u"GeV")
        @test canon(0.1 + 0.2) == canon(0.3)
        @test canon(Xe131) == :Xe131 && canon(Target(:Xe)) == :natXe
        @test canon((1, 2.0u"keV", :a)) == (1, canon(2.0u"keV"), :a)
        @test canon(sin) == :sin
        @test_throws ArgumentError canon(x -> x)
        @test cachedir() == CACHE

        # DiskCache and memo, across "sessions"
        c = DiskCache("memo")
        calls = Ref(0)
        f(x, y) = (calls[] += 1; x + y)
        @test memo(f, c, 1.0u"GeV", 2.0u"GeV") == 3.0u"GeV"
        @test memo(f, c, 1000.0u"MeV", 2.0u"GeV") == 3.0u"GeV" && calls[] == 1
        @test memo(f, c, 5.0, 6.0; compute = false) === missing
        @test memo(f, c, 5.0, 6.0; compute = false, miss = NaN) === NaN
        @test memo(f, c, NaN, 1.0; keep = isfinite) === NaN && !haskey(c, (NaN, 1.0))
        c[(7.0, 8.0)] = 15.0   # a direct store, keyed (and saved) as memo's
        n0 = calls[]
        @test memo(f, c, 7.0, 8.0) == 15.0 && calls[] == n0
        c2 = DiskCache("memo")
        @test length(c2) == 2 && get(c2, (1.0u"GeV", 2.0u"GeV"), nothing) == 3.0u"GeV"
        @test get(c2, (7.0, 8.0), nothing) == 15.0
        @test !any(endswith(".tmp"), readdir(CACHE))   # temporary files moved into place

        # fillcache!: only the new points, on threads, in order
        fc = DiskCache("fill"; V = Float64)
        pts = vec([(x, y) for x = 1.0:5.0, y = 1.0:3.0])
        fillcache!((x, y) -> x * y, fc, pts; chunk = 4, basesize = 2)
        @test length(fc) == 15 && all(get(fc, p, NaN) == prod(p) for p in pts)
        n = Ref(0)
        fillcache!((x, y) -> (n[] += 1; x * y), fc, [pts; (9.0, 9.0)])
        @test n[] == 1 && get(fc, (9.0, 9.0), NaN) == 81
        fillcache!((x, y) -> error("not called"), fc, pts; compute = false)
        purge!((k, v) -> v > 10, fc)
        @test all(v -> v <= 10, values(fc.data)) && length(DiskCache("fill")) == length(fc)

        # cached: recomputed only when deps change
        k = Ref(0)
        a = cached(() -> (k[] += 1; [1, 2, 3]), "whole"; deps = (; n = 3))
        b = cached(() -> (k[] += 1; [1, 2, 3]), "whole"; deps = (; n = 3))
        @test a == b == [1, 2, 3] && k[] == 1
        cached(() -> (k[] += 1; [1]), "whole"; deps = (; n = 1))
        @test k[] == 2

        # @diskmemo: keyed on all arguments, with a gate and a keep predicate
        @test slowsquare(3.0) == 19.0 && slowsquare(3.0) == 19.0 && NCALLS[] == 1
        @test slowsquare(3.0, 1; scale = 1) == 10.0 && NCALLS[] == 2
        @test slowsquare(4.0; compute = false) === missing && NCALLS[] == 2
        @test slowsquare(NaN) === NaN && !haskey(cacheof(slowsquare), (NaN, 1, 2))
        @test basename(cacheof(slowsquare).path) == "runtests_slowsquare.jld2"

        # @cached and @diskcache name their files after this script
        Es = [1.0, 2.0]
        @cached deps = (Es,) spectrum = Es .^ 2
        @test spectrum == Es .^ 2 && isfile(joinpath(CACHE, "runtests_spectrum.jld2"))
        @test basename((@diskcache "rates" V = Float64).path) == "runtests_rates.jld2"
    end
end
