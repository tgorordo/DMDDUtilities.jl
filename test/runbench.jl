using BenchmarkTools, DMDDUtilities, NaturallyUnitful, IsotopeTable

const SUITE = BenchmarkGroup()

let Xe = isotopes[:Xe, 131],
    mχ = 100.0u"GeV",
    m2 = (i, q, v; δ = 0u"keV") -> 1e-10u"GeV^-4" * exp(-(q / 0.1u"GeV")^2)

    SUITE["dRTdER"] = @benchmarkable dRTdER($m2, $Xe, $mχ, 10.0u"keV")
    SUITE["dRTdER (100 energies)"] =
        @benchmarkable dRTdER($m2, $Xe, $mχ, $(range(1, 100, 100) .* u"keV"))
    for order in (:velocity, :energy, :cubature)
        SUITE["RT $order"] = @benchmarkable RT(
            $m2,
            $Xe,
            $mχ;
            eRmin = 5u"keV",
            eRmax = 55u"keV",
            order = $(QuoteNode(order)),
        )
    end
    SUITE["RT inelastic"] =
        @benchmarkable RT($m2, $Xe, $mχ; δ = 50u"keV", eRmin = 5u"keV", eRmax = 55u"keV")
end

runbench() = (tune!(SUITE); display(median(run(SUITE; verbose = true))))
