# Targets.jl
#
# Detector targets as weighted sets of isotopes.

"""
    Target(name, isotopes, weights)
    Target(i::Isotope)
    Target(isotopes::AbstractVector{Isotope}; name, weights = value.(ζT.(isotopes)))
    Target(element; minabundance = 0)

A detector target: a set of isotopes with weights, the mass fraction of each in the target.
A rate per unit target mass is the weighted sum of the isotopes' rates per unit isotope mass,
``R = \\sum_T \\zeta_T R_T``; [`dRTdER`](@ref) and [`RT`](@ref) accept a `Target` wherever they
accept an `Isotope`.

- `Target(i)` is the pure isotope `i`.
- `Target(isotopes)` takes each isotope's natural mass fraction [`ζT`](@ref) in its element
  by default, *without* renormalizing. Omitting an isotope then drops its share, so the rate
  is that of the natural element with that isotope's contribution missing (for instance
  when no nuclear model is available for it).
- `Target(element)` is the natural element (`:Xe`, `"Ge"`, an atomic number, ...), with
  every isotope of natural abundance above `minabundance` (in percent, as IsotopeTable
  gives it).

Fields `name`, `isotopes` and `weights`; iterating a target gives `(isotope, weight)` pairs.
"""
struct Target
    name::String
    isotopes::Vector{Isotope}
    weights::Vector{Float64}
    function Target(
        name::AbstractString,
        isos::AbstractVector{Isotope},
        ws::AbstractVector{<:Real},
    )
        length(isos) == length(ws) || throw(
            ArgumentError("Target: $(length(isos)) isotopes but $(length(ws)) weights"),
        )
        allunique(isos) || throw(ArgumentError("Target: repeated isotopes"))
        all(w -> w >= 0, ws) || throw(ArgumentError("Target: weights must be non-negative"))
        return new(String(name), collect(isos), Float64.(ws))
    end
end
Target(i::Isotope) = Target(_isoname(i), [i], [1.0])
Target(
    isos::AbstractVector{Isotope};
    name::AbstractString = join(_isoname.(isos), "+"),
    weights::AbstractVector{<:Real} = value.(ζT.(isos)),
) = Target(name, isos, weights)
function Target(element; minabundance::Real = 0)
    isos = [i for i in getisotopes(element) if value(i.abundance) > minabundance]
    isempty(isos) && throw(ArgumentError("Target: no natural isotopes of $element"))
    return Target(isos; name = "nat" * String(first(isos).symbol))
end

_isoname(i::Isotope) = string(i.symbol, i.mass_number)

Base.length(t::Target) = length(t.isotopes)
Base.iterate(t::Target, s = 1) =
    s > length(t) ? nothing : ((t.isotopes[s], t.weights[s]), s + 1)
Base.eltype(::Type{Target}) = Tuple{Isotope,Float64}
Base.show(io::IO, t::Target) = print(io, "Target(", t.name, ")")
function Base.show(io::IO, ::MIME"text/plain", t::Target)
    print(
        io,
        "Target ",
        t.name,
        " (total weight ",
        round(sum(t.weights); sigdigits = 4),
        "):",
    )
    for (i, w) in t
        print(io, "\n  ", rpad(_isoname(i), 7), round(w; sigdigits = 4))
    end
end
