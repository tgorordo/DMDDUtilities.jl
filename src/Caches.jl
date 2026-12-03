# Caches.jl
#
# Persistent caches for long parameter scans: a keyed dictionary on disk (`DiskCache`) with
# memoized and threaded batch filling, a whole-result cache (`cached`), and macros that name
# the files after the notebook or script using them.

using JLD2: JLD2, jldsave
using SHA: sha1
using MacroTools: splitdef, combinedef, splitarg

"""
    cachedir()

The default directory of the caches: `ENV["DMDD_CACHEDIR"]` if set, otherwise `_cache` next
to the active project's `Project.toml`. Read at each use, so it can be changed in a running
session. Every cache function also takes a `dir` keyword.
"""
cachedir() = get(ENV, "DMDD_CACHEDIR") do
    joinpath(
        dirname(something(Base.active_project(), joinpath(pwd(), "Project.toml"))),
        "_cache",
    )
end

## Canonical keys =========================================================================

"""
    canon(x)

The canonical form of a cache-key component, so that equal inputs give equal keys within and
across sessions: floats are rounded to 12 significant digits, quantities converted to
preferred (SI) units first (so `1000u"MeV"` and `1u"GeV"` agree), measurements reduced to
their value and uncertainty, isotopes to a symbol such as `:Xe131`, targets and named
functions to their names, and tuples and named tuples converted elementwise. Extend it for
your own key types. Anonymous functions are refused, since their generated names are not
stable across sessions.
"""
canon(x) = x
canon(x::Integer) = x
canon(x::Bool) = x
canon(x::Symbol) = x
canon(x::AbstractString) = String(x)
canon(x::AbstractFloat) = round(Float64(x); sigdigits = 12)
canon(x::Real) = canon(float(x))
canon(x::Measurement) = (canon(value(x)), canon(uncertainty(x)))
canon(x::Unitful.AbstractQuantity) = canon(ustrip(upreferred(x)))
canon(x::Isotope) = Symbol(x.symbol, x.mass_number)
canon(t::Target) = Symbol(t.name)
canon(x::Type) = nameof(x)
function canon(f::Function)
    n = nameof(f)
    startswith(string(n), '#') &&
        throw(ArgumentError("an anonymous function cannot be part of a cache key; name it"))
    return n
end
canon(x::Union{Tuple,NamedTuple}) = map(canon, x)

"`canonkey(args...)`: the default key of a [`DiskCache`](@ref), the [`canon`](@ref)ical form of each argument."
canonkey(args...) = map(canon, args)

## Keyed, persistent cache ================================================================

struct NoValue end
const NOVALUE = NoValue()

"""
    DiskCache(name; K = Any, V = Any, key = canonkey, dir = cachedir(), every = 0)

A dictionary of computed values, persisted to `dir/name.jld2` and loaded from it if present.
Entries are looked up by argument tuples, which `key(args...)` turns into dictionary keys
(by default with [`canon`](@ref)). Fill it with [`memo`](@ref), [`fillcache!`](@ref) or
`c[args] = v`, read it with `get(c, args, default)` or `haskey(c, args)`, and prune it with
[`purge!`](@ref). Each insertion saves to disk, unless `every > 0`, in which case it saves at
most every `every` seconds and once more at exit. All access is thread-safe.
"""
mutable struct DiskCache{K,V,F}
    const path::String
    const data::Dict{K,V}
    const key::F
    const lock::ReentrantLock
    const every::Float64
    tsave::Float64
    dirty::Bool
end

function DiskCache(
    name::AbstractString;
    K = Any,
    V = Any,
    key = canonkey,
    dir = cachedir(),
    every::Real = 0.0,
)
    mkpath(dir)
    path = joinpath(dir, endswith(name, ".jld2") ? name : name * ".jld2")
    data = isfile(path) ? Dict{K,V}(JLD2.load(path, "data")) : Dict{K,V}()
    c = DiskCache{K,V,typeof(key)}(
        path,
        data,
        key,
        ReentrantLock(),
        Float64(every),
        time(),
        false,
    )
    every > 0 && atexit(() -> save!(c; force = true))
    return c
end

Base.show(io::IO, c::DiskCache) =
    print(io, "DiskCache(", basename(c.path), ", ", length(c), " entries)")
Base.length(c::DiskCache) = @lock c.lock length(c.data)
Base.haskey(c::DiskCache, args::Tuple) =
    (k = c.key(args...); @lock c.lock haskey(c.data, k))
Base.get(c::DiskCache, args::Tuple, default) =
    (k = c.key(args...); @lock c.lock get(c.data, k, default))
function Base.setindex!(c::DiskCache, v, args::Tuple)
    k = c.key(args...)
    @lock c.lock (c.data[k] = v; c.dirty = true)
    save!(c)
    return c
end

# The temporary file a save writes before moving it into place: one per process, so that two
# sessions saving the same cache never write into the same file.
_tmppath(path) = string(path, ".", getpid(), ".tmp")

"""
    save!(c::DiskCache; force = false)

Write `c` to its file if it has changed since the last save (and, unless `force`, at least
`c.every` seconds have passed). The file is replaced atomically.
"""
function save!(c::DiskCache; force::Bool = false)
    @lock c.lock begin
        if c.dirty && (force || time() - c.tsave >= c.every)
            tmp = _tmppath(c.path)
            jldsave(tmp; data = c.data)
            mv(tmp, c.path; force = true)
            c.tsave, c.dirty = time(), false
        end
    end
    return c
end

"""
    memo(f, c::DiskCache, args...; compute = true, miss = missing, keep = Returns(true))

`f(args...)`, cached in `c`. On a miss, return `miss` if `compute` is false; otherwise
compute, store the result if `keep(result)` (e.g. `keep = isfinite`), and save.
"""
function memo(
    f,
    c::DiskCache,
    args...;
    compute::Bool = true,
    miss = missing,
    keep = Returns(true),
)
    k = c.key(args...)
    v = @lock c.lock get(c.data, k, NOVALUE)
    v === NOVALUE || return v
    compute || return miss
    v = f(args...)
    keep(v) && (c[args] = v)
    return v
end

"""
    fillcache!(f, c::DiskCache, points; compute = true, chunk = 4096, basesize = 16,
               keep = Returns(true))

Compute `f(p...)` for every argument tuple `p` in `points` that `c` does not have yet, on
threads (in tasks of `basesize` points), saving to disk after every `chunk` points so that an
interrupted fill keeps its progress. Points are processed in the given order, so put
similar costs together for load balance. Returns `c`; does nothing if `compute` is false.
"""
function fillcache!(
    f,
    c::DiskCache,
    points;
    compute::Bool = true,
    chunk::Integer = 4096,
    basesize::Integer = 16,
    keep = Returns(true),
)
    compute || return c
    todo = unique(p -> c.key(p...), filter(p -> !haskey(c, p), collect(points)))
    isempty(todo) && return c
    done = 0
    for part in Iterators.partition(todo, chunk)
        vals = _tmap(p -> f(p...), part; basesize)
        @lock c.lock begin
            for (p, v) in zip(part, vals)
                keep(v) && (c.data[c.key(p...)] = v)
            end
            c.dirty = true
        end
        save!(c; force = true)
        done += length(part)
        @info "$(basename(c.path)): $done / $(length(todo)) new points"
    end
    return c
end

# map on threads, in tasks of `basesize` elements, keeping the order
function _tmap(f, xs; basesize::Integer = 16)
    xs = collect(xs)
    tasks = [
        Threads.@spawn map(f, view(xs, r)) for
        r in Iterators.partition(eachindex(xs), basesize)
    ]
    return reduce(vcat, fetch.(tasks); init = Union{}[])
end

"""
    purge!(pred, c::DiskCache)

Delete every entry for which `pred(key, value)` is true, and save.
"""
function purge!(pred, c::DiskCache)
    @lock c.lock (filter!(kv -> !pred(kv.first, kv.second), c.data); c.dirty = true)
    return save!(c; force = true)
end

## Whole-result cache =====================================================================

"""
    cached(f, name; deps = nothing, dir = cachedir(), force = false)

The result of `f()`, stored in `dir/name.jld2`: loaded if present and computed with the same
`deps`, otherwise computed and saved. `deps` holds the inputs that should trigger a
recomputation when they change (grids, detector parameters, ...); it is fingerprinted by its
`repr`, so it should consist of plain values.
"""
function cached(
    f,
    name::AbstractString;
    deps = nothing,
    dir = cachedir(),
    force::Bool = false,
)
    mkpath(dir)
    path = joinpath(dir, name * ".jld2")
    tag = bytes2hex(sha1(repr(deps)))
    if !force && isfile(path)
        d = JLD2.load(path)
        get(d, "deps", nothing) == tag && return d["data"]
        @info "$name: inputs changed, recomputing"
    end
    v = f()
    tmp = _tmppath(path)
    jldsave(tmp; data = v, deps = tag)
    mv(tmp, path; force = true)
    return v
end

## Macros =================================================================================

"`cacheof(f)`: the [`DiskCache`](@ref) behind a function defined with [`@diskmemo`](@ref)."
function cacheof end

# "figs_gnrcDMDM" from .../figs_gnrcDMDM.jl, or from Pluto's .../figs_gnrcDMDM.jl#==#<cell id>
function _prefix(src)
    f = src === nothing ? nothing : src.file
    f === nothing && return "repl"
    return first(splitext(replace(basename(String(f)), r"#==#.*$" => "")))
end
_scoped(src, name) = string(_prefix(src), "_", name)

function _opts(exs)
    o = Dict{Symbol,Any}()
    for e in exs
        (Meta.isexpr(e, :(=), 2) && e.args[1] isa Symbol) ||
            throw(ArgumentError("expected `option = value`, got `$e`"))
        o[e.args[1]] = e.args[2]
    end
    return o
end

"""
    @diskcache "name" [K = T] [V = T] [every = s] [dir = d]

`DiskCache("<file>_name"; ...)`, with `<file>` the name of the notebook or script it appears
in (`repl` at the REPL), so that caches of different notebooks do not collide.
"""
macro diskcache(name, opts...)
    kws = [Expr(:kw, k, v) for (k, v) in _opts(opts)]
    return esc(:($DiskCache($(_scoped(__source__, name)); $(kws...))))
end

"""
    @diskmemo [options...] function f(args...; kwargs...) ... end

Define `f` with its results persisted in a [`DiskCache`](@ref), keyed on its arguments
(positional, then keyword, in the order declared). Options:

- `exclude = (a, b)`: arguments left out of the key (initial guesses, brackets, ...);
- `gate = compute`: a keyword argument of `f` that, when false, makes a cache miss return
  `miss` instead of computing;
- `miss = expr`: the value of a gated miss (default `missing`);
- `keep = pred`: store only results with `pred(v)`, e.g. `isfinite`;
- `V = T`, `every = s`, `dir = d`: passed to `DiskCache`;
- `name = "..."`: the file name (default `<file>_<f>`); or `cache = c` to use an existing cache.

Use it at top level, since it defines a global constant for the cache; [`cacheof`](@ref)`(f)`
returns it. Pass every key argument to `f` explicitly or by its default; the key holds the
values as passed.
"""
macro diskmemo(args...)
    o = _opts(args[1:(end-1)])
    def = splitdef(args[end])
    f = def[:name]

    ex = get(o, :exclude, :())
    excl = Set{Symbol}(ex isa Symbol ? (ex,) : ex.args)
    gate = get(o, :gate, nothing)
    argnames(as) = Symbol[first(splitarg(a)) for a in as]
    keyvars = filter(
        n -> n ∉ excl && n !== gate,
        vcat(argnames(def[:args]), argnames(get(def, :kwargs, []))),
    )

    c = gensym(Symbol(f, :_cache))
    mkcache =
        haskey(o, :cache) ? o[:cache] :
        :($DiskCache(
            $(string(get(o, :name, _scoped(__source__, f))));
            V = $(get(o, :V, :Any)),
            every = $(get(o, :every, 0.0)),
            $(haskey(o, :dir) ? (Expr(:kw, :dir, o[:dir]),) : ())...,
        ))

    kws = Any[]
    gate === nothing || push!(kws, Expr(:kw, :compute, gate))
    for k in (:miss, :keep)
        haskey(o, k) && push!(kws, Expr(:kw, k, o[k]))
    end

    body = def[:body]
    def[:body] = :($memo((_args...) -> $body, $c, $(keyvars...); $(kws...)))

    return esc(quote
        const $c = $mkcache
        $(combinedef(def))
        $(@__MODULE__).cacheof(::typeof($f)) = $c
        $f
    end)
end

"""
    @cached [deps = (a, b, ...)] [name = "..."] [force = true] [dir = d] x = expr

`x = cached(() -> expr, "<file>_x"; deps = (; a, b, ...))`: assign `x` from the cache file,
computing `expr` only when the file is missing or `deps` changed. See [`cached`](@ref).
"""
macro cached(args...)
    o, ex = _opts(args[1:(end-1)]), args[end]
    (Meta.isexpr(ex, :(=), 2) && ex.args[1] isa Symbol) ||
        throw(ArgumentError("@cached expects `var = expr`"))
    var, body = ex.args
    deps = get(o, :deps, nothing)
    if Meta.isexpr(deps, :tuple) && all(a -> a isa Symbol, deps.args)
        deps = Expr(:tuple, Expr(:parameters, deps.args...))     # (a, b) → (; a, b)
    end
    name = string(get(o, :name, _scoped(__source__, var)))
    kws = Any[Expr(:kw, :deps, deps), Expr(:kw, :force, get(o, :force, false))]
    haskey(o, :dir) && push!(kws, Expr(:kw, :dir, o[:dir]))
    return esc(:($var = $cached(() -> $body, $name; $(kws...))))
end
