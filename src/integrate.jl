# integrate: antiderivatives and definite integrals (back from SymJIntegrate's glue.jl).
# The antiderivatives of plain integrands come from the registered integrator with the
# highest priority (SymJIntegrate's: RischIntegrate and SymJOSR; the SymJOSR extension's:
# SymJOSR alone), else from SymJ's own rules (_integrate_rules: polynomials, and exp, sin,
# cos, sinh, cosh and powers of a linear argument). Everything else is done here for any
# of them: integration over ℝ (log|u|, pieces, cases on parameter signs), the unevaluated
# integrals of integrate(ex), and definite integrals (definite.jl).

"""
    SymJ.Integrator(; name, antiderivative, priority = 0, ...)

A backend for [`integrate`](@ref), registered with [`SymJ.register_integrator!`](@ref);
`integrate` uses the registered one with the highest `priority`, or SymJ's own rules when
none is. Its fields:

* `antiderivative(f, x; kw...)`: an antiderivative of the plain integrand `f` (pieces,
  `abs` and the like already taken apart), or an exception thrown. `kw` are `integrate`'s
  keywords that it does not take itself, with `domain` (`:real` or `:complex`) and, for an
  integrator that `takes_sign`, `sign`, the sign oracle.
* `enter(run, kw)`: called with `integrate`'s keywords (a `NamedTuple`); takes the
  integrator's own (its options), and calls `run(rest)` in their scope. `kw` may give
  `domain`; with none, `:real`.
* `scope(run, kind)`: calls `run()`, in a scope for antiderivatives of `kind`:
  `:definite` (the ends' limits and the checks for jumps want real, continuous ones) or
  `:dsolve` (`dsolve`'s integrals).
* `unwrap(r)`: an answer as an expression, where it has one (`r` else).
* `not_elementary(err)`: does the exception prove there is no elementary antiderivative?
  A definite integral is then kept unevaluated, or valued by differentiation under the
  integral sign.
* `takes_sign`: whether `antiderivative` takes a sign oracle (`sign = p -> 1, -1 or
  nothing`) for the signs of parameter expressions; answers are then by cases on the
  signs the assumptions leave open. `record_sign()`: whether a question asked now is
  recorded for those cases.
* `continuous_abs`: whether its antiderivatives of `|z|` for complex `z` are continuous
  across the zeros (then `abs` of such `z` is integrated by refining it).
* `symbolic_on(F, x, lo, hi)`: for an answer `F` known only numerically, an expression
  valid on `(lo, hi)`, or `nothing`.
"""
Base.@kwdef struct Integrator
    name::Symbol
    antiderivative::Any
    priority::Int = 0
    enter::Any = (run, kw) -> run(kw)
    scope::Any = (run, kind) -> run()
    unwrap::Any = identity
    not_elementary::Any = err -> false
    takes_sign::Bool = false
    record_sign::Any = () -> true
    continuous_abs::Bool = false
    symbolic_on::Any = nothing
end

const _INTEGRATORS = Integrator[]
const _INTEGRATORS_LOCK = ReentrantLock()

"""
    SymJ.register_integrator!(I::SymJ.Integrator)

Register `I` as a backend for `integrate` (replacing one of the same name). Call it from
the package's `__init__`.
"""
function register_integrator!(I::Integrator)
    lock(_INTEGRATORS_LOCK) do
        filter!(J -> J.name !== I.name, _INTEGRATORS)
        push!(_INTEGRATORS, I)
    end
    I
end

# SymJ's own rules, when no integrator is registered
const _BUILTIN_INTEGRATOR = Integrator(; name = :symj, priority = typemin(Int),
    antiderivative = (f, x; kw...) -> begin
        r = _integrate_rules(f, x)
        _hasfn(r, :Integral) && throw(ArgumentError("integrate: no antiderivative found for $f in $x " *
            "(SymJ's own rules; SymJIntegrate, or SymJOSR, integrates much more)"))
        r
    end)

"""
    SymJ.registered_integrator(name::Symbol)

The registered [`SymJ.Integrator`](@ref) called `name`, or `nothing`. SymJIntegrate uses it to
reach the integrators of the packages it combines (`:rischintegrate`).
"""
function registered_integrator(name::Symbol)
    lock(_INTEGRATORS_LOCK) do
        i = findfirst(I -> I.name === name, _INTEGRATORS)
        i === nothing ? nothing : _INTEGRATORS[i]
    end
end

function _integrator()
    lock(_INTEGRATORS_LOCK) do
        isempty(_INTEGRATORS) ? _BUILTIN_INTEGRATOR : argmax(I -> I.priority, _INTEGRATORS)
    end
end

"""
    integrate(f, x; domain = :real, assume, kw...)
    integrate(f, (x, a, b), more...; assume, principal_value = false, drop_removable_singularities = false, kw...)
    integrate(f)

The antiderivative of `f` in `x`, or its definite integral over `(a, b)` (several ranges:
an iterated integral, the first innermost); `integrate(f)` carries out the unevaluated
integrals (`SymJ.Integral`) in `f`.

The antiderivatives come from an integration package when one is loaded: SymJIntegrate
(RischIntegrate and SymJOSR), or SymJOSR alone. Without one, SymJ's own rules integrate
polynomials and `exp`, `sin`, `cos`, `sinh`, `cosh` and powers of a linear argument.
Keywords other than those here are the package's (see its `integrate`).

`domain` is `:real` (the default), `:complex` or `:auto`:

* `domain = :real`: integration over the reals: `x` and the parameters are taken real,
  logarithms of expressions of either sign are `log|u|`, and, with an integrator that takes
  a sign oracle, an answer whose form depends on the sign of a parameter expression is
  returned by cases (a `SymJ.Cases`), as the assumptions given with `assume` (or an
  `@assuming` block) allow. `abs`, `sign`, `max`, `min` and piecewise functions are
  integrated piece by piece.
* `domain = :complex`: a local antiderivative in a complex variable `x` (`F′ = f`
  holomorphically): `log(x)` for `1/x`, one formula for every sign of the parameters.
  Indefinite integrals only.
* `domain = :auto`: `:complex` for an indefinite integral whose integrand is holomorphic
  in `x` (no `abs`, `sign`, `conj`, `real`, `imag`, `max`, `min`, `floor`, `ceil` or
  piecewise functions), `:real` otherwise.

A definite integral is split at the integrand's singular points inside the interval, with
one-sided limits there and at ±∞, by cases on parameters where the assumptions leave them
open; `principal_value = true` takes Cauchy principal values at the singular points and at
±∞. `drop_removable_singularities = true` merges a case `p = q` into the general formula
when its value is the formula's limit there.
"""
function integrate(args...; kw...)
    args = _sym_first(args)
    _integrator().enter(values(kw)) do kw2
        d = _domain(get(kw2, :domain, :real), args)
        _integral(args...; kw2..., domain = d)
    end
end

# domain = :auto: an indefinite integral in a complex variable, as RUBI's rules take it,
# unless the integrand is not holomorphic in x (abs, sign, conj, real, imag, max, min,
# floor, ceil, or piecewise functions). Everything else over ℝ: definite integrals,
# integrate(f) of unevaluated integrals.
function _domain(d::Symbol, args)
    d in (:real, :complex, :auto) || throw(ArgumentError("integrate: domain = :$d is not :real, :complex or :auto"))
    d === :auto || return d
    (length(args) == 2 && args[1] isa Sym && args[2] isa Sym) || return :real
    _holomorphic(args[1], args[2]) ? :complex : :real
end

const _NOT_HOLOMORPHIC = (:abs, :sign, :conj, :real, :imag, :max, :min, :floor, :ceil, :piecewise, :heaviside, :dirac)
_holomorphic(f::Sym, x::Sym) = !any(in(_NOT_HOLOMORPHIC), _fns_of!(Set{Symbol}(), f, x))

# the names of the functions applied in e to expressions in x
function _fns_of!(out::Set{Symbol}, e::Sym, x::Sym)
    e.kind == FN && has(e, x) && push!(out, e.name)
    foreach(a -> _fns_of!(out, a, x), e.args)
    foreach(a -> _fns_of!(out, a, x), e.exps)
    out
end

_sym_first(args) = isempty(args) || !(args[1] isa Number) ? args : (Sym(args[1]), args[2:end]...)

# dsolve's integrals (_integrate in calculus.jl), with a registered integrator: log u, not
# log|u|, in its :dsolve scope; nothing when it has no answer
function _dsolve_integral(f::Sym, x::Sym)
    I = _integrator()
    I === _BUILTIN_INTEGRATOR && return nothing
    try
        I.enter((; domain = :real)) do kw
            I.scope(() -> with(() -> _integral(f, x; kw...), _LOG_ABS => false), :dsolve)
        end
    catch err
        err isa InterruptException && rethrow()
        nothing
    end
end

# piecewise functions, heaviside and dirac: interval by interval (see SymJ's piecewise.jl);
# abs, sign, max and min, which the integrator does not take, as piecewise functions
# (for real x; conj(x), real(x) and imag(x) are x, x and 0, and a radical's real
# factors to even powers come out, √(x²(b² + 1)) = |x|√(b² + 1)). The assumptions
# (assume = …, or an @assuming block) decide the signs of parameter expressions the
# answer's form depends on, through the integrator's sign oracle, when it takes one;
# signs they leave open take its default.
# (floats in the integrand, which the integrator takes as the rationals they stand for:
# the answer's numbers floats again, not 27-digit fractions; found in the review)
function _integral(ex::Sym, x::Sym; assume = nothing, kw...)
    # (a variable that is not a symbol was taken as a constant: ∫ sin(x) d(sin(x)) gave
    # sin(x)^2; SymPy #4459)
    _isnamed(x) || throw(ArgumentError("integrate: $x is not a symbol; integrate with respect to a symbol (substitute u = $x first)"))
    _iscomplex(kw) && return _integrate_complex(ex, x; assume, kw...)
    r = _integrator().unwrap(_indefinite_by_signs(ex, x; assume, kw...))
    # over ℝ, log|u| (each case under its conditions)
    A0 = something(_assumptions(assume), Assumptions())
    if !_LOG_ABS[]
    elseif r isa Sym
        r = _log_abs(r, x, A0, ex)
    elseif r isa Cases
        cs = [c => (v isa Sym ? _log_abs(v, x, something(_with_fact(A0, FactAnd(Any[c...])), A0), ex) : v) for (c, v) in r.cases]
        r = Cases{typejoin(map(c -> typeof(c.second), cs)...)}(cs)
    end
    # exp(c log u) as u^c, the integrand's own form (xⁿ log x had exp(n log x) back)
    r isa Sym && (r = _exp_log_powers(r))
    r isa Sym && !_isexactex(ex) ? _floatify(r) : r
end

# domain = :complex: a local antiderivative in a complex variable x, F′ = f as a
# holomorphic derivative, one answer for every real value of the parameters.
# _indefinite's steps that do not take x real (a constant factor outside, the values the
# assumptions fix, unknown functions held as integrals, total derivatives), and none of
# those that do: no log|u| (the answer's log(u) is the complex logarithm on purpose), no
# abs, sign, max or min as piecewise functions, no conj(x), real(x), imag(x) as x, x, 0, no
# |x| out of a radical, no cases on the signs of parameters (no sign oracle). The
# integrator's answer as an expression where it has one (its unwrap).
_iscomplex(kw) = get(kw, :domain, nothing) === :complex
function _integrate_complex(ex::Sym, x::Sym; assume = nothing, kw...)
    r = _integrator().unwrap(_indefinite(ex, x; assume, kw...))
    r isa Sym || return r
    r = _exp_log_powers(r)
    _isexactex(ex) ? r : _floatify(r)
end

# An antiderivative over ℝ: its terms c log(u), c free of x, with u real and not known
# positive (under A, x and the parameters real), as c log|u|: ∫ 1/x dx = log|x|, valid on
# both sides of 0 where log(x) is complex for x < 0 (Rubi, Mathematica and SymPy, over ℂ,
# give log(x)). A log times a factor in x keeps its form (x log x - x for ∫ log x: the
# integrand itself needs x > 0). A u that is not real for every real x is tried where the
# integrand f is (_real_domain): ∫ 1/(x log x) dx = log|log x|, as x > 0 there.
function _log_abs(F::Sym, x::Sym, A::Assumptions, f::Union{Sym,Nothing} = nothing)
    reals = Any[v ∈ ℝ for v in _sort_by_name!(collect(free_symbols(F))) if _isnamed(v)]
    B = something(_with_fact(A, FactAnd(reals)), A)
    D = nothing     # B where f is real, made when first needed
    function fix(t::Sym)
        # t = (factors free of x) * log(u)
        lg, rest = nothing, ONE
        if t.kind == FN && t.name === :log && length(t.args) == 1
            lg = t
        elseif t.kind == MUL
            for (b, p) in zip(t.args, t.exps)
                if b.kind == FN && b.name === :log && length(b.args) == 1 && has(b, x) && isone(p) && lg === nothing
                    lg = b
                elseif has(b, x) || has(p, x)
                    return t
                end
            end
            lg === nothing && return t
            rest = t / lg
        else
            return t
        end
        u = lg.args[1]
        (has(u, x) && !(u.kind == FN && u.name === :abs)) || return t
        _has_imag_unit(u) && return t
        C = B
        if _isreal(u, _radicand_signs(u, x, B)) !== true
            f === nothing && return t
            D === nothing && (D = _real_domain(f, x, B))
            C = D
            _isreal(u, _radicand_signs(u, x, C)) === true || return t
        end
        _signs(u, C) == _POS && return t
        rest * log(abs(u))
    end
    F.kind == ADD || return fix(F)
    Sym(F.num) + _add_many(fix(Sym(c) * t) for (c, t) in zip(F.coefs, F.args))
end

# A with what f needs to be real, from its logarithms and even roots in x: v > 0 for a
# log(v), v ≥ 0 for an even root of v. Not from an f with pieces, where one may hold in a
# piece only; a fact that contradicts the others, or cannot be used, is left out
function _real_domain(f::Sym, x::Sym, A::Assumptions)
    _has_node(f, t -> t.kind == FN && t.name in _PIECEFNS) && return A
    facts = Any[]
    evenroot(e) = e isa Sym && e.kind == NUMBER && (q = unwrap_const(e); q isa Rational && iseven(denominator(q)))
    need(v, rel) = has(v, x) && !_has_imag_unit(v) && push!(facts, rel(v, 0))
    _has_node(f, t -> begin
        if t.kind == FN && t.name === :log && length(t.args) == 1
            need(t.args[1], ≫)
        elseif t.kind == MUL
            for (b, e) in zip(t.args, t.exps); evenroot(e) && need(b, ≧); end
        elseif t.kind == POW && evenroot(t.args[2])
            need(t.args[1], ≧)
        end
        false
    end)
    for g in facts
        A = something(_with_fact(A, g), A)
    end
    A
end

# A with the sign of each parameter radicand of an even root in u (free of x) that the sign
# oracle decides from a fact as a fact itself: √(-1/(a b)) is real under a b < 0, which the
# realness test alone does not see (∫ 1/(a x² + b) dx, case a b < 0, as a log|u|)
function _radicand_signs(u::Sym, x::Sym, A::Assumptions)
    rads = Sym[]
    evenroot(e) = e isa Sym && e.kind == NUMBER && (q = unwrap_const(e); q isa Rational && iseven(denominator(q)))
    keep(b) = !has(b, x) && _hassymbol(b) && !any(r -> isequal(r, b), rads) && push!(rads, b)
    _has_node(u, t -> begin
        t.kind == MUL && for (b, e) in zip(t.args, t.exps); evenroot(e) && keep(b); end
        t.kind == POW && evenroot(t.args[2]) && keep(t.args[1])
        false
    end)
    isempty(rads) && return A
    oracle = _sign_oracle(A)
    for r in rads
        s = oracle(r)
        s in (1, -1) || continue
        A = something(_with_fact(A, Relation(s == 1 ? :gt : :lt, r, ZERO)), A)
    end
    A
end

# The antiderivative by cases on the signs of parameter expressions that its form depends
# on, as definite integrate gives them (decision 7 of the default-assumptions doc): the
# integrator's sign oracle records each sign the assumptions leave open, and the integral
# is taken again with that expression > 0 and < 0 (its zero excluded: generic parameter
# values), splitting again on signs still open, at most 3 deep. ∫ 1/(x² + a) dx is
# atan(x/√a)/√a for a > 0 and a log for a < 0 (it was the atan form, complex for a < 0).
# Cases that are one answer are merged: the two signs of an expression giving answers equal
# up to expansion (√(a² - x²): a√(a²)(…) either way) are one case, and the same answer in
# every case is the answer. A case where the integrand is nowhere real (√(a x² + b) with
# a, b < 0) is dropped, integration being over ℝ. With an integrator that takes no sign
# oracle, the generic form.
function _indefinite_by_signs(ex::Sym, x::Sym; assume = nothing, kw...)
    I = _integrator()
    (I.takes_sign && !haskey(kw, :sign)) || return _indefinite(ex, x; assume, kw...)
    A0 = _assumptions(assume)
    A0 === nothing && (A0 = Assumptions())
    # leaves (conditions, assumptions, answer)
    function split(B, conds, depth)
        asked = Sym[]
        base = _sign_oracle(B)
        oracle = function (p)
            s = base(p)
            q = _oracle_sym(p)
            # (not when the integrator says so, as during SymJIntegrate's quick try of
            # RischIntegrate: an answer that needs a sign is not taken from it, so its
            # questions are not cases to split on)
            s === nothing && q !== nothing && I.record_sign() && _hassymbol(q) && !has(q, x) && !any(t -> isequal(t, q), asked) && push!(asked, q)
            s
        end
        r = _indefinite(ex, x; assume = B, kw..., sign = oracle)
        leaf = Any[(conds, B, r)]
        (isempty(asked) || depth >= 3 || r isa Cases) && return leaf
        p = first(asked)
        sub = Vector{Any}[]
        for op in (:gt, :lt)
            # (the fact as the integrator asks it, so its oracle decides it; the condition
            # shown solved: a < 0 for -1/(4a) > 0)
            raw = Relation(op, p, ZERO)
            B2 = _with_fact(B, raw)
            (B2 === nothing || B2 === B) && continue
            push!(sub, filter(l -> !_nowhere_real(ex, x, l[2]), split(B2, vcat(conds, Any[_solved_for(raw)]), depth + 1)))
        end
        out = reduce(vcat, sub; init = Any[])
        isempty(out) && return leaf
        length(sub) == 2 && all(l -> length(l) == 1, sub) && _same_answer(sub[1][1][3], sub[2][1][3]) && return Any[(conds, B, sub[1][1][3])]
        out
    end
    leaves = split(A0, Any[], 0)
    vals = [l[3] for l in leaves]
    (length(leaves) == 1 || all(v -> _same_answer(v, vals[1]), vals)) && return vals[1]
    T = typejoin(map(typeof, vals)...)
    Cases{T}([_simplify_conds(Vector{Any}(l[1]), A0) => l[3] for l in leaves])
end

# answers equal as written or up to expansion
_same_answer(u, v) = isequal(u, v) || u isa Sym && v isa Sym && (try iszero(expand(u - v)) catch; false end)

# Is ex nowhere real for real x, under the facts of A (the parameters real): an even root of an expression in x
# negative for every real x (√(a x² + b) with a < 0, b < 0)?
function _nowhere_real(ex::Sym, x::Sym, A)
    ps = Sym[p for p in free_symbols(ex) if _isnamed(p)]
    B = something(_with_fact(A, FactAnd(Any[p ∈ ℝ for p in ps])), A)
    # a parameter's sign the facts imply but don't state (a < 0 from -b/a < 0 and b < 0:
    # a > 0 contradicts them)
    for p in ps
        has(p, x) && continue
        for (op, other) in ((:gt, :lt), (:lt, :gt))
            if _with_fact(B, Relation(op, p, ZERO)) === nothing
                B = something(_with_fact(B, Relation(other, p, ZERO)), B)
                break
            end
        end
    end
    evenroot(e) = e isa Sym && e.kind == NUMBER && (q = unwrap_const(e); q isa Rational && iseven(denominator(q)))
    neg(r) = has(r, x) && _signs(r, B) == _NEG
    _has_node(ex, t -> t.kind == MUL && any(((b, e),) -> evenroot(e) && neg(b), zip(t.args, t.exps)) ||
        t.kind == POW && evenroot(t.args[2]) && neg(t.args[1]))
end

# a Poly integrated as its expression (it reached the integrator as an opaque leaf;
# SymPy #4196)
# _integral(ex) with no variable: the unevaluated integrals in ex (Integral, or those
# integrate left) carried out, innermost first; one that cannot be is kept as it is (a
# definite one with no elementary antiderivative is kept by integrate itself, valued by
# quadrature). A Cases answer replaces a whole-expression integral only. No integral in ex:
# an error (no variable of integration)
function _integral(ex::Sym; assume = nothing, kw...)
    _has_node(ex, t -> t.kind == FN && t.name === :Integral) ||
        throw(ArgumentError("integrate: no variable of integration (integrate(ex, x) or integrate(ex, (x, a, b))), and no unevaluated integral in $ex"))
    function carry(t::Sym)
        _replace_walk(t) do u
            (u.kind == FN && u.name === :Integral && length(u.args) in (2, 4)) || return nothing
            f = carry(u.args[1])
            v = try
                length(u.args) == 2 ? _integral(f, u.args[2]; assume, kw...) :
                    _integral(f, (u.args[2], u.args[3], u.args[4]); assume, kw...)
            catch err
                err isa InterruptException && rethrow()
                nothing
            end
            keep = _mkfn_node(:Integral, Sym[f; u.args[2:end]])
            v isa Sym ? v : keep
        end
    end
    # (a Cases for the whole expression when it is one integral)
    if ex.kind == FN && ex.name === :Integral
        f = carry(ex.args[1])
        v = try
            length(ex.args) == 2 ? _integral(f, ex.args[2]; assume, kw...) :
                _integral(f, (ex.args[2], ex.args[3], ex.args[4]); assume, kw...)
        catch err
            err isa InterruptException && rethrow()
            nothing
        end
        return v isa Union{Sym,Cases} ? v : _mkfn_node(:Integral, Sym[f; ex.args[2:end]])
    end
    carry(ex)
end
_integral(p::Poly, x::Sym; kw...) = _integral(Sym(p), x; kw...)
_integral(p::Poly, xabs::Tuple...; kw...) = _integral(Sym(p), xabs...; kw...)

# an answer by cases (an inner definite integral's) integrated case by case, each with
# its conditions among the assumptions; an infinite value or an error stays (SymPy #23610)
function _integral(cs::Cases, x::Sym; assume = nothing, kw...)
    _isnamed(x) || throw(ArgumentError("integrate: $x is not a symbol"))
    A0 = something(_assumptions(assume), Assumptions())
    Cases{Any}(Any[c.first => _case_integral(c.second, c.first, x, A0; kw...) for c in cs.cases])
end
function _case_integral(v, conds, x::Sym, A0; kw...)
    v isa Exception && return v
    v = Sym(v)
    _isinfpt(v) && return v
    A = A0
    for c in conds
        B = try _with_fact(A, c) catch err; err isa ArgumentError || rethrow(); nothing end
        B === nothing || (A = B)
    end
    try
        _integral(v, x; assume = A, kw...)
    catch err
        err isa InterruptException && rethrow()
        err
    end
end

# (the definite integrals take the answer as it is: a ₂F₁ term holds only where its
# radicand is positive, which they check numerically)
function _indefinite(ex::Sym, x::Sym; assume = nothing, kw...)
    # a factor free of x outside (1/√(2π) beside √2 made a constant field the integrator
    # does not take; SymPy #22075)
    c, t = _split_kfree(ex, x)
    if !isone(c) && _hassymbol(t) && !(c.kind == NUMBER)
        r = try _indefinite(t, x; assume, kw...) catch err; err isa InterruptException && rethrow(); nothing end
        r isa Sym && return c * r
        r isa Cases && return _map_cases(v -> v isa Sym ? c * v : v, r)
    end
    A = _assumptions(assume)
    # values the facts fix (k ~ 0, n ~ -1) substituted first: the generic answer e^(kx)/k
    # is not defined there (SymPy #6985); x itself is not given a value
    if A !== nothing && !isempty(A.subst) && !haskey(A.subst, x)
        sub = collect(A.subst)
        ex2 = subs(ex, sub...)
        isequal(ex2, ex) || return _indefinite(ex2, x; assume, kw...)
    end
    # sin and cos of quadratics in Fresnel integrals (RischIntegrate gives erf of (-1)^(1/4)
    # multiples), the rest integrated
    fr = _fresnel_split(ex, x, A)
    if fr !== nothing
        F, rest = fr
        iszero(rest) && return F
        R = _indefinite(rest, x; assume, kw...)
        R isa Sym && return F + R
        R isa Cases && return _map_cases(v -> v isa Sym ? F + v : v, R)
        return R
    end
    if A !== nothing && _integrator().takes_sign && !haskey(kw, :sign) && !_iscomplex(kw)
        kw = (; sign = _sign_oracle(A), kw...)
    end
    # values of unknown functions free of x (f(1)) are constants: symbols in their place
    # while integrating (RischIntegrate takes no SymFunction; SymPy #14796)
    ucs = _unknown_consts!(Sym[], ex, x)
    if !isempty(ucs)
        ps = [c => Sym(Symbol("ω_f", i)) for (i, c) in enumerate(ucs)]
        r = _indefinite(subs(ex, ps...), x; assume, kw...)
        back = [p.second => p.first for p in ps]
        r isa Cases && return _map_cases(v -> v isa Sym ? subs(v, back...) : v, r)
        return r isa Sym ? subs(r, back...) : r
    end
    # terms with an unknown function of x: held as ∫ f(x) dx, the rest integrated
    rest, held = _split_opaque(ex, x)
    P = _total_derivative(held, x)                 # (f'g + fg' = (fg)'; SymPy #6958)
    if P !== nothing
        return iszero(rest) ? P : _integral(rest, x; assume, kw...) + P
    end
    if !isempty(held)
        # (∫ u'(x) dx = u(x): dsolve(f' ~ a g', f(x)) kept ∫ g'(x) dx; SymPy #13691)
        H = _add_many(c * something(_deriv_antider(g, x), _hasfn(g, :dirac) ? _integrate_dirac(g, x) : nothing,
                                         _mkfn_node(:Integral, Sym[g, x])) for (c, g) in held)
        return iszero(rest) ? H : _integral(rest, x; assume, kw...) + H
    end
    antider = _integrator().antiderivative
    integ = f -> antider(f, x; kw...)
    # (over ℂ: the integrand as it is; what follows takes x and the parameters real)
    _iscomplex(kw) && return integ(ex)
    # x and the parameters real (decision 1 of the default-assumptions doc: integrate works
    # over ℝ, where Rubi, Mathematica and SymPy work over ℂ); facts given that say otherwise
    # are kept as they are, with x alone real
    ps = Sym[p for p in _sort_by_name!(collect(free_symbols(ex))) if _isnamed(p) && !_eq(p, x)]
    A1 = something(A, Assumptions())
    Ax = _with_fact(A1, FactAnd(Any[v ∈ ℝ for v in vcat([x], ps)]))
    rs = Ax === nothing ? (x,) : (x, ps...)
    Ax === nothing && (Ax = _with_fact(A1, x ∈ ℝ))
    ex = _realsyms(ex, rs)
    ex0 = ex
    Ax === nothing || (ex = _split_radicals(ex, Ax))
    # real and imaginary parts the assumptions resolve (|exp(w)|² = exp(2 re w) with
    # re w a rational function; SymPy #26102)
    if Ax !== nothing && _has_fn(ex, (:real, :imag, :conj, :abs))
        ex = _refine(ex, Ax)
    end
    # (a power with a symbol in its exponent: whether the pieces can be joined at a zero of u
    # is open, and the limits there ran for minutes, ∫ (d x)^m (c x²)^(3/2) (a + b x)^n dx)
    if _LOCAL_SIGNS[] && _has_fn(ex, (:abs,)) && _symbolic_power(ex, x)
        F = _integrate_local_signs(ex, x, integ)
        F === nothing || return F
    end
    # by pieces, with |csc u| as 1/|sin u| and the like when the integrand is then periodic
    # (the points where they change are found for sin and cos only: ∫ |tan x| dx had one at
    # 0 alone, and was wrong past ±π/2); when that fails, an antiderivative between the
    # points where they change, if it has no jump where the integrand is finite (x|sin x| is
    # an error, not (sin x - x cos x)|sin x|/sin x)
    by_pieces = let ex = ex, ex0 = ex0, Ax = Ax
        pieces(e) = with(() -> _integrate_pieces(e, x, integ), _PIECES_ASSUME => Ax)
        function first_route(e)
            _LOCAL_SIGNS[] || return pieces(e)
            e2 = _abs_by_sin_cos(ex, x)
            isequal(e2, ex) && return pieces(e)
            # (|coth u|^(4/3) from (coth⁴u)^(1/3): the radical as it was first; the limits that
            # join its pieces took minutes)
            if _fractional_abs(ex, x) && !_haspieces(piecewise(ex0), x)
                F = _try_integ(integ, ex0)
                F !== nothing && (_no_jumps(F, ex, x) ? (return F) :
                    throw(ArgumentError("integrate: the antiderivative found for $ex0 jumps where the integrand is finite")))
            end
            _has_fn(e2, (:sinh,)) || _trig_period(e2, x) !== nothing ||
                throw(ArgumentError("integrate: an antiderivative of $ex for all of its infinitely many pieces was not found"))
            pieces(piecewise(e2))
        end
        e -> try
            first_route(e)
        catch err
            (_LOCAL_SIGNS[] && (err isa ArgumentError || _isdivzero(err))) || rethrow()
            F = _integrate_local_signs(ex, x, integ)
            # (|u|^(4/3) from (u⁴)^(1/3): the integrand with the radical as it was)
            F === nothing && !_haspieces(piecewise(ex0), x) && (F = _try_integ(integ, ex0))
            F !== nothing && _no_jumps(F, ex, x) || rethrow()
            F
        end
    end
    _haspieces(ex, x) && return by_pieces(ex)
    # a piecewise function of the parameters only (u(y) in (x - u(y))²): a constant for the
    # integrator, put back after (the integrator compared its conditions as numbers)
    _has_fn(ex, (:piecewise,)) && return _integ_xfree_pieces(integ, ex, x)
    try
        integ(ex)
    catch err
        err isa InterruptException && rethrow()
        pw = piecewise(ex)
        if !_haspieces(pw, x)
            # |z| of a complex z with parameters, as for the pieces of |x - y|, for real
            # parameters: |exp(2πix) + exp(2πiy)| is √2 √(cos(2π(x - y)) + 1). (Only with an
            # integrator whose answers for √(1 + cos x) continuous across its zeros, as
            # RischIntegrate's with its sign_jump_correction: before, a definite integral over part of a period
            # took the jump, ∫₀^½ at y = 0.8 came out -0.889, not 0.384.)
            _integrator().continuous_abs || rethrow()
            Ar = Ax
            for s in free_symbols(ex)
                Ar === nothing && break
                Ar = _with_fact(Ar, s ∈ ℝ)
            end
            (Ar === nothing || !_has_fn(ex, (:abs,))) && rethrow()
            er = _refine(ex, Ar)
            isequal(er, ex) && rethrow()
            return integ(er)
        end
        by_pieces(pw)
    end
end

# an indefinite integral, where an antiderivative on each interval between the points where
# a |u| changes will do (not a definite integral's, which wants a continuous one)
const _LOCAL_SIGNS = ScopedValue(true)

_try_integ(integ, f::Sym) = try
    F = integ(f)
    F isa Sym ? F : nothing
catch err
    err isa InterruptException && rethrow()
    nothing
end

# ∫ g(x) Π|uᵢ|^pᵢ dx for integers pᵢ, as Π(|uᵢ|/uᵢ) ∫ g Πuᵢ^pᵢ dx over the odd pᵢ: the signs
# |u|/u are constant between the zeros and poles of the uᵢ, so this is an antiderivative on
# each interval between them (∫ √(a csc²x) dx, whose intervals _integrate_pieces does not find).
# nothing for another integrand, or without an answer.
function _integrate_local_signs(ex::Sym, x::Sym, integ)
    fs = ex.kind == MUL ? collect(zip(ex.args, ex.exps)) : ex.kind == POW ? [(ex.args[1], ex.args[2])] : [(ex, ONE)]
    s, g = ONE, ex.kind == MUL ? Sym(ex.num) : ONE
    found = false
    for (b, p) in fs
        if b.kind == FN && b.name === :abs && has(b, x)
            (p.kind == NUMBER && isexact(p.num) && _isint(p.num)) || return nothing
            u = b.args[1]
            g *= u^p
            isodd(_numerator(p.num)) && (s *= b / u)
            found = true
        else
            g *= b^p
        end
    end
    (found && !_haspieces(g, x)) || return nothing
    F = _try_integ(integ, g)
    F === nothing ? nothing : s * F
end

# does e have |u|^p, u with x, p a number and not an integer?
_fractional_abs(e::Sym, x::Sym) =
    (e.kind == MUL && any(i -> e.args[i].kind == FN && e.args[i].name === :abs && has(e.args[i], x) &&
        e.exps[i].kind == NUMBER && !_isint(e.exps[i].num), eachindex(e.args))) ||
    (e.kind == POW && e.args[1].kind == FN && e.args[1].name === :abs && has(e.args[1], x) &&
        e.args[2].kind == NUMBER && !_isint(e.args[2].num)) ||
    any(a -> _fractional_abs(a, x), e.args)

# |csc u| as 1/|sin u|, and so for sec, tan, cot, csch and coth (cosh u > 0)
function _abs_by_sin_cos(e::Sym, x::Sym)
    _replace_walk(e) do t
        (t.kind == FN && t.name === :abs && has(t, x) && t.args[1].kind == FN && length(t.args[1].args) == 1) || return nothing
        f, u = t.args[1].name, t.args[1].args[1]
        f === :csc ? 1 / abs(sin(u)) : f === :sec ? 1 / abs(cos(u)) :
        f === :tan ? abs(sin(u)) / abs(cos(u)) : f === :cot ? abs(cos(u)) / abs(sin(u)) :
        f === :csch ? 1 / abs(sinh(u)) : f === :coth ? cosh(u) / abs(sinh(u)) : nothing
    end
end

# Is F, an antiderivative of ex on each interval between the points where a |u| in ex changes,
# without a jump at those where ex is finite? By values on both sides of them, at sample
# values of the parameters; u a trigonometric or hyperbolic function of a k x + c, its points
# k x + c = jπ/2 or 0. false when that cannot be told.
function _no_jumps(F::Sym, ex::Sym, x::Sym)
    us = Sym[]
    _replace_walk(ex) do t
        t.kind == FN && t.name === :abs && has(t, x) && push!(us, t.args[1])
        nothing
    end
    ps = [p => Sym(113 + 37i) / 100 for (i, p) in enumerate(_sort_by_name!(Sym[p for p in union(free_symbols(F), free_symbols(ex)) if !_eq(p, x)]))]
    Fn, en = subs(F, ps...), subs(ex, ps...)
    val(e, t) = try ComplexF64(_evalc(subs(e, x => Sym(t)))) catch err; err isa InterruptException && rethrow(); complex(NaN) end
    δ = 1e-6
    for u in us
        (u.kind == FN && length(u.args) == 1) || return false
        zs = u.name in (:sin, :cos, :tan, :cot, :sec, :csc) ? [j * π / 2 for j in -2:3] :
             u.name in (:sinh, :tanh, :coth, :csch) ? [0.0] : return false
        a = subs(u.args[1], ps...)
        k = expand(diff(a, x))
        (k.kind == NUMBER && !iszero(k)) || return false
        k, c = real(val(k, 0.0)), real(val(a, 0.0))
        for z in zs
            x0 = (z - c) / k
            el, er = val(en, x0 - δ), val(en, x0 + δ)
            (isnan(el) || isnan(er)) && return false
            max(abs(el), abs(er)) > 1e-3 / δ && continue          # singular there
            Fl, Fr = val(Fn, x0 - δ), val(Fn, x0 + δ)
            # (not its imaginary part, which a log of a negative number shifts)
            abs(real(Fr) - real(Fl)) <= 1e-3 * max(1, abs(Fl)) || return false
        end
    end
    !isempty(us)
end

# does e have a power of an expression in x whose exponent has a symbol (not x): x^m
_symbolic_power(e::Sym, x::Sym) = _has_node(e, t ->
    t.kind == POW ? has(t.args[1], x) && _hassymbol(t.args[2]) && !has(t.args[2], x) :
    t.kind == MUL && any(((b, p),) -> has(b, x) && _hassymbol(p) && !has(p, x), zip(t.args, t.exps)))

# a series, term by term (SymPy #4831)
_integral(s::SymSeries, x::Sym; kw...) = _integrate_series(s, x)

# definite integrals: split at the integrand's singular points, one-sided limits at them
# and at ±∞, by cases on parameters; principal_value = true takes Cauchy principal values
# at the singular points inside and at ±∞ (see definite.jl)
# (an inner integral by cases, as the integrand of an outer one: the cases the outer
# interval allows). drop_removable_singularities = true merges a case p = q into the
# general formula when its value is the formula's limit there (_drop_removable).
# (the antiderivatives in the integrator's :definite scope: the limits at the ends and the
# checks for jumps on the interval want real, continuous ones; SymJIntegrate then tries
# RischIntegrate first)
# (domain = :complex: no definite integrals in a complex variable)
_integral(ex::Union{Sym,Cases}, xab::Tuple, more::Tuple...; kw...) =
    _iscomplex(kw) ? throw(ArgumentError("integrate: definite integration with domain = :complex is not supported")) :
    _integrator().scope(() -> with(() -> _integrate_definite(ex, xab, more...; kw...), _LOCAL_SIGNS => false), :definite)
function _integrate_definite(ex::Union{Sym,Cases}, xab::Tuple, more::Tuple...; assume = nothing,
                             principal_value::Bool = false, drop_removable_singularities::Bool = false, kw...)
    antider = (f, x, A) -> _indefinite(f, x; assume = A, kw...)
    # each integral with the outer variables in their intervals (numeric ends): the inner
    # one's cases for z < -y - 2 drop out for y, z in (0, 1) (SymPy #14096)
    function within(ts)
        facts = Any[]
        for t in ts
            length(t) == 3 || continue
            y, a, b = Sym(t[1]), Sym(t[2]), Sym(t[3])
            (_hassymbol(a) || _hassymbol(b)) && continue
            lo, hi = _less(b, a, Assumptions()) ? (b, a) : (a, b)
            _isinfpt(lo) || push!(facts, Relation(:ge, y, lo))
            _isinfpt(hi) || push!(facts, Relation(:le, y, hi))
        end
        isempty(facts) && return assume
        A = _assumptions(assume)
        A === nothing && (A = Assumptions())
        B = _with_fact(A, FactAnd(facts))
        B === nothing ? assume : B                      # (contradicting ones: as given)
    end
    # (no elementary antiderivative: where _held_definite finds the integral
    # convergent, its value by differentiation under the integral sign (_feynman,
    # checked against quadrature), else the integral unevaluated, with its N by quadrature;
    # else the error)
    function definite(g, t, A)
        try
            _definite_integral(g, t, A, antider; principal_value)
        catch err
            (_integrator().not_elementary(err) && g isa Sym && length(t) == 3) || rethrow()
            x, lo, hi = Sym(t[1]), _endpoint(t[2]), _endpoint(t[3])
            h = _held_definite(g, x, lo, hi)
            h === nothing && rethrow()
            q = try N(h) catch; NaN end
            v = q isa Real ? _feynman(g, x, lo, hi, q, _integral) : nothing
            v === nothing ? h : v
        end
    end
    v = definite(ex, xab, within(more))
    for (i, t) in enumerate(more)
        v = definite(v, t, within(more[(i + 1):end]))
    end
    v = drop_removable_singularities ? _drop_removable(v) : v
    # (floats in the integrand, its cases or the limits: the value's numbers floats, as for
    # the antiderivative; SymPy #7334)
    inexact(w) = w isa Sym && !_isexactex(w) && !_isinfpt(w)
    if inexact(ex) || (ex isa Cases && any(c -> inexact(c.second), ex.cases)) ||
       any(t -> any(e -> inexact(Sym(e)), t[2:end]), (xab, more...))
        fl(w) = w isa Sym ? _floatify(w) : w
        v = v isa Cases ? _map_cases(fl, v) : fl(v)
    end
    v
end
