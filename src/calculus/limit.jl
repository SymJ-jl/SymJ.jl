# Limits: SymJ's `limit`, computed by GruntzLimit (Gruntz's algorithm) on SymJ's
# expressions, with SymJ's assumptions and answers.
#
# The answer is gruntz_limit's generic one where there is one (constants that may vanish
# taken to be nonzero); only when the limit depends on a sign it cannot decide is it
# given by cases, through gruntz_cases.
#
# The assumptions are handed to GruntzLimit as `signs` (c => :positive and the like):
# equalities are substituted; a parameter's range gives its bounds and excluded points;
# linear relations and ≠ facts are signs of expressions. What `signs` cannot say (a gap
# in a range, integrality) is applied to the answer: cases whose conditions contradict
# the assumptions are dropped, and conditions they imply removed. Answers are Syms
# (±∞ as Sym(Inf)); `gruntz_cases`'s cases become a `Cases`, its conditions relations,
# and a limit that does not exist or is undefined an error that calling the case throws.
# As in GruntzLimit, the other symbols are real numbers.

# |u^r| as |u|^r for u and r real (here: free of i)
_abs_of_powers(e::Sym) = _replace_walk(e) do t
    t.kind == FN && t.name === :abs && length(t.args) == 1 && t.args[1].kind == POW || return nothing
    b, r = t.args[1].args
    (has(b, IM) || has(r, IM)) && return nothing
    abs(_abs_of_powers(b))^r
end

# does e depend on x: not through a derivative at a point whose bound variable is x (f'(3)
# is Derivative(f(x), x, 3))
_depends(e::Sym, x::Sym) = !has(e, x) ? false : _eq(e, x) ? true :
    _isderivat(e) ? (has(e.args[3], x) || (!_eq(e.args[2], x) && has(e.args[1], x))) :
    any(a -> _depends(a, x), e.args) || (e.kind == MUL && any(a -> _depends(a, x), e.exps))

# the unknown functions (SymFunction(:f)(x), or derivatives of them) depending on x
function _unknown_fns!(out, e::Sym, x::Sym)
    _depends(e, x) || return out
    if e.kind == FN && (e.name === :Derivative ||
                        (!haskey(FUNCTION_RULES, e.name) && !(e.name in _NO_CHAIN)))
        any(u -> _eq(u, e), out) || push!(out, e)
        # (a derivative's function and variable are bound: only its point, f'(x - t))
        e.name === :Derivative && length(e.args) < 3 && return out
    end
    i0 = e.kind == FN && e.name === :Derivative ? 3 : 1
    for i in i0:length(e.args)
        _unknown_fns!(out, e.args[i], x)
    end
    e.kind == MUL && foreach(a -> _unknown_fns!(out, a, x), e.exps)
    out
end

# the names of the unknown functions in e (a derivative's function included)
function _unknown_names!(out::Set{Symbol}, e::Sym)
    e.kind == FN && e.name !== :Derivative && !haskey(FUNCTION_RULES, e.name) &&
        !(e.name in _NO_CHAIN) && push!(out, e.name)
    foreach(a -> _unknown_names!(out, a), e.args)
    e.kind == MUL && foreach(a -> _unknown_names!(out, a), e.exps)
    out
end

function _unknown_consts!(out, e::Sym, x::Sym)
    if e.kind == FN && !_depends(e, x) && (e.name === :Derivative ||
                                      (!haskey(FUNCTION_RULES, e.name) && !(e.name in _NO_CHAIN)))
        any(c -> _eq(c, e), out) || push!(out, e)
        return out
    end
    # (a derivative's function and variable are bound: only its point, f'(x - t))
    i0 = e.kind == FN && e.name === :Derivative && length(e.args) > 2 ? 3 : 1
    for i in i0:length(e.args)
        _unknown_consts!(out, e.args[i], x)
    end
    e.kind == MUL && foreach(a -> _unknown_consts!(out, a, x), e.exps)
    out
end

_isunknown_call(e::Sym) = e.kind == FN && !haskey(FUNCTION_RULES, e.name) && !(e.name in _NO_CHAIN)

# e = u(args), or a partial derivative of an unknown function u at args, as (u, args,
# orders), orders[i] the number of derivatives in the i-th argument; else nothing. In
# Derivative(F, v) and Derivative(F, v, a), v must be one of the arguments of F's function
# and occur in no other.
function _split_unknown(e::Sym)
    _isunknown_call(e) && return SymFunction(e.name), e.args, zeros(Int, length(e.args))
    (e.kind == FN && e.name === :Derivative && length(e.args) in (2, 3)) || return nothing
    r = _split_unknown(e.args[1])
    r === nothing && return nothing
    u, args, orders = r
    v = e.args[2]
    i = findfirst(a -> _eq(a, v), args)
    (i === nothing || count(a -> has(a, v), args) != 1) && return nothing
    orders = copy(orders)
    orders[i] += 1
    if length(e.args) == 3
        args = copy(args)
        args[i] = e.args[3]
    end
    u, args, orders
end

# the partial derivative of u at args, as diff writes it
function _unknown_derivative(u::SymFunction, args, orders)
    args = Sym[Sym(a) for a in args]
    all(iszero, orders) && return u(args...)
    length(args) == 1 && return SymDerivative(u, orders[1])(args[1])
    # in new variables, then at the point (a symbol found in one argument only stays itself)
    vs = copy(args)
    seen = u(args...)
    for (i, k) in enumerate(orders)
        k == 0 && continue
        (_isnamed(args[i]) && count(a -> has(a, args[i]), args) == 1) && continue
        vs[i] = _fresh_dummy(seen)
        seen += vs[i]
    end
    e = u(vs...)
    for (v, k) in zip(vs, orders), _ in 1:k
        e = diff(e, v)
    end
    for (v, a) in zip(vs, args)
        _eq(v, a) || (e = subs(e, v => a))
    end
    e
end

# for GruntzLimit: an unknown function's term split; one that depends on x and cannot be
# is an error
function _gruntz_functions(x::Sym)
    function split(t)
        t isa Sym || return nothing
        r = _split_unknown(t)
        r === nothing && t.kind == FN && t.name === :Derivative && throw(_unknown_limit_error(t, x))
        r
    end
    GruntzLimit.UnknownFunctions(split, _unknown_derivative)
end
_unknown_limit_error(u, x) = ArgumentError("limit: $u is an unknown function of $x; its limit is not known")

# the unknown function call a derivative is of: u(t) in Derivative(Derivative(u(t), t), t)
_derivative_fn(e::Sym) = e.kind == FN && e.name === :Derivative ? _derivative_fn(e.args[1]) : e

# functions that are not continuous where they are defined
const _STEP_FNS = (:sign, :floor, :ceil, :trunc, :round, :heaviside, :dirac, :piecewise, :mod, :rem,
                   :frac, :angle, :Sum, :Product)

# f with unknown functions of x that are continuous and not taken to be smooth (u ∉ Smooth):
# u(g(x)) tends to u(lim g). A term of f, or a factor of a term, with such a call is
# continuous at x0 where it is defined (once each call is put at its limit), and tends to its
# value there; the rest of the term must have a finite limit. A term that is not, such as a
# difference quotient, is an error.
function _continuous_limit(f::Sym, x::Sym, x0, dir, assume, A)
    rough(t) = any(u -> u.name !== :Derivative && !_issmooth(A, u.name), _unknown_fns!(Sym[], t, x))
    err() = ArgumentError("limit: $f has an unknown function of $x that is not smooth; its limit is not known")
    atinf = (x0 isa Real && isinf(x0)) || (x0 isa Sym && _isinfpt(x0))
    finite(v) = v isa Sym && !_has_node(v, t -> _isinfpt(t) || (t.kind == NUMBER && isfloat(t.num) && isnan(Float64(t.num))))
    function lim(e)
        L = try limit(e, x => x0; dir, assume) catch e; e isa GruntzError ? throw(err()) : rethrow() end
        finite(L) ? L : throw(err())
    end
    # a factor with such calls: its value at x0, the outermost calls at their limits
    function value(t::Sym)
        calls = Sym[]
        outer!(e) = (e.kind == FN && _isunknown_call(e) && !_issmooth(A, e.name) && _depends(e, x)) ?
            (any(c -> _eq(c, e), calls) || push!(calls, e)) :
            (foreach(outer!, e.args); e.kind == MUL && foreach(outer!, e.exps))
        outer!(t)
        t = subs(t, (c => SymFunction(c.name)((lim(a) for a in c.args)...) for c in calls)...)
        _has_node(t, e -> e.kind == FN && e.name in _STEP_FNS && has(e, x)) && throw(err())
        if has(t, x)
            atinf && throw(err())
            t = try subs(t, x => Sym(x0)) catch e; _isdivzero(e) ? throw(err()) : rethrow() end
        end
        finite(t) ? t : throw(err())
    end
    function term(t::Sym)
        t.kind == MUL || return value(t)
        fs = [t.args[i]^t.exps[i] for i in eachindex(t.args)]
        r = [g for g in fs if rough(g)]
        rest = Sym(t.num) * prod(Sym[g for g in fs if !rough(g)]; init = ONE)
        prod(Sym[value(g) for g in r]; init = ONE) * (has(rest, x) ? lim(rest) : rest)
    end
    ts = f.kind == ADD ? [f.coefs[i] * f.args[i] for i in eachindex(f.args)] : [f]
    f.kind == ADD && push!(ts, Sym(f.num))
    g = sum(Sym[rough(t) ? term(t) : t for t in ts]; init = ZERO)
    limit(g, x => x0; dir, assume)
end

const _LIMIT_FLOATS = ScopedValue(false)

# jₙ(u) (j = true) or yₙ(u) by j₀ = sin u/u, j₁ = sin u/u² - cos u/u, y₀ = -cos u/u,
# y₁ = -cos u/u² - sin u/u and f_{k+1} = (2k + 1)/u f_k - f_{k-1}
function _spherical_bessel_elementary(j::Bool, n::Int, u::Sym)
    f0 = j ? sin(u) / u : -cos(u) / u
    f1 = j ? sin(u) / u^2 - cos(u) / u : -cos(u) / u^2 - sin(u) / u
    n == 0 && return f0
    for k in 1:(n - 1)
        f0, f1 = f1, (2k + 1) / u * f1 - f0
    end
    f1
end

# x only in polynomials and Airy functions (of such arguments) in f
function _airy_polynomial(f::Sym, x::Sym)
    has(f, x) || return true
    _eq(f, x) && return true
    k = f.kind
    k == ADD && return all(a -> _airy_polynomial(a, x), f.args)
    if k == MUL
        return all(i -> !has(f.args[i], x) || (f.exps[i].kind == NUMBER && _isint(f.exps[i].num) && f.exps[i].num > N0 &&
                                                 _airy_polynomial(f.args[i], x)), eachindex(f.args)) &&
               all(p -> !has(p, x), f.exps)
    end
    k == POW && return !has(f.args[2], x) && f.args[2].kind == NUMBER && _isint(f.args[2].num) && f.args[2].num > N0 &&
                       _airy_polynomial(f.args[1], x)
    k == FN && f.name in (:airyai, :airybi, :airyaiprime, :airybiprime) && return all(a -> _airy_polynomial(a, x), f.args)
    false
end

"""
    limit(f, x => x0; dir = :both, assume = nothing)

The limit of `f` as `x` tends to `x0`: a number, an expression, or `±Inf`. The limit is
two-sided unless `dir` is `:+` (from above) or `:-` (from below). Computed by Gruntz's
algorithm ([GruntzLimit](https://github.com/SymJ-jl/GruntzLimit.jl)), which handles
exponentials and logarithms that cancel in ways numerical evaluation cannot follow.

The other symbols are real numbers, and the answer is the generic one: a constant that
may vanish is taken to be nonzero. Facts about them can be given with `assume` (or in
an [`assuming`](@ref) block, see [`Assumptions`](@ref)). When the limit depends on the
sign of something the facts leave open, the answer is a `Cases` value, one limit for each
case, which can be called with values (`cs(a => 2)`). The limit is a `Sym`, `Sym(Inf)` or
`Sym(-Inf)` for an infinite one. A limit that does not exist (`sin(x)` at `Inf`) throws
a `GruntzError`.

`f` may itself be a `Cases` value (as a definite integral with a variable end gives): the
cases whose conditions on `x` hold near `x0` are kept, each with its limit (∫₁ᴹ as `M → ∞`
takes the case `M > 1`).

An unknown function (`@syms u()`) is taken to be smooth near the finite point where its
argument tends, so limits of difference quotients are derivatives. With the fact
`u ∉ Smooth` (`assume = @assume(u ∉ Smooth)`, see [`Smooth`](@ref)) `u` is only taken to be
continuous: `u(g(x))` tends to `u` at the limit of `g`, in a term that is defined there, and
a difference quotient or a derivative of `u` is an error. With `u ∉ Continuous` (see
[`Continuous`](@ref)) nothing is assumed of `u`, and a limit that depends on its values near
the point is an error. Its limit at `±Inf` is never known. (A function with a branch cut,
`log(u(x))`, is taken to be continuous where it is defined, as it is for a symbol `log(a + x)`:
on the cut, `u(c)` a negative real, the limit from one side may differ.)

```julia
limit(sin(x) / x, x => 0)                    # 1
limit((1 + 1 / x)^x, x => Inf)               # ℯ
limit(1 / x, x => 0; dir = :+)               # Inf
limit(x^a, x => Inf)                         # a < 0 => 0, a == 0 => 1, a > 0 => Inf
limit(x^a, x => Inf; assume = @assume(a > 1))   # Inf
@syms c h u()
limit((u(c + h) - u(c)) / h, h => 0)         # Derivative(u(c), c), that is u'(c)
```
"""
function limit(f, xx0::Pair; dir = :both, assume = nothing)
    # floating point input: the answer's numbers floats again (Gruntz works with the
    # rationals the floats stand for; limit(0.36 + 1/k, k => Inf) was 9/25); limits
    # taken inside keep exact numbers
    (_LIMIT_FLOATS[] || !(f isa Union{Sym,Number}) || _isexactex(Sym(f))) && return _limit(f, xx0, dir, assume)
    r = with(() -> _limit(f, xx0, dir, assume), _LIMIT_FLOATS => true)
    r isa Cases ? _map_cases(_limit_floatify, r) : _limit_floatify(r)
end

_limit_floatify(v) = v isa Sym && !_isinfpt(v) ? _floatify(v) : v

const _ZETA_DEPTH = ScopedValue(0)
function _zeta_limit(f::Sym, x::Sym, x0, dir, assume)
    zs = Sym[]
    _has_node(f, t -> (t.kind == FN && t.name === :zeta && length(t.args) == 1 && has(t, x) &&
                       !any(z -> _eq(z, t), zs) && push!(zs, t); false))
    big = Sym[]
    for z in zs
        u = z.args[1]
        Lu = with(() -> limit(u, x => x0; dir, assume), _ZETA_DEPTH => 1)
        Lu isa Sym && _isinfpt(Lu) || continue
        Lu.num < N0 && throw(ArgumentError("limit: zeta($u) has no limit as $u → -∞"))
        push!(big, z)
    end
    isempty(big) && return nothing
    cut(m) = subs(f, (z => _add_many(Sym[Sym(j)^(-z.args[1]) for j in 1:m]) for z in big)...)
    L3 = with(() -> limit(cut(3), x => x0; dir, assume), _ZETA_DEPTH => 1)
    L4 = with(() -> limit(cut(4), x => x0; dir, assume), _ZETA_DEPTH => 1)
    (L3 isa Sym && L4 isa Sym && (_eq(L3, L4) || iszero(simplify(L3 - L4)))) ||
        throw(ArgumentError("limit: the limit of zeta's series at +∞ is not settled by its first terms"))
    L3
end

function _limit(f, xx0::Pair, dir, assume)
    x, x0 = Sym(xx0.first), xx0.second
    _isnamed(x) || throw(ArgumentError("limit: $x is not a symbol"))
    dir = dir in (:+, +, "+") ? :+ : dir in (:-, -, "-") ? :- : dir in (:both, "both") ? :both :
        throw(ArgumentError("limit: dir must be :both, :+ or :-, not $(repr(dir))"))
    f = _sinc_elementary(Sym(f))
    # harmonic numbers of an argument in x as digamma, which Gruntz takes: H(u) = ψ(u + 1) + γ
    # (SymPy #14204, #14125)
    if _hasfn(f, :harmonic)
        f = _replace_walk(f) do t
            (t.kind == FN && t.name === :harmonic && length(t.args) == 1 && has(t.args[1], x)) ?
                apply_function(:digamma, Sym[t.args[1] + 1]) + Sym(Base.MathConstants.eulergamma) : nothing
        end
    end
    # ζ(u) with u → +∞, which Gruntz does not take: its Dirichlet series 1 + 2⁻ᵘ + 3⁻ᵘ + …,
    # cut after 3⁻ᵘ, the answer checked with 4⁻ᵘ added; u → -∞: no limit (zeros at the
    # negative even integers between growing values) (ζ(2k) as k → ∞ is 1; SymPy #6909)
    if _ZETA_DEPTH[] == 0 && _has_node(f, t -> t.kind == FN && t.name === :zeta && length(t.args) == 1 && has(t, x))
        L = Base.inferencebarrier(_zeta_limit)(f, x, x0, dir, assume)
        L === nothing || return L
    end
    # spherical Bessel functions of small integer order in their elementary forms, which
    # Gruntz takes: j₀(u) = sin u/u, … (SymPy #11776)
    if _has_fn(f, (:sphericalbesselj, :sphericalbessely))
        f = _replace_walk(f) do t
            (t.kind == FN && t.name in (:sphericalbesselj, :sphericalbessely) && length(t.args) == 2 && has(t.args[2], x)) || return nothing
            n = t.args[1]
            (n.kind == NUMBER && isexact(n.num) && _isint(n.num) && N0 <= n.num <= SymNumber(10)) || return nothing
            _spherical_bessel_elementary(t.name === :sphericalbesselj, _toint(n.num), t.args[2])
        end
    end
    # Fresnel integrals: of an argument tending to ±∞, their asymptotic expansions, the
    # answer checked with a term more; else in erf, which Gruntz takes
    if _has_node(f, t -> t.kind == FN && t.name in (:fresnels, :fresnelc) && has(t, x))
        L = Base.inferencebarrier(_fresnel_limit)(f, x, x0, dir, assume)
        L === nothing || return L
    end
    # Airy functions are entire: at a finite point, with x only in polynomials and Airy
    # functions, the limit is the value there (airyai(2), not a Bessel form; arguments ≤ 0
    # too, which Gruntz refuses)
    if !(x0 isa Real && isinf(x0)) && !(x0 isa Sym && _isinfpt(x0)) &&
       _has_fn(f, (:airyai, :airybi, :airyaiprime, :airybiprime)) && _airy_polynomial(f, x)
        v = try subs(f, x => Sym(x0)) catch err; _isdivzero(err) || rethrow(); nothing end
        v === nothing || return v
    end
    # a sum left unevaluated in x: no limit taken of it (SymPy #14196)
    _has_node(f, t -> t.kind == FN && t.name in (:Sum, :Product) && has(t, x)) &&
        throw(ArgumentError("limit: an unevaluated sum or product in $x; its limit is not known"))
    # ₂F₁ of an argument in x, which Gruntz does not take: by its expansion where the
    # argument tends (SymPy #24879)
    if _hasfn(f, :_₂F₁) && _HYP_DEPTH[] == 0
        # (through an inference barrier: inferring limit within its own call recursed
        # until the stack overflowed during precompilation)
        h = Base.inferencebarrier(_hyp2f1_limit)
        # (new bindings: a reassigned capture is boxed)
        L = let f = f, x0 = x0
            with(() -> h(f, x, x0, dir, assume), _HYP_DEPTH => 1)
        end
        L === nothing || return L
    end
    # |u^r| = |u|^r, the symbols real: |(-n/(n+1))^n| = (n/(n+1))^n (SymPy #26513)
    f = _abs_of_powers(f)
    # an unknown function of x: GruntzLimit expands it by Taylor's formula, as it is taken
    # to be smooth; with u ∉ Smooth it is only continuous (a derivative of it need not
    # exist), and with u ∉ Continuous its limit is not known (#27143)
    A = _assumptions(assume)
    us = _unknown_fns!(Sym[], f, x)
    for u in us
        all(n -> _iscontinuous(A, n), _unknown_names!(Set{Symbol}(), u)) || throw(_unknown_limit_error(u, x))
        u.name === :Derivative && !_issmooth(A, _derivative_fn(u).name) && throw(_unknown_limit_error(u, x))
    end
    any(u -> u.name !== :Derivative && !_issmooth(A, u.name), us) &&
        return _continuous_limit(f, x, x0, dir, assume, A)
    u = isempty(us) ? nothing : first(us)
    functions = u === nothing ? (;) : (; functions = _gruntz_functions(x))
    # one free of x, f(2), is a constant: a symbol for the limit, put back after (beside
    # f(2 + x), GruntzLimit must see that it is the same function)
    cs = Sym[]
    _unknown_consts!(cs, f, x)
    u === nothing || filter!(c -> _split_unknown(c) === nothing, cs)
    if !isempty(cs)
        ks = [Sym(Symbol("_lim_c", i)) for i in eachindex(cs)]
        L = limit(subs(f, (c => k for (c, k) in zip(cs, ks))...), x => x0; dir, assume)
        return L isa Sym ? subs(L, (k => c for (c, k) in zip(cs, ks))...) : L
    end
    x0 = x0 isa Sym && x0.kind == NUMBER && isfloat(x0.num) && isinf(Float64(x0.num)) ? Float64(x0.num) : x0
    signs = Pair{Sym,Symbol}[]
    if A !== nothing
        for p in _named(f)
            # (declared complex, p ∈ ℂ, as well as p ∉ ℝ: taken real, ∫₀^∞ e^(-t(1 + iw)) lost
            # its condition Im w < 1; SymPy #16242)
            _eq(p, x) || (get(A.notin, p, Int8(0)) < _RR && get(A.dom, p, _RR) != _CR) ||
                throw(ArgumentError("limit: the other symbols are taken to be real, and $p is not"))
        end
        sub = [k => v for (k, v) in A.subst if !_eq(k, x)]
        if !isempty(sub)
            f = subs(f, sub...)
            x0 isa Real || (x0 = subs(Sym(x0), sub...))
        end
        signs = _gruntz_signs(A, x)
        # an integer variable at ±∞: sin(πv), cos(πv) without v's integer-valued polynomial part
        if get(A.dom, x, _CR) == _ZR && x0 isa Real && isinf(x0)
            f = _integer_trig_shift(f, x, x0, A)
        end
    end
    x0g = x0 isa Real ? x0 : Sym(x0)
    # a piecewise function whose conditions are free of x (a ≠ 0) is a split on the
    # parameters: the limit of each branch, under its condition
    P = _param_piecewise(f, x)
    if P !== nothing
        return let f = f, x0 = x0
            piecewise((c => limit(subs(f, P => v), x => x0; dir, assume) for (c, v) in _pieces(P))...)
        end
    end
    # piecewise functions, heaviside and dirac: the piece on each side
    if _haspieces(f, x)
        if x0g isa Real && isinf(x0g)
            f = _pieces_near(f, x, x0g, x0g > 0 ? :- : :+, assume)
        elseif dir === :both
            fp, fm = _pieces_near(f, x, x0g, :+, assume), _pieces_near(f, x, x0g, :-, assume)
            if !_eq(fp, fm)
                Lp, Lm = limit(fp, x => x0; dir = :+, assume), limit(fm, x => x0; dir = :-, assume)
                _sameanswer(Lp, Lm) || throw(GruntzError("one-sided limits differ", :nolimit))
                return Lp
            end
            f = fp
        else
            f = _pieces_near(f, x, x0g, dir, assume)
        end
    end
    # c b^e, e free of x and positive by the assumptions, b → 0: 0 (x^n at 0 for an integer
    # n > 0 from either side, where Gruntz takes log(x); SymPy #24067)
    if A !== nothing
        r = _zero_base_power(f, x, x0, dir, assume, A)
        r === nothing || return r
    end
    # the generic answer, as gruntz_limit gives it (a constant that may vanish taken to be
    # nonzero, where the expression is defined); by cases only when the limit depends on a
    # sign that is not decided
    L = try
        _gruntz_limit(f, x, x0g; dir, signs, functions...)
    catch err
        (err isa GruntzError && err.kind === :sign) || rethrow()
        nothing
    end
    L === nothing || return _limit_value(L)
    cs = _gruntz_cases(f, x, x0g; dir, signs, functions...)
    cases = Pair{Vector{Any},Any}[]
    for (conds, v) in cs
        rels = Any[_relation(c) for c in conds]
        if A !== nothing && !isempty(rels)
            B = try _build(_flatten!(Any[], (A.facts, rels))) catch err; err isa ArgumentError || rethrow(); A end
            B === nothing && continue                     # excluded by the assumptions
            any(r -> _holds(r, A) === false, rels) && continue   # (2^y > y for y > 0)
            rels = _simplify_conds(rels, A)
        end
        push!(cases, rels => _limit_value(v))
    end
    isempty(cases) && throw(ArgumentError("limit: no case is consistent with the assumptions"))
    # the cases left cover what the assumptions allow: one answer throughout is the answer
    c1 = cases[1].second
    all(c -> _sameanswer(c.second, c1), cases) && (cases = [Any[] => c1])
    if length(cases) == 1 && isempty(cases[1].first)
        v = cases[1].second
        v isa Exception && throw(v)
        return v
    end
    T = typejoin(map(c -> typeof(c.second), cases)...)
    Cases{T}([c.first => c.second for c in cases])
end

# For an integer n: sin(πv) = (-1)^p sin(π(v - p)) and cos(πv) = (-1)^p cos(π(v - p)) for
# any integer-valued p; with p the polynomial part of v's expansion at ±∞ (integer
# coefficients), v - p has a limit: sin(π√(4n² + 1)) = sin(π(√(4n² + 1) - 2n)) → 0
# (SymPy #28313)
function _integer_trig_shift(f::Sym, n::Sym, x0::Real, A)
    _replace_walk(f) do e
        (e.kind == FN && e.name in (:sin, :cos) && length(e.args) == 1) || return nothing
        v = expand(e.args[1] / PI)
        has(v, n) || return nothing
        s = try series(v, n, x0, 2) catch err; err isa ArgumentError || rethrow(); return nothing end
        (isempty(s.pcs) && isone(s.pre)) || return nothing   # exponential, oscillating or power factors
        p = ZERO
        for (ex, c) in zip(s.ps.e, s.ps.c)
            ex > 0 && continue                       # the vanishing terms (t = 1/n)
            (isinteger(ex) && c.kind == NUMBER && _isint(c.num)) || return nothing
            p += c * (x0 > 0 ? n : -n)^Int(-ex)
        end
        iszero(p) && return nothing
        # (refining only the sign: refine would take the integer multiple of π back out)
        _refine((-1)^p, A) * apply_function(e.name, Sym[PI * expand(v - p)])
    end
end

# GruntzLimit called behind an inference barrier: its results are inferred `Any` in any case,
# and inferred through, its numeric code ties SymJ's compiled code to Base methods that other
# packages add to (`float`; a first `diff` after loading ForwardDiff took 22 s, not 18 s).
_gruntz_limit(f, x, x0; kw...) = Base.inferencebarrier(GruntzLimit.gruntz_limit)(f, x, x0; kw...)
_gruntz_cases(f, x, x0; kw...) = Base.inferencebarrier(GruntzLimit.gruntz_cases)(f, x, x0; kw...)

const _GRUNTZ_REL = Dict(:< => :lt, :<= => :le, :(==) => :eq, :!= => :ne, :>= => :ge, :> => :gt)
_relation(c) = Relation(_GRUNTZ_REL[c.rel], Sym(c.lhs), Sym(c.rhs))

function _limit_value(v)
    v isa Exception && return v
    v === :nolimit && return GruntzLimit.GruntzError("the limit does not exist", :nolimit)
    v === :undefined && return GruntzLimit.GruntzError("the expression is not defined there", :undefined)
    Sym(v)
end

# the assumptions as GruntzLimit's signs: c => :positive, :nonnegative or :nonzero
function _gruntz_signs(A::Assumptions, x::Sym)
    out = Pair{Sym,Symbol}[]
    for (p, S) in A.sets
        _eq(p, x) && continue
        isempty(S.intervals) && continue
        I1, I2 = first(S.intervals), last(S.intervals)
        I1.lo === nothing || push!(out, expand(p - I1.lo) => (I1.lclosed ? :nonnegative : :positive))
        I2.hi === nothing || push!(out, expand(I2.hi - p) => (I2.rclosed ? :nonnegative : :positive))
        for (I, J) in zip(S.intervals[1:end-1], S.intervals[2:end])    # a single point left out
            I.hi !== nothing && J.lo !== nothing && I.hi == J.lo && !I.rclosed && !J.lclosed &&
                push!(out, expand(p - I.hi) => :nonzero)
        end
    end
    for c in A.lin
        e = expand(_add_many(Sym(v) * t for (t, v) in c.a) + c.k)
        has(e, x) || push!(out, e => (c.strict ? :positive : :nonnegative))
    end
    for d in A.nonzero
        has(d, x) || push!(out, d => :nonzero)
    end
    for (p, vs) in A.excluded
        _eq(p, x) && continue
        for v in vs
            push!(out, expand(p - v) => :nonzero)
        end
    end
    out
end

## an answer by cases: its limit, and substitution into it

# The cases a limit in x keeps are those whose conditions on x hold near x0 on the side
# taken (M > 1 as M → ∞; x < c from below c); each kept case's answer has its limit,
# its conditions on other symbols kept. A condition on x that holds on one side only, with
# dir = :both, gives the two one-sided limits, which must agree.
function limit(cs::Cases, xx0::Pair; dir = :both, assume = nothing)
    x, x0 = Sym(xx0.first), xx0.second
    x0s = x0 isa Real && isinf(x0) ? Sym(Float64(x0)) : Sym(x0)
    if dir in (:both, "both") && !_isinfpt(x0s)
        Lp, Lm = limit(cs, xx0; dir = :+, assume), limit(cs, xx0; dir = :-, assume)
        _sameanswer(Lp, Lm) || throw(GruntzError("one-sided limits differ", :nolimit))
        return Lp
    end
    side = _isinfpt(x0s) ? (Float64(x0s.num) > 0 ? :- : :+) : (dir in (:+, +, "+") ? :+ : :-)
    out = Pair{Vector{Any},Any}[]
    for (conds, v) in cs
        keep = true
        rest = Any[]
        for c in conds
            _fact_has(c, x) || (push!(rest, c); continue)
            h = _eventually(c, x, x0s, side, assume)
            h === nothing && throw(ArgumentError("limit: cannot tell whether the case $(_condsstring([c])) holds as $x → $x0"))
            h || (keep = false; break)
        end
        keep || continue
        v isa Exception && throw(v)
        push!(out, rest => (v isa Sym ? limit(v, xx0; dir = side, assume) : v))
    end
    isempty(out) && throw(ArgumentError("limit: no case holds as $x → $x0"))
    length(out) == 1 && isempty(out[1].first) && return out[1].second
    T = typejoin(map(c -> typeof(c.second), out)...)
    Cases{T}(out)
end

# does the fact about x hold for x near x0 on the side (:+ above, :- below)? A fact d ⋈ 0
# holds there by the sign of d's one-sided limit, or for d = x - c with c = x0, by the side
function _eventually(c, x::Sym, x0::Sym, side::Symbol, assume)
    c isa _NotFact && return (h = _eventually(c.f, x, x0, side, assume); h === nothing ? nothing : !h)
    c isa Relation || return nothing
    d = expand(c.lhs - c.rhs)
    L = try limit(d, x => (_isinfpt(x0) ? Float64(x0.num) : x0); dir = side, assume) catch; return nothing end
    L isa Sym || return nothing
    s = _isinfpt(L) ? (Float64(L.num) > 0 ? 1 : -1) : _sign_known(L, assume)
    if s == 0
        # d → 0: its sign near x0 from the sign of d' at x0 (d = x - c: the side)
        _isinfpt(x0) && return nothing
        s = _sign_known(subs(diff(d, x), x => x0), assume)
        (s === nothing || s == 0) && return nothing
        side === :- && (s = -s)
        c.op in (:eq,) && return false
        c.op in (:ne,) && return true
    end
    s === nothing && return nothing
    c.op === :eq ? false : c.op === :ne ? true :
    c.op in (:gt, :ge) ? s > 0 : s < 0
end

# the sign of a constant, or of an expression from the assumptions: -1, 0, 1 or nothing
function _sign_known(v::Sym, assume)
    _hassymbol(v) || return _csign(v)
    A = _assumptions(assume)
    A === nothing && return nothing
    m = _signs(v, A)
    m === _POS ? 1 : m === _NEG ? -1 : m === _ZER ? 0 : nothing
end

# arithmetic on Cases whose values are expressions: case by case (1/c, where c is the
# Cases of an integral, fell through to vector division; SymPy #16182)
function _cases_values_op(f, cs::Cases)
    all(c -> c.second isa Union{Sym,Number,Exception}, cs.cases) ||
        throw(ArgumentError("arithmetic on Cases needs expressions as the values, not $(eltype(cs))"))
    _map_cases(v -> f(Sym(v)), cs)
end
for op in (:+, :-, :*, :/, :^), T in (:Number, :Sym)       # (each type: no ambiguity with Number / AbstractVector)
    @eval Base.$op(cs::Cases, a::$T) = _cases_values_op(v -> $op(v, a), cs)
    @eval Base.$op(a::$T, cs::Cases) = _cases_values_op(v -> $op(a, v), cs)
end
Base.:-(cs::Cases) = _cases_values_op(-, cs)
series(cs::Cases, x::Sym, x0 = 0, n::Real = 6) = _cases_values_op(v -> series(v, x, x0, n), cs)
# (the derivative of a sum with cases, Σ xᵏ; SymPy #14211)
Base.diff(cs::Cases, x::Sym, args...) = _cases_values_op(v -> diff(v, x, args...), cs)
# each case's value numerically, a vector of roots elementwise (a MethodError; SymPy review round 18)
N(cs::Cases) = _map_cases(v -> v isa AbstractVector ? map(N, v) : N(v), cs)

# Σ over k of each case's value, its conditions assumed; a case with its own cases
# within gives one case for each (Σₙ Σₖ aⁿbᵏ; SymPy #14235). Conditions on k: an error.
function _summation_kab(cs::Cases, k::Sym, a, b; assume = nothing)
    any(((conds, _),) -> any(c -> any(s -> _eq(s, k), _factsyms(c)), conds), cs) &&
        throw(ArgumentError("summation: the cases depend on the index $k"))
    out = Pair{Vector{Any},Any}[]
    for (conds, v) in cs
        if v isa Exception
            push!(out, conds => v)
            continue
        end
        A = assume === nothing ? Tuple(conds) : (Tuple(assume)..., conds...)
        r = try _summation_kab(Sym(v), k, a, b; assume = A) catch err
            (err isa ArgumentError || _isdivzero(err)) || rethrow()
            err
        end
        if r isa Cases
            for (c2, w) in r
                push!(out, Any[conds; c2] => w)
            end
        else
            push!(out, conds => r)
        end
    end
    Cases{Any}(out)
end

"""
    subs(cs::Cases, x => v, ...)

Substitution into each case: its answer and its conditions. A condition that becomes
decided (a statement about numbers) is dropped when it holds, and its case when it does
not; the answer of the one case left with no conditions is returned as it is.
"""
function subs(cs::Cases, ps::Pair...)
    out = Pair{Vector{Any},Any}[]
    for (conds, v) in cs
        keep = true
        rest = Any[]
        for c in conds
            c2 = _subsfact_case(c, ps)
            h = _decided(c2)
            h === nothing ? push!(rest, c2) : (h || (keep = false; break))
        end
        keep || continue
        push!(out, rest => _subsvals(v, ps))
    end
    isempty(out) && throw(ArgumentError("subs: no case holds for $(join(ps, ", "))"))
    if length(out) == 1 && isempty(out[1].first)
        v = out[1].second
        v isa Exception && throw(v)
        return v
    end
    T = typejoin(map(c -> typeof(c.second), out)...)
    Cases{T}(out)
end
_subsfact_case(c::_NotFact, ps) = _NotFact(_subsfact_case(c.f, ps))
_subsfact_case(c::Relation, ps) = Relation(c.op, subs(c.lhs, ps...), subs(c.rhs, ps...))
_subsfact_case(c::Membership, ps) = Membership(subs(c.x, ps...), c.set, c.negated)
_subsfact_case(c, ps) = c
# true or false for a fact about numbers; nothing otherwise
function _decided(c)
    c isa _NotFact && return (h = _decided(c.f); h === nothing ? nothing : !h)
    if c isa Relation
        d = c.lhs - c.rhs
        _hassymbol(d) || return try _holds_at(c, ()) catch; nothing end
        # with its symbols real, as a condition on an order is (b^2 + 1 > 0)
        A = try Assumptions(FactAnd(Any[p ∈ ℝ for p in free_symbols(d)])) catch; return nothing end
        return try _holds(c, A) catch; nothing end
    elseif c isa Membership
        _hassymbol(c.x) && return nothing
        r = c.x in c.set
        return r isa Bool ? r != c.negated : nothing
    end
    nothing
end

function _zero_base_power(f::Sym, x::Sym, x0, dir, assume, A)
    b, e, c = if f.kind == POW
        f.args[1], f.args[2], ONE
    elseif f.kind == MUL
        i = [j for j in eachindex(f.args) if has(f.args[j], x) || has(f.exps[j], x)]
        length(i) == 1 || return nothing
        j = only(i)
        f.args[j], f.exps[j], f / (f.args[j]^f.exps[j])
    else
        return nothing
    end
    (has(b, x) && !has(e, x) && _hassymbol(e) && !has(c, x)) || return nothing
    _ispos(e, A) || return nothing
    Lb = try limit(b, x => x0; dir, assume) catch err; err isa InterruptException && rethrow(); return nothing end
    Lb isa Sym && iszero(Lb) ? ZERO : nothing
end

# ₂F₁(a, b; c; z(x)) replaced by K terms of its expansion where z tends: Taylor at a
# finite z₀ ≠ 1 (₂F₁' = ab/c ₂F₁(a+1, b+1; c+1; z)); at z₀ = 1, for c - a - b not an
# integer, A ₂F₁(a, b; a+b-c+1; 1-z) + B (1-z)^(c-a-b) ₂F₁(c-a, c-b; c-a-b+1; 1-z); at
# z → -∞, for a - b not an integer, the 1/z connection formula. The limit is accepted
# when K + 2 terms give the same one; nothing otherwise.
const _HYP_DEPTH = ScopedValue(0)
function _hyp2f1_limit(f::Sym, x::Sym, x0, dir, assume)
    hs = Sym[]
    _replace_walk(f) do t
        t.kind == FN && t.name === :_₂F₁ && length(t.args) == 4 && has(t.args[4], x) &&
            !any(a -> has(a, x), t.args[1:3]) && !any(h -> _eq(h, t), hs) && push!(hs, t)
        nothing
    end
    isempty(hs) && return nothing
    G = SpecialFunctionsSupport.SF.gamma
    poch(a, k) = prod((a + i for i in 0:(k - 1)); init = ONE)
    ser(a, b, c, w, K) = _add_many(poch(a, k) * poch(b, k) / (poch(c, k) * factorial(k)) * w^k for k in 0:(K - 1))
    isint(v) = (v = simplify(v); v.kind == NUMBER && isexact(v.num) && _isint(v.num))
    function expansion(h, K)
        a, b, c, z = h.args
        z0 = try limit(z, x => x0; dir, assume) catch err; err isa InterruptException && rethrow(); return nothing end
        z0 isa Sym || return nothing
        if z0.kind == NUMBER && isinf(z0)
            z0.num < N0 || return nothing                     # z → +∞: on the branch cut
            isint(a - b) && return nothing
            w = 1 / z
            return G(c) * G(b - a) / (G(b) * G(c - a)) * (-z)^(-a) * ser(a, a - c + 1, a - b + 1, w, K) +
                   G(c) * G(a - b) / (G(a) * G(c - b)) * (-z)^(-b) * ser(b, b - c + 1, b - a + 1, w, K)
        end
        _hassymbol(z0) && return nothing
        if iszero(simplify(z0 - 1))
            isint(c - a - b) && return nothing
            u = 1 - z
            return G(c) * G(c - a - b) / (G(c - a) * G(c - b)) * ser(a, b, a + b - c + 1, u, K) +
                   G(c) * G(a + b - c) / (G(a) * G(b)) * u^(c - a - b) * ser(c - a, c - b, c - a - b + 1, u, K)
        end
        # Taylor at z₀: the k-th derivative (a)ₖ(b)ₖ/(c)ₖ ₂F₁(a+k, b+k; c+k; z₀)
        _add_many(poch(a, k) * poch(b, k) / (poch(c, k) * factorial(k)) *
                  apply_function(:_₂F₁, Sym[a + k, b + k, c + k, z0]) * (z - z0)^k for k in 0:(K - 1))
    end
    prev = nothing
    for K in (3, 5, 7, 9)
        subsd = Pair{Sym,Sym}[]
        for h in hs
            e = expansion(h, K)
            e === nothing && return nothing
            push!(subsd, h => e)
        end
        g = subs(f, subsd...)
        # the constant values ₂F₁(…; z₀) as symbols for Gruntz, put back after
        consts = Sym[]
        _replace_walk(g) do t
            t.kind == FN && t.name === :_₂F₁ && !has(t, x) && !any(c -> _eq(c, t), consts) && push!(consts, t)
            nothing
        end
        ks = [Sym(Symbol("_hypc", i)) for i in eachindex(consts)]
        isempty(consts) || (g = subs(g, (c => k for (c, k) in zip(consts, ks))...))
        L = try limit(g, x => x0; dir, assume) catch err; err isa InterruptException && rethrow(); return nothing end
        L isa Sym || return nothing
        isempty(consts) || (L = subs(L, (k => c for (c, k) in zip(consts, ks))...))
        prev !== nothing && _eq(simplify(L), simplify(prev)) && return prev
        prev = L
    end
    nothing
end
