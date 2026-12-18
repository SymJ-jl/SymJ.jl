## traversal

"""
    free_symbols(ex)

The variables appearing in `ex`, sorted by name, numbers in names by value: `x2` before
`x10`, and `@syms xs[1:10]` in the order of the indices.
"""
function free_symbols(ex::Sym)
    s = Set{Sym}()
    _free!(s, ex)
    _sort_by_name!(collect(s))
end

# symbols in the natural order of their names: runs of digits (subscripts too, negative
# after ₋) compare as numbers, so x2 < x10 and xs₋₁ < xs₀ < xs₁ < xs₁₀
_sort_by_name!(v::AbstractVector) = sort!(v; lt = (a, b) -> _natural_lt(string(a), string(b)))

_digitval(c::Char) = '0' <= c <= '9' ? c - '0' : '₀' <= c <= '₉' ? c - '₀' : -1

# the name split into runs of text (Strings) and of digits (BigInts, negative after ₋)
function _name_tokens(s::AbstractString)
    toks = Any[]
    cs = collect(s)
    i = 1
    while i <= length(cs)
        neg = cs[i] == '₋' && i < length(cs) && _digitval(cs[i + 1]) >= 0
        if neg || _digitval(cs[i]) >= 0
            j = neg ? i + 1 : i
            v = big(0)
            while j <= length(cs) && _digitval(cs[j]) >= 0
                v = 10v + _digitval(cs[j])
                j += 1
            end
            push!(toks, neg ? -v : v)
            i = j
        else
            j = i
            while j <= length(cs) && _digitval(cs[j]) < 0 && !(cs[j] == '₋' && j < length(cs) && _digitval(cs[j + 1]) >= 0)
                j += 1
            end
            push!(toks, String(cs[i:(j - 1)]))
            i = j
        end
    end
    toks
end

function _natural_lt(a::AbstractString, b::AbstractString)
    ta, tb = _name_tokens(a), _name_tokens(b)
    for (x, y) in zip(ta, tb)
        x == y && continue
        x isa BigInt && y isa BigInt && return x < y
        x isa BigInt && return true                  # a number before text
        y isa BigInt && return false
        return x < y
    end
    length(ta) == length(tb) ? a < b : length(ta) < length(tb)
end
free_symbols(::Number) = Sym[]

"""
    SymJ.isconstant(ex)::Bool

`true` when `ex` has no free variables, tested without allocating (as
`free_symbols` does). The variable of an unevaluated definite integral is
bound, so `SymJ.Integral(exp(-x^2), (x, -Inf, Inf))` is constant.

The test is structural: `sin(x)^2 + cos(x)^2` is not constant until it is
simplified. (SymPy's `is_constant` instead checks whether the value depends
on the variables.)

```julia
@syms x
SymJ.isconstant(sqrt(Sym(2)) + 1), SymJ.isconstant(x + 1)   # (true, false)
```
"""
isconstant(ex::Sym) = !_hasfree(ex)
isconstant(::Number) = true
# (of an array or a tuple, and of a relation (relations.jl): the union over the parts; SymPy #7204)
function free_symbols(xs::Union{AbstractArray,Tuple})
    s = Set{Sym}()
    for a in xs
        union!(s, free_symbols(a))
    end
    _sort_by_name!(collect(s))
end

# (internal, not exported: parameters are hidden until the name question is settled)
#     free_parameters(ex)
#
# The parameters appearing in `ex`, sorted by name.
function free_parameters(ex::Sym)
    s = Set{Sym}()
    _free!(s, ex, PARAMETER)
    _sort_by_name!(collect(s))
end
free_parameters(::Number) = Sym[]

function _free!(s, ex::Sym, k::Kind = SYMBOL)
    ex.kind == k && return push!(s, ex)
    if _isderivat(ex)                    # Derivative(f, v, a): v is bound
        t = _free!(Set{Sym}(), ex.args[1], k)
        delete!(t, ex.args[2])
        union!(s, t)
        return _free!(s, ex.args[3], k)
    end
    if _isdefint(ex)                     # Integral(f, v, a, b): v is bound
        t = _free!(Set{Sym}(), ex.args[1], k)
        delete!(t, ex.args[2])
        union!(s, t)
        _free!(s, ex.args[3], k)
        return _free!(s, ex.args[4], k)
    end
    for a in ex.args
        _free!(s, a, k)
    end
    for a in ex.exps
        _free!(s, a, k)
    end
    s
end

"""
    has(ex, x)

Does `x` occur as a subexpression of `ex`? (Matches whole nodes only, and the powers
`b^e` that a product holds as factors, so `has(-im, im)` and `has(x*sqrt(y), sqrt(y))`;
and a number is found where a sum or a product stores it, as `has(x - 1, -1)` and
`has(3x, 3)`.)
"""
has(ex::Sym, x::Sym) = _eq(ex, x) || _hasfactor(ex, x) || (x.kind == NUMBER && _hasstorednum(ex, x.num)) ||
    any(a -> has(a, x), ex.args) || any(a -> has(a, x), ex.exps)

"""
    occursin(x, ex::Sym)

Does `x` (an expression or a number) occur as a subexpression of `ex`? The same as
`SymJ.has(ex, x)`, with Julia's order, needle first: whole nodes only, and the powers a
product holds and the numbers a sum or product stores, so `occursin(sqrt(y),
x*sqrt(y))` and `occursin(3, 3x)`, but not `occursin(x + 1, x^2 + x + 1)` (the sum has
no node `x + 1`). For a pattern, see `occursin(p::SymJ.Pattern, ex)`.
"""
Base.occursin(x::Union{Sym,Number}, ex::Sym) = has(ex, Sym(x))

# a sum's constant and coefficients and a product's coefficient, not the implicit 0 and 1
# (has(x - 1, -1) was false; SymPy #16054)
_hasstorednum(ex::Sym, n::SymNumber) =
    (ex.kind == ADD && ((!iszero(ex.num) && ex.num == n) || any(c -> !isone(c) && c == n, ex.coefs))) ||
    (ex.kind == MUL && !isone(ex.num) && ex.num == n)

# a product stores b^e as the pair (b, e): a power x is one of its factors
_hasfactor(ex::Sym, x::Sym) = ex.kind == MUL && x.kind == POW &&
    any(i -> _eq(ex.args[i], x.args[1]) && _eq(ex.exps[i], x.args[2]), eachindex(ex.args))

## substitution and calling

"""
    subs(ex, x => v, ...)
    subs(ex, d::AbstractDict)

Replace subexpressions of `ex` and re-simplify; the parts no substitution reaches are
kept as they are, not rebuilt. Expressions are callable, so `ex(x => 1, y => 2)` is the
same as `subs(ex, x => 1, y => 2)`; see [`Sym`](@ref) calling for the single-value forms.

A symbol or a function call is replaced where it occurs. A power, sum or product is
also matched algebraically, by identities that hold for every value:

- a power `b^P`: `b^q` with `q/P` an integer `n` is `w^n`, and an exponent with terms is
  split, `b^(nP + r) = w^n b^r`;
- a sum: where every one of its terms occurs the same number `m` of times, `m*w` plus
  the rest;
- a product: an integer power of it inside a product.

```julia
subs(x^4, x^2 => w)                       # w^2
subs(x^3, x^2 => w)                       # x^3 (3/2 is not an integer)
subs(exp(x + 1), exp(-x) => w)            # ℯ/w
subs(2a + 2b + x, a + b => w)             # 2w + x
subs(x^2 * log(x)^2, x * log(x) => w)     # w^2
subs(f(g(x)), f => sin)                   # sin(g(x)): an unknown function by a function
```
"""
function subs(ex::Sym, ps::Pair...)::Sym
    # an unknown function replaced by a function: each call f(args…) by g(args…), and the
    # held derivatives of it then taken (subs(f(g(x)), f => sin); SymPy #23759)
    if any(p -> p.first isa SymFunction, ps)
        fs = [p for p in ps if p.first isa SymFunction]
        rest = [p for p in ps if !(p.first isa SymFunction)]
        ex = _subs_functions(ex, fs)
        isempty(rest) && return ex
        ps = Tuple(rest)
    end
    # a target b^u with an integer base b: powers c^w of powers c = b^m of it written b^(m w)
    # first, so they match (subs(4^x - 3*2^x + 2, 2^x => y) is y² - 3y + 2; SymPy #10829)
    for p in ps
        t = Sym(p.first)
        (t.kind == POW && t.args[1].kind == NUMBER && isexact(t.args[1].num) && _isint(t.args[1].num) &&
         t.args[1].num > SymNumber(1) && _hassymbol(t.args[2])) || continue
        b = big(_numerator(t.args[1].num))
        ex = _replace_walk(ex) do q
            (q.kind == POW && q.args[1].kind == NUMBER && isexact(q.args[1].num) && _isint(q.args[1].num) &&
             !_eq(q.args[1], t.args[1]) && _hassymbol(q.args[2])) || return nothing
            c = big(_numerator(q.args[1].num))
            m = _ilog(c, b)
            m === nothing && return nothing
            _mkpow_node(t.args[1], expand(Sym(m) * q.args[2]))
        end
    end
    _subs_top(ex, Dict{Sym,Sym}(Sym(p.first) => Sym(p.second) for p in ps))
end

function _subs_functions(ex::Sym, fs)
    _replace_walk(ex) do t
        t.kind == FN || return nothing
        for (f, g) in fs
            t.name === f.name && return Sym(g(t.args...))
        end
        # a held derivative whose function is now known
        if t.name === :Derivative && length(t.args) == 2 && !_has_unknown_fn(t.args[1])
            return diff(t.args[1], t.args[2])
        end
        nothing
    end
end
_has_unknown_fn(e::Sym) = (e.kind == FN && !haskey(FUNCTION_RULES, e.name)) || any(_has_unknown_fn, e.args) ||
    (e.kind == MUL && any(_has_unknown_fn, e.exps))
subs(ex::Sym, d::AbstractDict)::Sym = _subs_top(ex, Dict{Sym,Sym}(Sym(k) => Sym(v) for (k, v) in d))
subs(ex::Number, args...) = Sym(ex)

# whole nodes, unless a target is a power, a sum or a product, also matched algebraically
function _subs_top(ex::Sym, d::Dict{Sym,Sym})::Sym
    # x => x is no substitution: dropped, as a bound variable took it for a value
    # (subs(Derivative(f(x), x), x => x) was f'(x) at the point x, Derivative(f(x), x, x))
    any(((k, v),) -> _eq(k, v), d) && (d = Dict{Sym,Sym}(k => v for (k, v) in d if !_eq(k, v)))
    isempty(d) && return ex
    # a target c M, c a number ≠ 1 and M a power or product: M => v/c, so M is found in any
    # term (subs(2x² + y, 2x² => s) was unchanged; SymPy #5217)
    if any(k -> k.kind == MUL && !isone(k.num) && _subs_compound(k / Sym(k.num)), keys(d))
        d = Dict{Sym,Sym}((k.kind == MUL && !isone(k.num) && (M = k / Sym(k.num); _subs_compound(M))) ?
                          (M => v / Sym(k.num)) : (k => v) for (k, v) in d)
    end
    ck = [k => v for (k, v) in d if _subs_compound(k)]
    isempty(ck) ? _subs(ex, d) : _subs_alg(ex, d, ck)
end
# (c x with a number c ≠ 1 too: subs(2xy, 2x => z) = yz; SymPy #19422)
_subs_compound(k::Sym) = k.kind == POW || k.kind == ADD ||
    (k.kind == MUL && !(length(k.args) == 1 && _isone(k.exps[1]) && isone(k.num)))

# A node none of whose parts change is returned as it is (no rebuilding, so a
# substitution that misses most of a large expression allocates little).
function _subs(ex::Sym, d::Dict{Sym,Sym})::Sym
    v = get(d, ex, nothing)
    v === nothing || return v
    k = ex.kind
    if k == ADD
        na = _subs_args(ex.args, d)
        na === nothing && return ex
        return _add_many(Iterators.flatten(((Sym(ex.num),),
            (_scale(na[i], ex.coefs[i]) for i in eachindex(ex.args)))))
    elseif k == MUL
        powkeys = any(key -> key.kind == POW, keys(d))   # the dictionary is small
        # a factor b^e is stored as a pair, not a node: match it whole first (only
        # building the node when a power is being substituted)
        if powkeys && any(i -> !_isone(ex.exps[i]) && haskey(d, _mkpow(ex.args[i], ex.exps[i])), eachindex(ex.args))
            r = Sym(ex.num)
            for i in eachindex(ex.args)
                v = !_isone(ex.exps[i]) ? get(d, _mkpow(ex.args[i], ex.exps[i]), nothing) : nothing
                r = mul(r, v === nothing ? pow(_subs(ex.args[i], d), _subs(ex.exps[i], d)) : v)
            end
            return r
        end
        # (a number among the keys is not put into the exponents, which are structure,
        # as coefficients are: subs(x*y, 1 => 2) was x²y²; SymPy #21373)
        bs = _subs_args(ex.args, d)
        es = any(k -> k.kind == NUMBER, keys(d)) ? _subs_exps(ex.exps, d) : _subs_args(ex.exps, d)
        bs === nothing && es === nothing && return ex
        bs === nothing && (bs = ex.args)
        es === nothing && (es = ex.exps)
        r = Sym(ex.num)
        for i in eachindex(bs)
            r = mul(r, pow(bs[i], es[i]))
        end
        return r
    elseif k == POW
        b = _subs(ex.args[1], d)
        e = ex.args[2].kind == NUMBER ? ex.args[2] : _subs(ex.args[2], d)
        b === ex.args[1] && e === ex.args[2] && return ex
        return pow(b, e)
    elseif k == FN
        ex.name === :Derivative && return _subs_derivative(ex, d)
        ex.name === :piecewise && iseven(length(ex.args)) && return _subs_piecewise(ex, d)
        _isdefint(ex) && return _subs_defint(ex, d)
        _isindefint(ex) && return _subs_indefint(ex, d)
        _isboundsum(ex) && return _subs_bound(ex, d, apply_function)
        new = _subs_args(ex.args, d)
        new === nothing && return ex
        return apply_function(ex.name, new)
    end
    ex
end
# a piecewise function piece by piece: a piece whose condition becomes false is dropped
# without substituting into its value, and the first that becomes true ends the list
# (1/b at b = 0, in a piece for b ≠ 0 only, divided by zero; SymPy #23295)
function _subs_piecewise(ex::Sym, d::Dict{Sym,Sym})
    args = Sym[]
    for i in 1:2:length(ex.args)
        c = _truth(_subs(ex.args[i], d))
        c == ZERO && continue
        push!(args, c, _subs(ex.args[i + 1], d))
        c == ONE && break
    end
    isempty(args) && return Sym(NaN)
    apply_function(:piecewise, args)
end

# exponents substituted, numeric ones kept; nothing when none changes
function _subs_exps(exps::Vector{Sym}, d::Dict{Sym,Sym})
    new = Sym[e.kind == NUMBER ? e : _subs(e, d) for e in exps]
    all(i -> new[i] === exps[i], eachindex(exps)) ? nothing : new
end

# the parts substituted, or nothing when none changes (allocating only from the first
# change on)
function _subs_args(args::Vector{Sym}, d::Dict{Sym,Sym})
    for i in eachindex(args)
        a = _subs(args[i], d)
        a === args[i] && continue
        new = args[1:(i - 1)]
        push!(new, a)
        for j in (i + 1):length(args)
            push!(new, _subs(args[j], d))
        end
        return new
    end
    nothing
end

## algebraic substitution of compound targets
#
# Each rule is an identity: (b^P)^n = b^(nP) for an integer n, so b^q with q/P an integer
# n is w^n; b^(nP + r) = (b^P)^n b^r, for an exponent with terms (e^(x + 1) with e^x => w
# is e*w, e^x with e^(-x) => w is 1/w); a sum K inside a sum, every term of K there m times
# (m a number), is m*w plus the rest (2a + 2b + x with a + b => w is 2w + x); a product K
# inside a product as K^n, n an integer, is w^n times the rest (x^2 log(x)^2 with
# x log(x) => w is w^2). The parts are substituted first, then the node.

function _subs_alg(ex::Sym, d::Dict{Sym,Sym}, ck)
    v = get(d, ex, nothing)
    v === nothing || return v
    k = ex.kind
    r = if k == ADD
        _add_many(Iterators.flatten(((Sym(ex.num),),
            (_scale(_subs_alg(a, d, ck), c) for (a, c) in zip(ex.args, ex.coefs)))))
    elseif k == MUL
        prod((pow(_subs_alg(b, d, ck), _subs_alg(e, d, ck)) for (b, e) in zip(ex.args, ex.exps)); init = Sym(ex.num))
    elseif k == POW
        pow(_subs_alg(ex.args[1], d, ck), _subs_alg(ex.args[2], d, ck))
    elseif k == FN
        ex.name === :Derivative || _isdefint(ex) ? _subs(ex, d) : apply_function(ex.name, Sym[_subs_alg(a, d, ck) for a in ex.args])
    else
        ex
    end
    for (K, w) in ck
        r = _subs_node(r, K, w)
    end
    r
end

# the node r with the target K => w matched algebraically, or r
function _subs_node(r::Sym, K::Sym, w::Sym)::Sym
    _eq(r, K) && return w
    if K.kind == POW
        r.kind == POW && return something(_subs_pow(r.args[1], r.args[2], K, w), r)
        if r.kind == MUL
            out, hit = Sym(r.num), false
            for (b, e) in zip(r.args, r.exps)
                t = _subs_pow(b, e, K, w)
                hit |= t !== nothing
                out = mul(out, t === nothing ? pow(b, e) : t)
            end
            return hit ? out : r
        end
    elseif K.kind == ADD && r.kind == ADD
        return something(_subs_sum(r, K, w), r)
    elseif K.kind == MUL && r.kind == MUL
        return something(_subs_prod(r, K, w), _subs_prod_scaled(r, K, w), r)
    elseif K.kind == MUL && r.kind == ADD && length(K.args) == 1 && _isone(K.exps[1]) && isexact(K.num)
        # c t as a term of a sum, stored as the coefficient c of t: 2x + 4 with 2x => z
        t = K.args[1]
        hit = false
        terms = Sym[]
        for (c, a) in zip(r.coefs, r.args)
            q = c / K.num
            if _eq(a, t) && isexact(q) && _isint(q)
                push!(terms, Sym(q) * w); hit = true
            else
                push!(terms, Sym(c) * a)
            end
        end
        return hit ? Sym(r.num) + _add_many(terms) : r
    end
    r
end

# the target K => w once in the product r whose sum factors are numeric multiples of K's:
# 7(x + y)/z is stored as (7x + 7y)/z, and (x + y)/z => t gives 7t (SymPy #17225); nothing
# otherwise
function _subs_prod_scaled(r::Sym, K::Sym, w::Sym)
    any(b -> b.kind == ADD, K.args) || return nothing
    used = falses(length(r.args))
    coef = Sym(r.num) / Sym(K.num)
    for (B, P) in zip(K.args, K.exps)
        j = findfirst(eachindex(r.args)) do i
            used[i] && return false
            _eq(r.exps[i], P) || return false
            _eq(r.args[i], B) && return true
            (B.kind == ADD && r.args[i].kind == ADD) || return false
            λ = cancel(r.args[i] / B)
            λ.kind == NUMBER && !iszero(λ.num)
        end
        j === nothing && return nothing
        used[j] = true
        _eq(r.args[j], B) || (coef *= cancel(r.args[j] / B)^P)
    end
    rest = prod((pow(r.args[i], r.exps[i]) for i in eachindex(r.args) if !used[i]); init = ONE)
    coef * w * rest
end

# b^q with the target B^P => w: w^n b^(q - nP), or nothing
function _subs_pow(b::Sym, q::Sym, K::Sym, w::Sym)
    B, P = K.args[1], K.args[2]
    _eq(b, B) || return nothing
    n = q / P
    if n.kind == NUMBER
        isinteger(n) && !iszero(n) || return nothing
        # (b itself is no power of the target: x with 1/x => w stays x, as in SymPy; a
        # value put in, x for 1/x, was taken back as 1/x, subs(x + 1/x, 1/x => x) = 2/x;
        # SymPy #10175)
        _isone(q) && n.num < N0 && return nothing
        return pow(w, n)
    end
    # an exponent with terms: n from the first term of P, the rest without P's terms
    q, P = expand(q), expand(P)
    tP, tq = _subs_terms(P), _subs_terms(q)
    isempty(tP) && return nothing
    c = get(tq, first(tP).first, nothing)
    c === nothing && return nothing
    n = c / first(tP).second
    (isinteger(n) && !iszero(n)) || return nothing
    rest = expand(q - n * P)
    any(t -> haskey(_subs_terms(rest), t), keys(tP)) && return nothing
    mul(pow(w, n), pow(b, rest))
end

# a sum's terms (constant left out) as term => numeric coefficient, in order
function _subs_terms(e::Sym)
    out = Dict{Sym,Sym}()
    e.kind == ADD && return Dict{Sym,Sym}(a => Sym(c) for (a, c) in zip(e.args, e.coefs))
    e.kind == NUMBER && return out
    e.kind == MUL && !isone(e.num) && return Dict{Sym,Sym}(e / Sym(e.num) => Sym(e.num))
    Dict{Sym,Sym}(e => ONE)
end

# the target sum K, every term of it m times in r: m*w + (r - m*K), or nothing
function _subs_sum(r::Sym, K::Sym, w::Sym)
    tr = Dict{Sym,Sym}(a => Sym(c) for (a, c) in zip(r.args, r.coefs))
    m = nothing
    for (a, c) in zip(K.args, K.coefs)
        cr = get(tr, a, nothing)
        cr === nothing && return nothing
        mi = cr / Sym(c)
        m === nothing ? (m = mi) : (_eq(m, mi) || return nothing)
    end
    m === nothing && return nothing
    add(mul(m, w), r - m * K)
end

# the target product K inside r as K^n (n an integer of one sign): w^n * r / K^n, or nothing
function _subs_prod(r::Sym, K::Sym, w::Sym)
    fr = Dict{Sym,Sym}(zip(r.args, r.exps))
    n = nothing
    for (b, e) in zip(K.args, K.exps)
        er = get(fr, b, nothing)
        er === nothing && return nothing
        q = er / e
        (q.kind == NUMBER && isexact(q.num)) || return nothing
        pos = q.num > N0
        ni = pos ? floor(q) : -floor(-q)          # toward 0
        iszero(ni) && return nothing
        if n === nothing
            n = ni
        else
            (n.num > N0) == pos || return nothing
            n = pos ? min(n, ni) : max(n, ni)
        end
    end
    n === nothing && return nothing
    # a coefficient: r's an integer multiple of K's to the n (6xy with 2x: 3yz; 3xy is
    # not matched by 2x)
    if !isone(K.num)
        c = r.num / K.num^_toint(n.num)
        (isexact(c) && _isint(c) && !iszero(c)) || return nothing
    end
    mul(pow(w, n), r / K^n)
end

# a derivative's variable is bound: Derivative(f, v) with v => a symbol renames it, with
# v => a value gives the derivative at a point, Derivative(f, v, a); at a point, only f's
# other symbols and the point are substituted
_isderivat(ex::Sym) = ex.kind == FN && ex.name === :Derivative && length(ex.args) == 3

# a definite integral Integral(f, v, a, b), ∫ₐᵇ f dv (printed Integral(f, (v, a, b)), as
# integrate takes it): v is bound, so only f's other symbols and the limits are substituted
_isdefint(ex::Sym) = ex.kind == FN && ex.name === :Integral && length(ex.args) == 4
_subs_defint(ex::Sym, d::Dict{Sym,Sym}) = _subs_bound(ex, d, _mkfn_node)

# an indefinite Integral(f, v): v renamed by an expression, refused a constant (Integral(a(2), 2)
# was made; SymPy #6928); f's other symbols substituted
_isindefint(ex::Sym) = ex.kind == FN && ex.name === :Integral && length(ex.args) == 2 && _isnamed(ex.args[2])
function _subs_indefint(ex::Sym, d::Dict{Sym,Sym})
    # (behind an inference barrier: _subs inside _subs made Julia 1.14's inference of the
    # package run past 40 minutes)
    _subs = Base.inferencebarrier(SymJ._subs)
    f, v = ex.args
    w = get(d, v, nothing)
    if w !== nothing
        # (a constant: no variable; an expression, y(x) from dsolve, renames it)
        _hassymbol(w) || throw(ArgumentError("subs: $v is the variable of the indefinite integral $ex; it takes no value ($v => $w)"))
        d2 = copy(d); delete!(d2, v)
        g = isempty(d2) ? f : _subs(f, d2)
        return _mkfn_node(:Integral, Sym[_subs(g, Dict{Sym,Sym}(v => w)), w])
    end
    g = _subs(f, d)
    g === f ? ex : _mkfn_node(:Integral, Sym[g, v])
end

# Sum(f, k, a, b) and Product(f, k, a, b): k is bound
_isboundsum(ex::Sym) = ex.kind == FN && ex.name in (:Sum, :Product) && length(ex.args) == 4

# F(f, v, a, b) with v bound: the limits substituted, f with v left alone. A value that
# contains v would be captured by it (Σₖ 1/(k² + y) with y => k is Σⱼ 1/(j² + k), not
# Σₖ 1/(k² + k)), so v is first renamed to a fresh symbol.
function _subs_bound(ex::Sym, d::Dict{Sym,Sym}, build)
    f0, v0, a, b = ex.args
    df = haskey(d, v0) ? Dict(k => w for (k, w) in d if !_eq(k, v0)) : d
    f, v = if any(((k, w),) -> has(f0, k) && has(w, v0), df)
        w = _fresh_bound(v0, f0, df)
        (_subs(f0, Dict(v0 => w)), w)
    else
        (f0, v0)
    end
    build(ex.name, Sym[_subs(f, df), v, _subs(a, d), _subs(b, d)])
end

# a symbol v′ (v′′, …) for a bound v, free in f and in the values of d
function _fresh_bound(v::Sym, f::Sym, d)
    used = union(free_symbols(f), (free_symbols(w) for w in values(d))...)
    nm = string(v.name)
    w = Sym(Symbol(nm, "′"))
    while w in used
        nm *= "′"
        w = Sym(Symbol(nm, "′"))
    end
    w
end
function _subs_derivative(ex::Sym, d::Dict{Sym,Sym})
    f, v = ex.args[1], ex.args[2]
    inner = haskey(d, v) ? delete!(copy(d), v) : d
    # a call in v replaced by a symbol free of v (f(x) => y) is not replaced inside the
    # derivative in v: f'(x) stays, as d/dx y would be 0 (SymPy #21658). By an expression
    # in v (f(x) => sin(x)), f is that function, and its derivative is taken.
    held(k, w) = k.kind == FN && has(k, v) && !has(w, v) && _hassymbol(w)
    if any(((k, w),) -> held(k, w), inner)
        inner = Dict{Sym,Sym}(k => w for (k, w) in inner if !held(k, w))
    end
    # a value containing v would be captured by it (∂f(x, y)/∂y with x => y is ∂₂f(y, y),
    # not d/dy f(y, y); SymPy #13795): v renamed first, the derivative taken at the point v
    # (a call in v replaced, f(x) => sin(x), is the function's definition, not a capture)
    if any(((k, w),) -> has(f, k) && !has(k, v) && has(w, v), inner)
        t = _fresh_bound(v, f, inner)
        pt = length(ex.args) == 3 ? _subs(ex.args[3], d) : get(d, v, v)
        return apply_function(:Derivative, Sym[_subs(_subs(f, Dict(v => t)), inner), t, pt])
    end
    fs = _subs(f, inner)
    if length(ex.args) == 3
        return apply_function(:Derivative, Sym[fs, v, _subs(ex.args[3], d)])
    end
    w = get(d, v, nothing)
    (w === nothing || _eq(w, v)) && return apply_function(:Derivative, Sym[fs, v])
    # renamed only to a symbol not already in f (y => x in ∂f(x, y)/∂y is ∂₂f(x, x))
    w.kind == SYMBOL && !has(fs, w) && return apply_function(:Derivative, Sym[_subs(fs, Dict(v => w)), w])
    apply_function(:Derivative, Sym[fs, v, w])
end

## calling

# One method handles every call form, so dispatch has no ambiguities to resolve:
#   ex()            -> the value of a constant expression as a Julia number
#                      (`Sym(2)() === 2`, `Sym(π)() === π`); ex itself if it has a
#                      free symbol (nothing to substitute). Generic code (e.g.
#                      GruntzLimit) reads numeric leaves this way, and treats a
#                      non-number as a variable. This must not throw: a throw costs
#                      ~40 μs (the backtrace), paid for every symbol leaf read.
#   ex(x => a, ...) -> substitution, returns a Sym
#   ex(a::Sym)      -> substitution into the only variable, returns a Sym
#   ex(a)           -> numeric evaluation at the only variable, returns what Julia
#                      arithmetic on `a` returns (Int, Float64, BigFloat, a dual number, ...);
#                      with parameters present, substitution instead (`(a*x^2)(3) == 9a`)
#   ex(; x = a, ...) -> values for variables and parameters by name: numeric evaluation
#                      when every one is given a non-symbolic value, else substitution.
#                      Names not in ex are ignored; not mixed with the other forms.
function (ex::Sym)(args...; kws...)
    isempty(kws) || (isempty(args) ? (return _call_named(ex, values(kws))) : throw(ArgumentError(
        "call an expression with keywords (`ex(; x = 1)`) or with pairs or a value, not both")))
    isempty(args) && return _constant_value(ex)
    all(a -> a isa Pair, args) && return subs(ex, args...)
    length(args) == 1 || throw(ArgumentError(
        "call an expression with one value (it has at most one free symbol) or with pairs `x => value`"))
    a = only(args)
    a isa Sym || _hasparameter(ex) ? _subs1(ex, Sym(a)) : evaluate(ex, a)
end

# ex(; x = 1, a = 2): the expression's variables and parameters matched by name
function _call_named(ex::Sym, kw::NamedTuple)
    leaves = Dict{Symbol,Sym}()
    for s in Iterators.flatten((free_symbols(ex), free_parameters(ex)))
        s.name in keys(kw) || continue
        haskey(leaves, s.name) && throw(ArgumentError(
            "$(s.name) names both a variable and a parameter of $ex; call it with pairs instead"))
        leaves[s.name] = s
    end
    nleaves = length(free_symbols(ex)) + length(free_parameters(ex))
    vals = [kw[n] for n in keys(leaves)]
    if length(leaves) == nleaves && !any(v -> v isa Sym, vals)
        nt = NamedTuple{Tuple(keys(leaves))}(Tuple(vals))
        T = isempty(vals) ? Int : mapreduce(typeof, promote_type, vals)
        return _ev(ex, _Named(nt), _liftfloat(T), Ref{Union{Nothing,Sym}}(nothing))
    end
    subs(ex, (s => kw[n] for (n, s) in leaves)...)
end

# values for named leaves, for _ev
struct _Named{NT<:NamedTuple}
    vals::NT
end
_namedval(a::_Named, ex::Sym) = getfield(a.vals, ex.name)

function _constant_value(ex::Sym)
    _hasfree(ex) && return ex
    evaluate(ex, 0)      # the argument is unused, and an Int keeps exact values exact
end

"""
    SymJ.unwrap_const(x)

The value of a constant expression as a Julia number, and anything else as it is: `ex()`
as a function, for `map` and other generic code (as `unwrap_const` in SymbolicUtils,
SymEngine and Giac). Exact values stay exact: `SymJ.unwrap_const(Sym(1)/2) === 1//2`,
`SymJ.unwrap_const(PI) === π`, `SymJ.unwrap_const(sqrt(Sym(2))) === sqrt(2)`; an expression
with a free symbol and a non-`Sym` argument are returned unchanged. Not exported. For
float values, see [`SymJ.N`](@ref), `float` and [`SymJ.evalf`](@ref).

```julia
map(SymJ.unwrap_const, [Sym(2), x + 1, Sym(3)/4])   # Any[2, x + 1, 3//4]
```
"""
unwrap_const(x) = x
unwrap_const(ex::Sym) = _constant_value(ex)

"""
    float(ex::Sym)

The value of a constant expression as a float, following Julia's `float`, whose type
follows its argument's: a `BigFloat` (at the current precision, as
[`SymJ.evalf`](@ref)`(ex, BigFloat)`) when the expression holds a big integer or rational
(`float(Sym(10)^400)`, `float(1/Sym(3)^50)`) or its value is past `Float64`'s range
(`float(exp(Sym(1000)))`), else a `Float64` as [`SymJ.N`](@ref) (`float(Sym(pi))`). Not real,
a complex of either. An expression with a free symbol is returned unchanged, so generic
code calling `float` works on it. For an array, `float(A)` is `float.(A)`, as Julia's
docstring has it (the element type follows the values: `float(Sym[1, 2])` is a
`Vector{Float64}`). `float(Sym)` is `Sym`. See the table of conversions under
[`SymJ.evalf`](@ref).
"""
function Base.float(ex::Sym)
    _hasfree(ex) && return ex
    _has_bignum(ex) && return evalf(ex, BigFloat)
    v = N(ex)
    # (past Float64's range: exp(1000) is Inf and exp(-1000) is 0 in Float64)
    if (!isfinite(v) && !_hasnonfinite(ex)) || (iszero(v) && ex.kind != NUMBER)
        w = try evalf(ex, BigFloat) catch err; err isa ArgumentError || rethrow(); v end
        (isfinite(w) && !iszero(w)) && return w
    end
    v
end
Base.float(::Type{Sym}) = Sym
# (Base's float(A) converts to the type of float(zero(eltype(A))), Float64 here, and
# failed on every Sym array; float's type follows the value, so broadcast instead)
Base.float(A::AbstractArray{Sym}) = float.(A)

# a big integer or rational among ex's numbers
_has_bignum(ex::Sym) = _has_node(ex, t -> t.num isa SymNumber && t.num.tag in (T_BIG, T_BIGFLOAT) ||
    (t.kind == ADD && any(c -> c.tag in (T_BIG, T_BIGFLOAT), t.coefs)))

# does ex have a free symbol? As _hassymbol, but the bound variable of an unevaluated
# definite integral (which has a numeric value, by quadrature) is not free:
# Integral(e^(-x²), (x, -∞, ∞)) is a constant
_hasfree(ex::Sym) = _hassymbol(ex) && (!_has_node(ex, _isdefint) || !isempty(free_symbols(ex)))

# does ex contain a symbol? (free_symbols without the allocation)
# does ex contain a variable or parameter (_hassymbol), or a parameter? Plain loops: these
# run before every numeric call of an expression.
_hassymbol(ex::Sym) = _hasleaf(ex, true)
_hasparameter(ex::Sym) = _hasleaf(ex, false)
function _hasleaf(ex::Sym, anynamed::Bool)
    (anynamed ? _isnamed(ex) : ex.kind == PARAMETER) && return true
    for a in ex.args
        _hasleaf(a, anynamed) && return true
    end
    for a in ex.exps
        _hasleaf(a, anynamed) && return true
    end
    false
end

function _subs1(ex::Sym, a::Sym)
    vars = free_symbols(ex)
    isempty(vars) && return ex
    length(vars) == 1 || _too_many_symbols(ex)
    subs(ex, only(vars) => a)
end

_too_many_symbols(ex) = throw(ArgumentError(
    "$ex has free symbols $(join(free_symbols(ex), ", ")); call it with pairs, e.g. ex(x => 1, y => 2)"))

## numeric evaluation with Julia arithmetic

"""
    SymJ.evaluate(ex, a)

Evaluate `ex`, which may have at most one free symbol, at `a` using Julia arithmetic on
`a`. This is what calling an expression on a non-symbolic value does: if `u = x^2` then
`u(3) === 9`, `u(3.0) === 9.0` and `u(1//2) === 1//4`. Because the arithmetic is generic,
`a` may be any number type (big floats, dual numbers, intervals, ...).

- Exact coefficients are used as Julia integers and rationals, so exact inputs give
  exact results where Julia arithmetic would (`(x/3)(3) == 1//1`).
- When `a` is a floating point type (real or complex), constants such as `1/3`,
  `sqrt(2)` and `π` are computed in that type, so `BigFloat` inputs keep their precision.
- Negative integer powers use `inv` (`(1/x)(2) === 0.5`), and a negative base with a
  fractional power gives the principal complex value (`sqrt(x)(-4) == 2im`).
- Functions need a Julia method (registered with `julia = ...`); user functions without
  one throw an `ArgumentError`.
"""
function evaluate(ex::Sym, a)
    var = Ref{Union{Nothing,Sym}}(nothing)
    _ev(ex, a, _liftfloat(typeof(a)), var)
end

_liftfloat(::Type{T}) where {T<:AbstractFloat} = T
_liftfloat(::Type{Complex{T}}) where {T<:AbstractFloat} = T
_liftfloat(::Type) = nothing

function _jlnum(n::SymNumber)
    n.tag == T_FLOAT && return n.f
    n.tag == T_SMALL && return n.d == 1 ? n.n : n.n // n.d
    n.tag == T_BIGFLOAT && return n.big::BigFloat
    r = n.big::Rational{BigInt}
    isone(denominator(r)) ? numerator(r) : r
end

_leaf(n::SymNumber, F) = F === nothing ? _jlnum(n) : convert(F, _jlnum(n))
_constant(c, F) = F === nothing ? c : convert(F, c)

# a function's argument without negative zeros (-0.0 + 0.0 is 0.0): a value on a branch cut
# does not depend on them, though -2i evaluates as (-2)(0 + 1i) = -0.0 - 2i (asinh(-2i) took
# the other side; review of SymPy #4004)
_pos0(v::Complex) = complex(real(v) + zero(real(v)), imag(v) + zero(imag(v)))
_pos0(v::AbstractFloat) = v + zero(v)
_pos0(v) = v

function _ev(ex::Sym, a, F, var)
    k = ex.kind
    k == NUMBER && return _leaf(ex.num, F)
    if k == SYMBOL
        a isa _Named && return _namedval(a, ex)
        if var[] === nothing
            var[] = ex
        elseif !_eq(var[]::Sym, ex)
            throw(ArgumentError("expression has more than one free symbol; call it with pairs, e.g. ex(x => 1, y => 2)"))
        end
        return a
    elseif k == PARAMETER
        a isa _Named && return _namedval(a, ex)
        throw(ArgumentError("cannot evaluate the parameter $ex numerically; substitute a value for it"))
    elseif k == CONSTANT
        ex.name === :pi && return _constant(π, F)
        ex.name === :E && return _constant(ℯ, F)
        throw(ArgumentError("no numeric value for constant $ex"))
    elseif k == ADD
        s = _leaf(ex.num, F)
        for i in eachindex(ex.args)
            t = _ev(ex.args[i], a, F, var)
            s += _isN1(ex.coefs[i]) ? t : _leaf(ex.coefs[i], F) * t
        end
        return s
    elseif k == MUL
        p = _leaf(ex.num, F)
        for i in eachindex(ex.args)
            p *= _evpow(ex.args[i], ex.exps[i], a, F, var)
        end
        return p
    elseif k == POW
        return _evpow(ex.args[1], ex.args[2], a, F, var)
    end
    # an unevaluated definite integral: by quadrature (in Float64)
    # (behind an inference barrier: the integrand is evaluated with a new NamedTuple type
    # for its variable, so inferring _ev through it, and through QuadGK, recursed on ever
    # new types; the first simplify on Julia 1.12 took more than 5 minutes, and CI's
    # precompile of the extensions more than an hour)
    if ex.name === :Integral && length(ex.args) == 4
        r = Base.inferencebarrier(_ev_integral)(ex, a, var, F)
        return F === nothing ? r : convert(r isa Real ? real(F) : Complex{real(F)}, r)
    end
    rule = get(FUNCTION_RULES, ex.name, nothing)
    (rule === nothing || rule.julia === nothing) &&
        throw(ArgumentError("$(ex.name) has no numeric method; register one with `register_function!`"))
    vs = map(x -> _intarg(x) ? _toint(x.num) : _pos0(_ev(x, a, F, var)), ex.args)
    ex.name in _HUGE_ARG_FNS && length(vs) == 1 && _huge_bigfloat(vs[1]) &&
        throw(HugeArgumentError(ex.name, vs[1]))
    # no numeric method for these argument types (polygamma of a complex order): an
    # ArgumentError, not a MethodError
    r = try
        _numcall(rule.julia, vs...)
    catch err
        (err isa MethodError && (err.f === rule.julia || (err.f isa Function && nameof(err.f) === ex.name))) || rethrow()
        throw(ArgumentError("$(ex.name) has no numeric value at $(join(ex.args, ", "))"))
    end
    # integer arguments (kept as Ints for orders, besselj(2, x)) in a BigFloat evaluation:
    # a Float64 result is computed again at the working precision, log(6) included (it
    # was log(6.0) widened, so a zero 6log2 + 6log3 - 6log6 had a sign; SymPy #20897)
    if F !== nothing && real(F) === BigFloat && r isa Union{Float64,ComplexF64} && any(v -> v isa Integer, vs)
        r2 = try rule.julia(map(v -> v isa Integer ? BigFloat(v) : v, vs)...) catch err
            err isa Union{MethodError,DomainError,ArgumentError} || rethrow()
            nothing
        end
        r2 isa Union{BigFloat,Complex{BigFloat}} && return r2
    end
    r
end

# sin of a BigFloat with millions of digits before the point: MPFR reduces it modulo 2π
# exactly, with as many digits of π, and that takes hours (SymPy #24279)
const _HUGE_ARG_FNS = (:sin, :cos, :tan, :cot, :sec, :csc, :sinpi, :cospi, :tanpi, :cis, :sincos)
const _HUGE_EXPONENT = 1 << 20                 # bits before the point
_huge_bigfloat(v) = v isa BigFloat ? (isfinite(v) && exponent(v) > _HUGE_EXPONENT) :
                    v isa Complex{BigFloat} ? (_huge_bigfloat(real(v)) || _huge_bigfloat(imag(v))) : false

"""
    HugeArgumentError

`N` of a periodic function (sin, cos, …) whose argument is a number with more than about
300 000 digits before the point: its value would need that many digits of the argument.
"""
struct HugeArgumentError <: Exception
    name::Symbol
    v::Any
end
Base.showerror(io::IO, e::HugeArgumentError) = print(io, "HugeArgumentError: ", e.name,
    " of a number about 2^", exponent(real(e.v)), ": its value needs that many bits of the argument, too many to compute")

# (called behind an inference barrier: inferred as sqrt(complex(::Real)), loading
# ForwardDiff invalidated _evpow and the evaluation code above it; a leaf, so the barrier
# costs nothing at precompile)
_sqrt_complex(v) = sqrt(complex(v))

function _evpow(b::Sym, e::Sym, a, F, var)
    b === E && return exp(_ev(e, a, F, var))      # exp(x) is stored as ℯ^x
    bv = _ev(b, a, F, var)
    if e.kind == NUMBER && isexact(e.num)
        if _isint(e.num)
            k = _toint(e.num)
            return k >= 0 ? bv^k : inv(bv)^(-k)
        end
        if e.num == SymNumber(1 // 2)
            return bv isa Real && bv < 0 ? Base.inferencebarrier(_sqrt_complex)(bv) : sqrt(bv)
        end
        ev = convert(F === nothing ? Float64 : F, _jlnum(e.num))
    else
        ev = _ev(e, a, F, var)
    end
    bv isa Real && ev isa Real && bv < 0 && !isinteger(ev) && return complex(bv)^ev
    bv^ev
end

## expansion

"""
    expand(ex)

Distribute products and positive integer powers over sums. Expressions that are
polynomials with numeric coefficients in their symbols are expanded through [`Poly`](@ref).
A power of a [`SymJ.RootOf`](@ref) from its polynomial's degree on is reduced by the
polynomial: with `r = SymJ.RootOf(x^5 - x - 1, x, 1)`, `expand(r^5)` is `r + 1`.
The result can be very large; [`SymJ.estimate_expand_size`](@ref) estimates its number of
terms first, without expanding.
"""
function expand(ex::Sym)::Sym
    r = _expand(ex)
    # powers of a RootOf from its degree on are reduced by its polynomial
    _has_fn(r, (:RootOf,)) ? _rootof_reduce(r) : r
end
function _expand(ex::Sym)::Sym
    if ex.kind == MUL || ex.kind == POW || ex.kind == ADD
        r = _expand_poly(ex)
        r === nothing || return r
    end
    _expand_generic(ex)
end

function _expand_poly(ex::Sym)
    gs = Set{Sym}()
    _numpoly_symbols!(gs, ex) || return nothing
    length(gs) > 16 && return nothing             # keep at least 4 bits per exponent
    g = sort!(collect(gs); lt = _lt)
    try
        return Sym(Poly{SymNumber}(ex, g))
    catch err
        err isa OverflowError || rethrow()
        return nothing                            # degree too large to pack
    end
end

# is ex a polynomial with numeric coefficients in its symbols? (collects the symbols)
function _numpoly_symbols!(gs::Set{Sym}, ex::Sym)
    k = ex.kind
    k == NUMBER && return true
    _isnamed(ex) && (push!(gs, ex); return true)
    k == ADD && return all(t -> _numpoly_symbols!(gs, t), ex.args)
    k == MUL && return all(i -> _nonneg_int(ex.exps[i]) && _numpoly_symbols!(gs, ex.args[i]), eachindex(ex.args))
    k == POW && return _nonneg_int(ex.args[2]) && _numpoly_symbols!(gs, ex.args[1])
    false
end

function _expand_generic(ex::Sym)::Sym
    k = ex.kind
    if k == ADD
        return _add_many(Iterators.flatten(((Sym(ex.num),),
            (_scale(_expand(ex.args[i]), ex.coefs[i]) for i in eachindex(ex.args)))))
    elseif k == MUL
        r = Sym(ex.num)
        for i in eachindex(ex.args)
            _check_deadline()
            r = _expand_mul(r, _expand(_mkpow(ex.args[i], ex.exps[i])))
        end
        return r
    elseif k == POW
        b, e = _expand(ex.args[1]), _expand(ex.args[2])
        if b.kind == ADD && e.kind == NUMBER && _isint(e.num)
            n = _toint(e.num)
            n > 0 && return _expand_pow(b, n)
            return pow(_expand_pow(b, -n), MINUS_ONE)
        end
        return pow(b, e)
    elseif k == FN
        return apply_function(ex.name, Sym[_expand(a) for a in ex.args])
    end
    ex
end
expand(x::Number) = Sym(x)

"""
    SymJ.expand_numer(ex)

`ex` expanded in its numerators only: products and positive integer powers are
distributed over sums as [`expand`](@ref) does, and each term of the result is kept over
the denominators as they are written (negative powers of sums are not multiplied out).
This is Mathematica's `Expand` and SymPy's `expand_numer`; `expand` also multiplies out
the denominators. A time limit set by [`SymJ.with_time_limit`](@ref) is checked as in
`expand`. Not exported.

```julia
@syms x a
SymJ.expand_numer((1 + x)^2 / (a + x)^2)   # 1/(a + x)^2 + 2*x/(a + x)^2 + x^2/(a + x)^2
expand((1 + x)^2 / (a + x)^2)              # 1/(a^2 + 2*a*x + x^2) + … (denominators expanded)
SymJ.expand_numer((1/x + 1) / (a + x))     # 1/(a + x) + 1/(x*(a + x))
```
"""
expand_numer(ex) = _expand_numer(Sym(ex))
expand_numer(x::Number) = Sym(x)
# each kept denominator (a negative power of a sum) hidden behind a fresh symbol, the rest
# expanded by expand, the denominators put back as they were
function _expand_numer(ex::Sym)::Sym
    reps = Dict{Sym,Sym}()
    used = Ref(ex)
    function hide(node)
        get!(reps, node) do
            k = 1
            while has(used[], Sym(Symbol("_den", k)))
                k += 1
            end
            w = Sym(Symbol("_den", k))
            used[] += w
            w
        end
    end
    h = _numer_hide(ex, hide)
    isempty(reps) && return expand(ex)
    subs(expand(h), (w => node for (node, w) in reps)...)
end
# b^p a denominator that expand_numer leaves as it is: a negative power of a sum
_numer_kept(b::Sym, p::Sym) = b.kind == ADD && p.kind == NUMBER && p.num < N0
function _numer_hide(t::Sym, hide)
    k = t.kind
    if k == POW
        b, p = t.args
        _numer_kept(b, p) && return hide(t)
        return pow(_numer_hide(b, hide), _numer_hide(p, hide))
    elseif k == MUL
        r = Sym(t.num)
        for (b, p) in zip(t.args, t.exps)
            r *= _numer_kept(b, p) ? hide(_mkpow(b, p)) : _numer_hide(b, hide)^_numer_hide(p, hide)
        end
        return r
    elseif k == ADD
        return _add_many(Iterators.flatten(((Sym(t.num),),
            (_scale(_numer_hide(t.args[i], hide), t.coefs[i]) for i in eachindex(t.args)))))
    elseif k == FN
        return apply_function(t.name, Sym[_numer_hide(a, hide) for a in t.args])
    end
    t
end

function _expand_mul(a::Sym, b::Sym)
    (a.kind == ADD || b.kind == ADD) || return mul(a, b)
    ta, ca = _termlist(a)
    tb, cb = _termlist(b)
    d = Dict{Sym,SymNumber}()
    sizehint!(d, length(ta) * length(tb))
    c = N0
    # (the time limit checked about every 256 products)
    step = max(1, 256 ÷ max(1, length(tb)))
    for i in eachindex(ta)
        i % step == 0 && _check_deadline()
        for j in eachindex(tb)
            c = _accum_sym!(d, c, mul(ta[i], tb[j]), ca[i] * cb[j])
        end
    end
    _add_from_dict(c, d)
end

# a sum as parallel vectors of keys and coefficients (constant term keyed by ONE)
function _termlist(x::Sym)
    if x.kind == ADD
        iszero(x.num) && return (x.args, x.coefs)
        return (_insert(x.args, 1, ONE), _insert(x.coefs, 1, x.num))
    end
    x.kind == NUMBER && return (Sym[ONE], SymNumber[x.num])
    c, t = _split_coef(x)
    (Sym[t], SymNumber[c])
end

# (t_1 + ... + t_k)^n by the multinomial theorem. Prefix products are shared down the
# recursion and powers of each term are tabulated, so each monomial costs about one `mul`.
function _expand_pow(b::Sym, n::Int)
    n == 1 && return b
    ts, cs = _termlist(b)
    k = length(ts)
    k == 1 && return _scale(pow(ts[1], Sym(n)), cs[1]^n)
    tpow = [Sym[pow(ts[i], Sym(a)) for a in 1:n] for i in 1:k]
    cpow = [SymNumber[cs[i]^a for a in 1:n] for i in 1:k]
    d = Dict{Sym,SymNumber}()
    sizehint!(d, binomial(n + k - 1, k - 1))
    c = _multinomial!(d, N0, tpow, cpow, 1, n, N1, ONE)
    _add_from_dict(c, d)
end

function _multinomial!(d, c, tpow, cpow, i, rem, coef, mono)
    if i == length(tpow) || rem == 0
        rem > 0 && (coef *= cpow[i][rem]; mono = mul(mono, tpow[i][rem]))
        return _accum_sym!(d, c, mono, coef)
    end
    i == length(tpow) - 1 && _check_deadline()          # (once per run of last-level terms)
    for a in 0:rem
        ca = a == 0 ? coef : coef * _binom(rem, a) * cpow[i][a]
        ma = a == 0 ? mono : mul(mono, tpow[i][a])
        c = _multinomial!(d, c, tpow, cpow, i + 1, rem - a, ca, ma)
    end
    c
end

_binom(n::Int, k::Int) = n <= 60 ? SymNumber(binomial(n, k)) : SymNumber(binomial(big(n), k))

## numeric evaluation

"""
    SymJ.N(ex)

Evaluate `ex` numerically as a `Float64` (or `ComplexF64` when the value is not real).
The value is checked in higher precision: where Float64 arithmetic loses it (terms that
cancel, `log` of a number within `1e-16` of 1), the precision is raised (to 2048 bits)
until two evaluations agree, and the result is that value rounded to `Float64`. For other
types and precisions, see [`SymJ.evalf`](@ref) and `float`; the table there lists the
conversions of a symbolic number to a Julia number.
"""
function N(ex::Sym)
    z = _checked_value(ex, _evalc(ex))
    if !isfinite(z)
        # an infinity: the real value when there is one (expinti(0) is -Inf, not the
        # complex -Inf + Inf*im; SymPy #17395)
        r = try
            _ev(ex, _Named(NamedTuple()), Float64, Ref{Union{Nothing,Sym}}(nothing))
        catch err
            err isa InterruptException && rethrow()
            nothing
        end
        r isa Real && return r
    end
    # a part far below Float64's resolution beside the other, left by the high-precision
    # check, dropped when the value is real (imaginary) by proof: exp(2πi - 1/10) was
    # 0.905 - 2e-77im (SymPy #7725)
    if isfinite(z) && !iszero(imag(z)) && !iszero(real(z))
        # (behind inference barriers: N is called everywhere, the assumptions machinery
        # behind _isreal_const made compiling the RischIntegrate extension take an hour)
        if abs(imag(z)) <= 1e-30 * abs(z) && Base.inferencebarrier(_isreal_const)(ex) === true
            return real(z)
        elseif abs(real(z)) <= 1e-30 * abs(z) && Base.inferencebarrier(_isreal_const)(Base.inferencebarrier(mul)(IM, ex)) === true
            return complex(0.0, imag(z))
        end
    end
    iszero(imag(z)) ? real(z) : z
end
N(x::Number) = x

"""
    SymJ.evalf(ex, T = Float64, prec = nothing)

The value of a constant expression as a `T` (a `Complex{T}` when it is not real), `T` a
float type. For `BigFloat`, `prec` bits (by default the current `precision(BigFloat)`):
the value is computed with more until two evaluations agree to `prec` bits, so digits
lost to cancellation are recovered, then rounded to `prec` bits. For `Float64` this is
[`SymJ.N`](@ref); other types (`Float32`) are `N` converted. An expression with a free symbol is
returned unchanged. Not exported.

The conversions of a symbolic number to a Julia number:

| call | gives | |
|:-----|:------|:--|
| `N(ex)` | `Float64` or `ComplexF64` | checked in higher precision |
| `float(ex)` | `Float64` or `BigFloat` (or their complex) | `BigFloat` when `ex` holds a big integer or rational or is past `Float64`'s range, as Julia's `float` |
| `SymJ.evalf(ex, T, prec)` | `T` or `Complex{T}` | `BigFloat` to `prec` bits |
| `ex()`, `SymJ.unwrap_const(ex)` | the exact Julia value | `Int`, `Rational`, `π`, …, a float where Julia's arithmetic gives one (`sqrt(2)`) |
| `T(ex)` (`Int`, `Rational`, `Float64`, `BigFloat`, …) | a `T` | an `InexactError` when the value is not a `T` |

Each returns an expression with a free symbol unchanged, except `T(ex)`, which throws.

```julia
SymJ.evalf(Sym(pi))                    # 3.141592653589793
SymJ.evalf(sqrt(Sym(2)), BigFloat, 200)   # √2 to 200 bits
SymJ.evalf(exp(Sym(1000)) - exp(Sym(1000)) + 1, BigFloat)   # 1.0, not lost to cancellation
SymJ.evalf(sqrt(Sym(-2)), Float32)     # 0.0f0 + 1.4142135f0im
```
"""
function evalf(ex::Sym, ::Type{T} = Float64, prec::Union{Nothing,Integer} = nothing) where {T<:AbstractFloat}
    _hasfree(ex) && return ex
    T === BigFloat && return _evalf_big(ex, prec === nothing ? precision(BigFloat) : Int(prec))
    prec === nothing || throw(ArgumentError("evalf: a precision is given for BigFloat only, not $T"))
    v = N(ex)
    T === Float64 && return v
    v isa Real ? T(v) : Complex{T}(v)
end
evalf(x::Number, ::Type{T} = Float64, prec::Union{Nothing,Integer} = nothing) where {T<:AbstractFloat} =
    evalf(Sym(x), T, prec)

# ex to p bits: evaluated with more, until two evaluations agree to p bits
function _evalf_big(ex::Sym, p::Int)
    p >= 2 || throw(ArgumentError("evalf: a precision of at least 2 bits, not $p"))
    # an unevaluated integral: once, by quadrature at p bits and a little more (a second
    # evaluation at twice the precision would cost more than it checks)
    if _hasfn(ex, :Integral)
        wi = _bigvalue(ex, p + 16)
        wi === nothing && throw(ArgumentError("evalf: $ex has no numeric value"))
        return setprecision(BigFloat, p) do
            r, i = BigFloat(real(wi)), BigFloat(imag(wi))
            iszero(i) ? r : complex(r, i)
        end
    end
    # (an exact number rounded once, as BigFloat(big(10)^400) is)
    ex.kind == NUMBER && !isfloat(ex.num) && return setprecision(() -> BigFloat(_rat(ex.num)), BigFloat, p)
    prev = nothing
    w = nothing
    for q in (p + 32, 2p + 64, 4p + 128, 8p + 256, 16p + 512)
        w = _bigvalue(ex, q)
        w === nothing && throw(ArgumentError("evalf: $ex has no numeric value"))
        isfinite(w) || break
        if prev !== nothing
            d = abs(w - prev)
            (iszero(d) || d <= big(2.0)^(-p - 1) * max(abs(w), abs(prev))) && break
        end
        prev = w
    end
    wf = w
    setprecision(BigFloat, p) do
        r, i = BigFloat(real(wf)), BigFloat(imag(wf))
        iszero(i) ? r : complex(r, i)
    end
end

# z (the Float64 value of ex) confirmed, or replaced, by evaluations in BigFloat at
# rising precision: two that agree to Float64 accuracy settle it. An expression that
# cannot be evaluated in BigFloat keeps z.
function _checked_value(ex::Sym, z::ComplexF64)
    (ex.kind == NUMBER || ex.kind == CONSTANT) && return z
    # (a quadrature's value is good to its tolerance, whatever the precision around it)
    _hasfn(ex, :Integral) && return z
    ps = (256, 512, 1024, 2048)
    if !isfinite(z)
        # (an infinity in ex itself: the value is that infinity, not an overflow; im*Inf
        # at 256 bits became Inf + Inf*im; SymPy #5412)
        _has_nonfinite(ex) && return z
        # an overflow or underflow on the way (1/log(1003/1000)^1000 is 1/0 in Float64,
        # then NaN; SymPy #27278): BigFloat's exponent range does not, and then precision
        w = _bigvalue(ex, 256)
        w === nothing && return z
        z = ComplexF64(w)
        isfinite(z) || return z
        ps = (512, 1024, 2048)
    end
    prev, tol = z, 1e-13                         # Float64 against 256 bits: a looser test
    for p in ps
        w = _bigvalue(ex, p)
        w === nothing && return z
        wf = ComplexF64(w)
        # two zeros settle nothing: a cancellation can be below each precision (1 - erf(15)
        # is 7.2e-100, 0 in Float64 and at 256 bits; SymPy #14637), so 0 is kept only
        # when every precision gives it
        iszero(wf) && (prev = wf; continue)
        (wf == prev || abs(wf - prev) <= tol * max(abs(wf), abs(prev))) && return wf
        prev, tol = wf, 8eps()
    end
    prev
end

function _bigvalue(ex::Sym, p::Int)
    setprecision(BigFloat, p) do
        for F in (BigFloat, Complex{BigFloat})
            try
                w = Complex{BigFloat}(_ev(ex, _Named(NamedTuple()), F, Ref{Union{Nothing,Sym}}(nothing)))
                isfinite(w) || (w = exp(_evlog(ex)))
                return w
            catch err
                err isa DomainError && F === BigFloat && continue
                # a power past BigFloat's range or its exponent past Int: through logs
                # (the Stirling ratio at n = 6.02·10²³; SymPy #11004)
                if err isa Union{InexactError,OverflowError} && ex.kind in (MUL, POW)
                    w = try exp(_evlog(ex)) catch; nothing end
                    w !== nothing && isfinite(w) && return w
                end
                # (ErrorException: SpecialFunctions' sinint and cosint are "not implemented
                # for BigFloat"; the Float64 value is kept, SymPy #14716)
                err isa Union{DomainError,MethodError,ArgumentError,InexactError,OverflowError,ErrorException} && return nothing
                rethrow()
            end
        end
        nothing
    end
end

# log of ex's value in Complex{BigFloat}, a product's factors summed: a product of a
# factor past MPFR's exponent range and one below it (32 bits on Windows, where
# (1/10^9)^(10^9) is 0 and its partner Inf) still has a value. A base is opened up
# only under an integer exponent, where any branch of its log gives the same power.
function _evlog(ex::Sym)
    C = Complex{BigFloat}
    if ex.kind == MUL
        s = log(C(_leaf(ex.num, BigFloat)))
        for i in eachindex(ex.args)
            s += _evlog_pow(ex.args[i], ex.exps[i])
        end
        return s
    elseif ex.kind == POW
        return _evlog_pow(ex.args[1], ex.args[2])
    end
    log(C(_ev(ex, _Named(NamedTuple()), C, Ref{Union{Nothing,Sym}}(nothing))))
end

function _evlog_pow(b::Sym, e::Sym)
    C = Complex{BigFloat}
    ev = C(_ev(e, _Named(NamedTuple()), C, Ref{Union{Nothing,Sym}}(nothing)))
    b === E && return ev
    e.kind == NUMBER && isexact(e.num) && _isint(e.num) && return ev * _evlog(b)
    ev * log(C(_ev(b, _Named(NamedTuple()), C, Ref{Union{Nothing,Sym}}(nothing))))
end

# a b for complex a, b with an exact zero part taken as zero times anything: ∞ i is
# (0 + ∞i), not (NaN + ∞i) from 0·∞ (N(im*Inf) was Inf + Inf*im; SymPy #5412)
function _cmulz(a::ComplexF64, b::ComplexF64)
    m(x, y) = (iszero(x) || iszero(y)) ? 0.0 : x * y
    complex(m(real(a), real(b)) - m(imag(a), imag(b)), m(real(a), imag(b)) + m(imag(a), real(b)))
end

function _evalc(ex::Sym)::ComplexF64
    k = ex.kind
    k == NUMBER && return Float64(ex.num)
    if k == CONSTANT
        ex.name === :pi && return π
        ex.name === :E && return ℯ
        throw(ArgumentError("no numeric value for constant $ex"))
    end
    _isnamed(ex) && throw(ArgumentError("cannot evaluate free symbol $ex numerically"))
    if k == ADD
        s = complex(Float64(ex.num))
        for i in eachindex(ex.args)
            s += _cmulz(complex(Float64(ex.coefs[i])), _evalc(ex.args[i]))
        end
        return s
    elseif k == MUL
        p = complex(Float64(ex.num))
        for i in eachindex(ex.args)
            p = _cmulz(p, _cpow(ex.args[i], ex.exps[i]))
        end
        return p
    elseif k == POW
        return _cpow(ex.args[1], ex.args[2])
    end
    ex.name === :piecewise && return _evalc_piecewise(ex)
    ex.name === :Derivative && length(ex.args) == 3 && return _evalc_derivative(ex)
    ex.name === :Integral && length(ex.args) == 4 &&
        return ComplexF64(Base.inferencebarrier(_ev_integral)(ex, _Named(NamedTuple()), Ref{Union{Nothing,Sym}}(nothing)))
    rule = get(FUNCTION_RULES, ex.name, nothing)
    (rule === nothing || rule.julia === nothing) && throw(ArgumentError("no numeric method for $(ex.name)"))
    # an exact integer argument stays an Int (an order, a kind: besselh(ν, 1, x))
    any(_intarg, ex.args) && return _fn_with_ints(rule.julia, ex.args)
    # (no negative zeros: -2i evaluated as (-2)(0 + 1i) is -0.0 - 2.0i, the other side of
    # asinh's cut; -0.0 + 0.0 is 0.0. The inverse functions' cuts: _numcall)
    vals = map(_pos0, map(_evalc, ex.args))
    # real arguments: call the real method (special functions often have no complex
    # one); fall back to complex for a value outside the real domain (log(-1.0))
    if all(v -> iszero(imag(v)), vals)
        try
            return rule.julia(map(real, vals)...)
        catch err
            err isa DomainError || rethrow()
        end
    end
    try
        _numcall(rule.julia, vals...)
    catch err
        (err isa MethodError && (err.f === rule.julia || (err.f isa Function && nameof(err.f) === ex.name))) || rethrow()
        throw(ArgumentError("$(ex.name) has no numeric value at $(join(ex.args, ", "))"))
    end
end

# An exact integer given directly to a function stays an Int when evaluated, as in
# Julia: besselj(2, x) passes 2, and some parameters must be integers (polygamma's
# order, besselh's kind).
_intarg(a::Sym) = a.kind == NUMBER && _isint(a.num) && isexact(a.num) && a.num.tag == T_SMALL

function _fn_with_ints(f, args)
    vals = Any[_intarg(a) ? _toint(a.num) : _evalc(a) for a in args]
    # atan(y, x) with a complex argument, which Julia has no method for: -i log((x + i y)/
    # √(x² + y²)), its value for real ones (atan(2, i) was a MethodError; SymPy #7747)
    if f === atan && length(vals) == 2 && any(v -> !(v isa Int) && !iszero(imag(v)), vals)
        y, x = map(v -> complex(float(v)), vals)
        return -im * log((x + im * y) / sqrt(x^2 + y^2))
    end
    if all(v -> v isa Int || iszero(imag(v)), vals)
        try
            return f(map(v -> v isa Int ? v : real(v), vals)...)
        catch err
            err isa DomainError || rethrow()
        end
    end
    try
        return _numcall(f, vals...)
    catch err
        err isa DomainError || rethrow()
    end
    # outside the real domain with the integers kept (log(-3)): complex values throughout
    _numcall(f, map(v -> v isa Int ? complex(float(v)) : v, vals)...)
end

# Derivative(f, v, a), f perhaps itself Derivative(…, v) k - 1 times: the k-th derivative
# at a by central differences in 256-bit arithmetic, step 2^-32, Richardson-extrapolated
# once (error far below Float64's); the derivative of ζ at 4 had no value (SymPy #11802)
function _evalc_derivative(ex::Sym)::ComplexF64
    f0, v, a = ex.args
    # (f and k bound once: a reassigned capture is boxed)
    f, k = let f = f0, k = 1
        while f.kind == FN && f.name === :Derivative && length(f.args) == 2 && _eq(f.args[2], v)
            f, k = f.args[1], k + 1
        end
        (f, k)
    end
    (_isnamed(v) && !_hassymbol(a) && k <= 8) || throw(ArgumentError("no numeric method for $ex"))
    _hasfn(f, :Derivative) && throw(ArgumentError("no numeric method for $ex"))
    setprecision(BigFloat, 256) do
        p = Complex{BigFloat}(Base.inferencebarrier(_ev)(a, _Named(NamedTuple()), Complex{BigFloat}, Ref{Union{Nothing,Sym}}(nothing)))
        # (the points exactly, as rationals: Sym(::BigFloat) would round them to Float64)
        ex_(r) = Sym(SymNumber(Rational{BigInt}(r)))
        pt(t) = iszero(imag(t)) ? ex_(real(t)) : ex_(real(t)) + IM * ex_(imag(t))
        # (a real point in real BigFloat: ζ, among others, has no complex BigFloat method)
        T = iszero(imag(p)) ? BigFloat : Complex{BigFloat}
        # (barriers: inferring subs and _ev at Complex{BigFloat} from here took 15 s of the
        # package's precompile)
        ev(g, F) = Complex{BigFloat}(Base.inferencebarrier(_ev)(g, _Named(NamedTuple()), F, Ref{Union{Nothing,Sym}}(nothing)))
        function val(t)
            g = Base.inferencebarrier(subs)(f, v => pt(t))::Sym
            T === BigFloat || return ev(g, T)
            try ev(g, BigFloat) catch err; err isa DomainError || rethrow(); ev(g, Complex{BigFloat}) end
        end
        D(h) = sum((-1)^j * binomial(k, j) * val(p + (k / 2 - j) * h) for j in 0:k) / h^k
        h = big(2.0)^-32
        ComplexF64((4D(h / 2) - D(h)) / 3)
    end
end

function _cpow(b::Sym, e::Sym)
    # (-1)^q, q rational: e^(iπq) exactly at the quarter points (i is 0 + 1im, not
    # 6e-17 + 1im, which with ∞ gave an infinite real part; SymPy #5412)
    b.kind == NUMBER && isexact(b.num) && _isN1(-b.num) && e.kind == NUMBER && isexact(e.num) &&
        return cispi(Float64(e.num))
    z = _evalc(b)
    # (an integer exponent past Int: as a float, Inf or 0 then; _toint raised
    # InexactError on 10²³; SymPy #11004)
    e.kind == NUMBER && _isint(e.num) && return abs(big(_numerator(e.num))) <= typemax(Int) ? z^_toint(e.num) : z^Float64(e.num)
    w = _evalc(e)
    iszero(imag(z)) && real(z) >= 0 && iszero(imag(w)) && return complex(real(z)^real(w))
    z^w
end

function Base.Float64(ex::Sym)
    v = N(ex)
    v isa Real || throw(InexactError(:Float64, Float64, ex))
    v
end

## terms and coefficients

# a term c x₁^p₁ ⋯ x_m^p_m with c free of the xs: (p, c), or nothing when the term
# involves an x otherwise (sin(x), (x + 1)^(1/2)); the powers may be any expressions free
# of the xs
function _monomial(t::Sym, xs::Vector{Sym})
    ps = Sym[ZERO for _ in xs]
    any(x -> has(t, x), xs) || return ps, t
    if t.kind == MUL
        c = Sym(t.num)
        for (b, p) in zip(t.args, t.exps)
            i = findfirst(x -> _eq(b, x), xs)
            if i !== nothing && !any(x -> has(p, x), xs)
                ps[i] += p
            elseif any(x -> has(b, x) || has(p, x), xs)
                return nothing
            else
                c *= b^p
            end
        end
        return ps, c
    end
    b, p = t.kind == POW ? (t.args[1], t.args[2]) : (t, ONE)
    i = findfirst(x -> _eq(b, x), xs)
    (i === nothing || any(x -> has(p, x), xs)) && return nothing
    ps[i] = p
    ps, ONE
end
_terms(e::Sym) = e.kind == ADD ? [Sym(c) * a for (c, a) in zip(e.coefs, e.args)] : [e]

# x^n given as the variable: (x, n)
function _coeff_var(x::Sym, n)
    x.kind == POW && (_isnamed(x.args[1]) || x.args[1].kind == FN) && return x.args[1], x.args[2] * n
    x, Sym(n)
end

"""
    SymJ.coeff(ex, x, n = 1)
    SymJ.coeff(ex, x^n)

The coefficient of `x^n` in `ex`, after expanding: the sum of the factors that multiply
`x^n` exactly in its terms, so `coeff(a*x^2 + b*x + c, x)` is `b` and `n = 0` gives the
terms free of `x`. Terms with `x` in some other way (`sin(x)`) are not counted. `x` may be
a symbol or a function call (`y(t)`), and `n` any power, `-1` or `1/2` too. Not exported.

```julia
@syms a b c x y
SymJ.coeff(a*x^2 + b*x + c, x, 2)           # a
SymJ.coeff((x + y)^3, x^2)                  # 3y
SymJ.coeff(a*x + sin(x) + b, x, 0)          # b
```
"""
function coeff(ex, x::Sym, n = 1)
    # a number (x^0 is 1) is no target: the constant term is coeff(ex, x, 0) (it was 0,
    # silently; SymPy #4411)
    x.kind == NUMBER && throw(ArgumentError("coeff: the target $x is a number; for the constant term give the variable, coeff(ex, x, 0)"))
    # a sum (x + 1), or a power whose exponent has its base's symbol (x^(1 + x)): the
    # coefficient of a fresh u put in its place (both were 0; SymPy #4934, #4917)
    # A power of something else (e^(-4ks), (x + 1)²) likewise: matched as a whole it was
    # never found inside a product, so its coefficient was 0 (SymPy #4167)
    if x.kind == ADD || (x.kind == POW && (any(s -> has(x.args[2], s), free_symbols(x.args[1])) ||
                                           !(_isnamed(x.args[1]) || x.args[1].kind == FN)))
        u = _fresh_dummy(Sym(ex) + x)
        return Base.inferencebarrier(coeff)(subs(Sym(ex), x => u), u, n)
    end
    # c·u (-x): the coefficient of u over c; another product (x*y) is no target (it was
    # 0, silently; SymPy #7072)
    if x.kind == MUL
        length(x.args) == 1 && !isone(x.num) && return Base.inferencebarrier(coeff)(ex, x.args[1]^x.exps[1], n) / Sym(x.num)
        throw(ArgumentError("coeff: the target $x is not a symbol, a function call or a power of one"))
    end
    v, p = _coeff_var(x, n)
    e = expand(Sym(ex))
    out = ZERO
    for t in _terms(e)
        m = _monomial(t, [v])
        m === nothing && continue
        _eq(expand(m[1][1] - p), ZERO) && (out += m[2])
    end
    e.kind == ADD && !iszero(e.num) && iszero(p) && (out += Sym(e.num))
    out
end

"""
    SymJ.gather(ex, x)
    SymJ.gather(ex, [x, y, ...])

`ex` expanded and its terms gathered by powers of `x` (by monomials in `x, y, ...` for
several): `a*x^2 + b*x^2 + a*x - b*x + c` as `(a + b)*x^2 + (a - b)*x + c`. Terms with `x`
in some other way (`sin(x)`) are left as they are. (SymPy's `collect`; Julia's `collect`
is another function.) Not exported.

```julia
@syms a b c x y
SymJ.gather(a*x^2 + b*x^2 + a*x - b*x + c, x)    # (a + b)*x^2 + (a - b)*x + c
SymJ.gather(x*y + a*x*y + x + b*y, [x, y])       # (a + 1)*x*y + x + b*y
```
"""
gather(ex, x::Sym) = gather(ex, [x])
function gather(ex, xs::AbstractVector)
    vs = Sym[Sym(x) for x in xs]
    all(v -> _isnamed(v) || v.kind == FN, vs) ||
        throw(ArgumentError("gather: $xs are not symbols or function calls"))
    e = expand(Sym(ex))
    groups = Dict{Vector{Sym},Sym}()
    order = Vector{Sym}[]
    rest = e.kind == ADD ? Sym(e.num) : ZERO
    for t in _terms(e)
        m = _monomial(t, vs)
        if m === nothing
            # a quotient with x in its denominator: numerator and denominator gathered
            # (1/(xy + x) as 1/((y + 1)x); SymPy #15394)
            n, d = numer_denom(t)
            if d.kind == ADD && any(v -> has(d, v), vs)
                t = gather(n, vs) / gather(d, vs)
            end
            rest += t
            continue
        end
        ps, c = m
        haskey(groups, ps) || push!(order, ps)
        groups[ps] = get(groups, ps, ZERO) + c
    end
    out = rest
    for ps in order
        out += groups[ps] * prod((v^p for (v, p) in zip(vs, ps)); init = ONE)
    end
    out
end

## Horner form

"""
    SymJ.horner(p, x)
    SymJ.horner(p, [x, y, ...])
    SymJ.horner(p)

The polynomial `p` in nested (Horner) form in `x`: `2x^3 - x + 5` as `(2x^2 - 1)x + 5`
(`((2x)x - 1)x + 5`, a run of zero coefficients as one power), so it evaluates with
the fewest multiplications. With several variables (all of `p`'s, in order, when none are
given), each coefficient is put in Horner form in the next ones. The coefficients may be
any expressions free of the variables. Julia's `evalpoly` evaluates numbers this way.
Not exported.

```julia
@syms x y
SymJ.horner(2x^3 - x + 5, x)                  # (2x^2 - 1)*x + 5
SymJ.horner(x^2*y + x*y^2 + x + 1)            # x*(x*y + y^2 + 1) + 1
```
"""
horner(p, x::Sym) = horner(p, [x])
horner(p) = horner(p, free_symbols(Sym(p)))
function horner(p, xs::AbstractVector)
    e = expand(Sym(p))
    isempty(xs) && return e
    x = Sym(first(xs))
    _isnamed(x) || throw(ArgumentError("horner: $x is not a symbol"))
    has(e, x) || return horner(e, xs[2:end])
    P = try Poly{Sym}(e, [x]) catch
        throw(ArgumentError("horner: $p is not a polynomial in $x"))
    end
    cs = Dict{Int,Sym}(ev[1] => c for (ev, c) in zip(exponent_vectors(P), coefficients(P)))
    n = maximum(keys(cs))
    h = horner(cs[n], xs[2:end])
    for i in (n - 1):-1:0
        c = get(cs, i, ZERO)
        h = h * x + (iszero(c) ? ZERO : horner(c, xs[2:end]))
    end
    h
end

## floats as rationals

"""
    rationalize(ex::Sym; tol = nothing)
    rationalize(T, ex::Sym; tol = nothing)

`ex` with each floating-point number in it replaced by a nearby rational
(`rationalize(T, f; tol)` from Julia, each float's own `eps` when `tol` is not given):
`rationalize(0.5x + 1.25)` is `x/2 + 5/4`. Exact numbers are left alone. The result has
only rationals, not recognized constants such as `√2` or `π`.
"""
Base.rationalize(ex::Sym; tol = nothing) = rationalize(Int, ex; tol)
Base.rationalize(::Type{T}, ex::Sym; tol = nothing) where {T<:Integer} = _rationalize(ex, T, tol)

_rationalize(e::Sym, T, tol) = _mapfloats(e) do f
    SymNumber(tol === nothing ? rationalize(T, f) : rationalize(T, f; tol))
end

# e with each finite float f (coefficients and exponents too) replaced by r(f)
function _mapfloats(r, e::Sym)
    n(x::SymNumber) = isfloat(x) && isfinite(Float64(x)) ? Sym(r(Float64(x))) : Sym(x)
    R(a::Sym) = _mapfloats(r, a)
    k = e.kind
    k == NUMBER && return n(e.num)
    isempty(e.args) && return e
    k == ADD && return n(e.num) + _add_many(n(c) * R(a) for (c, a) in zip(e.coefs, e.args))
    k == MUL && return n(e.num) * prod((R(b)^R(p) for (b, p) in zip(e.args, e.exps)); init = ONE)
    k == POW && return R(e.args[1])^R(e.args[2])
    _rebuild_node(e, Sym[R(a) for a in e.args])
end

## convenience constructors

"""
    @syms x y f()
    @syms xs[1:10] A[0:2, 0:2] fs[1:3]()

Create symbols (and, with `f()`, a [`SymFunction`](@ref)) and bind them to the names.
`xs[r₁, r₂, …]`, with ranges (evaluated where the macro is called, so `xs[1:n]` works),
binds an array of symbols named by their indices: `@syms xs[0:3]` gives the vector
`[xs₀, xs₁, xs₂, xs₃]` (indexed from 1 as usual; the offset is in the names), and
`A[1:2, 1:2]` a matrix of `A₁_₁, A₁_₂, …`. `fs[1:3]()` gives functions. The names may
also be separated by commas, `@syms x, y`.
"""
macro syms(xs...)
    # commas: a single tuple of declarations
    length(xs) == 1 && xs[1] isa Expr && xs[1].head === :tuple && (xs = Tuple(xs[1].args))
    ex = Expr(:block)
    names = Symbol[]
    for x in xs
        if x isa Symbol
            push!(ex.args, :($(esc(x)) = Sym($(QuoteNode(x)))))
            push!(names, x)
        elseif x isa Expr && x.head === :call && length(x.args) == 1 && x.args[1] isa Symbol
            f = x.args[1]
            push!(ex.args, :($(esc(f)) = SymFunction($(QuoteNode(f)))))
            push!(names, f)
        elseif x isa Expr && x.head === :ref && x.args[1] isa Symbol && length(x.args) >= 2
            push!(ex.args, _syms_array(x, false))
            push!(names, x.args[1])
        elseif x isa Expr && x.head === :call && length(x.args) == 1 && x.args[1] isa Expr &&
               x.args[1].head === :ref && x.args[1].args[1] isa Symbol && length(x.args[1].args) >= 2
            push!(ex.args, _syms_array(x.args[1], true))
            push!(names, x.args[1].args[1])
        else
            throw(ArgumentError("@syms: unsupported argument $x (use x, f(), xs[1:n] or fs[1:n]())"))
        end
    end
    push!(ex.args, Expr(:tuple, map(esc, names)...))
    ex
end

# xs[r...] (fs[r...]()): the array built at run time from the ranges
_syms_array(x::Expr, fn::Bool) =
    :($(esc(x.args[1])) = $(_symarray)($(QuoteNode(x.args[1])), ($(map(esc, x.args[2:end])...),), $fn))

const _SUBSCRIPTS = Dict{Char,Char}('-' => '₋', '0' => '₀', '1' => '₁', '2' => '₂', '3' => '₃', '4' => '₄',
                                    '5' => '₅', '6' => '₆', '7' => '₇', '8' => '₈', '9' => '₉')
_subscript(i::Integer) = join(_SUBSCRIPTS[c] for c in string(i))

function _symarray(base::Symbol, ranges::Tuple, fn::Bool)
    all(r -> r isa AbstractRange{<:Integer}, ranges) ||
        throw(ArgumentError("@syms: $base[...] takes integer ranges, such as $base[1:5]"))
    map(Iterators.product(ranges...)) do ind
        name = Symbol(base, join(map(_subscript, ind), "_"))
        fn ? SymFunction(name) : Sym(name)
    end
end

# (internal, not exported: parameters are hidden until the name question is settled)
#     @parameters a b
#
# Create symbolic parameters (see [`parameter`](@ref)) and bind them to the names.
macro parameters(xs...)
    all(x -> x isa Symbol, xs) || throw(ArgumentError("@parameters: names only"))
    ex = Expr(:block)
    for x in xs
        push!(ex.args, :($(esc(x)) = parameter($(QuoteNode(x)))))
    end
    push!(ex.args, Expr(:tuple, map(esc, xs)...))
    ex
end
