# Factorization into irreducibles over the integers (equivalently, the rationals).
#
# After the squarefree decomposition, each squarefree primitive factor is split:
#
# Univariate: Zassenhaus.
#   1. a small prime p keeping f squarefree mod p (of a few candidates, the one with
#      fewest modular factors, which keeps recombination cheap);
#   2. factor mod p: distinct-degree factorization, then Cantor–Zassenhaus for the
#      equal-degree parts;
#   3. Hensel lifting of the modular factors to p^k beyond twice lc(f) times the
#      Landau–Mignotte bound on factor coefficients;
#   4. recombination: subsets of the lifted factors, smallest first, each candidate
#      lc(f)·Π mod p^k (symmetric) tested by exact division.
#
# Multivariate: Kronecker substitution x_i -> t^(w_i), mixed-radix weights above each
# variable's degree. It is a ring map, injective on the monomials of every possible
# factor, so the factors of f are the decoded products of subsets of the univariate
# factors of its image, again tested by exact division. Correct, but the image has
# degree ~ Π (deg_i + 1), so it suits small multivariate inputs; Wang's EEZ algorithm
# (evaluation and multivariate Hensel lifting) is the fast method.

"""
    factor(p::Poly; gcd_method = :auto) -> (unit, [f₁ => m₁, f₂ => m₂, ...])
    factor(ex::Sym; gcd_method = :auto, assume = nothing, extension = nothing)

Factorization into irreducibles over the rationals: `p == unit * Π fᵢ^mᵢ` with each
`fᵢ` irreducible, primitive, of positive leading coefficient. Factors are sorted by
multiplicity, then degree. Coefficients must be exact.

For an expression the result is the factored expression; rational expressions are
reduced with [`cancel`](@ref) and their numerator and denominator factored, and, as
in `cancel`, function applications and non-integer powers are treated as variables:

```julia
factor(x^4 - 1)                 # (x - 1)*(x + 1)*(x^2 + 1)
factor(x^2*y^2 - 1)             # (x*y - 1)*(x*y + 1)
```

`gcd_method` (`:auto`, `:dense` or `:zippel`; see [`gcd`](@ref)) chooses the method for the gcds of the
squarefree decomposition and, for expressions, of `cancel`.

With `assume` (facts, as for [`solve`](@ref)), a radical of a product is split into
radicals of its factors where the facts make that valid: real factors, no two of which
can be negative together. Common radical factors then come out:

```julia
factor(sqrt(1 - x^2) + sqrt(1 - x); assume = (x ∈ ℝ,))    # sqrt(1 - x)*(sqrt(x + 1) + 1)
```

Without facts symbols are complex, and `√(ab) = √a √b` can fail (x = 2 + i above).

The facts say which values the symbols take, not which numbers the factors may use:
factoring stays over the rationals, so `factor(x^2 + 1; assume = (x ∈ ℂ,))` is
`x^2 + 1`. The numbers the factors may use are chosen with `extension`: `im`, or a
root of a rational number (`sqrt(Sym(2))`, `Sym(2)^(1//3)`, `Sym(-1)^(1//4)`), or a root
of a polynomial ([`SymJ.RootOf`](@ref)), factors over the rationals with that number
added. A tuple or a vector of such numbers, `extension = (sqrt(Sym(2)), im)`, factors
over the field with all of them. The extension is always asked for: without it the
factoring is over the rationals, and `i` or a root among the coefficients of `ex` is a
symbol of its own, so `factor(x^2 + 2im*x - 1)` is unchanged.

```julia
factor(x^2 + 1; extension = im)             # (x + im)*(x - im)
factor(x^2 + y^2; extension = im)           # (x - im*y)*(x + im*y)
factor(x^4 + 1; extension = sqrt(Sym(2)))   # (x^2 + sqrt(2)*x + 1)*(x^2 - sqrt(2)*x + 1)
factor(x^2 + 2im*x - 1; extension = im)     # (x + im)^2
factor(x^2 - 2; extension = im)             # x^2 - 2: √2 is not in ℚ(i)
factor(x^3 - 2; extension = Sym(2)^(1//3))  # (x - 2^(1/3))*(x^2 + 2^(1/3)*x + 2^(2/3))
factor(x^4 + 1; extension = Sym(-1)^(1//4)) # four linear factors
factor(x^4 - 10x^2 + 1; extension = (sqrt(Sym(2)), sqrt(Sym(3))))
                                            # (x + sqrt(2) + sqrt(3))*(x + sqrt(2) - sqrt(3))*…
```

For all the roots in ℂ use [`solve`](@ref).

`factor` is Primes.jl's function, so loading both packages leaves one `factor`: for a
Julia integer it is Primes' prime factorization (`factor(12)` is `2^2 * 3`), while an
integer in an expression is already factored (`factor(Sym(12))` is `12`). For the prime
factorization of a `Sym` integer use [`SymJ.factorint`](@ref).

Multivariate inputs are factored through Kronecker substitution, whose cost grows
with the product of the degrees in each variable; very large inputs throw an
`ArgumentError` rather than run for a long time.
"""
factor(p::Poly{SymNumber}; gcd_method::Symbol = :auto) = _with_widening(_factor_poly, p; gcd_method)
function _factor_poly(p::Poly{SymNumber}; gcd_method::Symbol = :auto)
    unit, sqf = _factor_squarefree_poly(p; gcd_method)
    out = Pair{Poly{SymNumber},Int}[]
    for (q, m) in sqf, g in _factor_sqfree(q)
        push!(out, g => m)
    end
    # (the keys computed once: `sort!(out; by)` printed each factor at every comparison,
    # a third of the time of factor(x^12 - 1))
    keys = [(m, degree(q), string(Sym(q))) for (q, m) in out]
    unit, out[sortperm(keys)]
end

function factor(ex::Sym; gcd_method::Symbol = :auto, assume = nothing, extension = nothing)::Sym
    if assume !== nothing
        A = something(_assumptions(assume), Assumptions())
        ex = _split_radicals(_refine(ex, A), A; gcd_method)
    end
    # over ℚ(α) when asked; else over the rationals, a root or i among the coefficients
    # as a symbol of its own
    exts = _extension_list(extension)
    exts === nothing || return _with_widening(_factor_ext, ex, exts; gcd_method)
    _with_widening(_factor_sym, ex; gcd_method)
end

# u^r (r a non-integer rational) with u a product, factored first, as Π fᵢ^r where valid
# under A: the fᵢ real, and no two negative together (a nonnegative one, or a nonnegative
# sum: 1 - x and 1 + x for real x), so at most one contributes an argument π
# (factor(√(1 - x²) + √(1 - x)) with x real; SymPy #5149)
function _split_radicals(e::Sym, A; gcd_method::Symbol = :auto)
    _replace_walk(e) do t
        t.kind == POW || return nothing
        b, r = t.args
        (r.kind == NUMBER && isexact(r.num) && !_isint(r.num) && _hassymbol(b)) || return nothing
        fb = _factor_sym(b; gcd_method)
        fb.kind == MUL || return nothing
        fs = Sym[fb.args[i]^fb.exps[i] for i in eachindex(fb.args)]
        c = fb.num
        c < N0 && (fs[1] = expand(-fs[1]); c = -c)          # (-(x - 1)(x + 1): 1 - x)
        all(f -> _isreal(f, A) === true, fs) || return nothing
        length(fs) <= 4 || return nothing
        nn(f) = _holds(Relation(:ge, f, ZERO), A) === true
        ok(gs) = all(nn(gs[i]) || nn(gs[j]) || nn(expand(gs[i] + gs[j])) for i in eachindex(gs) for j in (i + 1):length(gs))
        # (the signs of an even number of factors may be changed: (-x - 1)(x - 1) as
        # (x + 1)(1 - x))
        for mask in 0:(2^length(fs) - 1)
            iseven(count_ones(mask)) || continue
            gs = [isodd(mask >> (i - 1)) ? expand(-f) : f for (i, f) in enumerate(fs)]
            ok(gs) && return Sym(c)^r * prod(g^r for g in gs)
        end
        nothing
    end
end
function _factor_sym(ex::Sym; gcd_method::Symbol = :auto)::Sym
    iszero(ex) && return ZERO                      # (an error, as the zero polynomial; SymPy #11151)
    # exponentials e^(c u), several rational c for one u: a polynomial in t = e^(u/q), q
    # the denominators' lcm, factored (y² - y e^(x/7) - y e^(x/2) + e^(9x/14) is
    # (y - e^(x/7))(y - e^(x/2)); SymPy #21511)
    r = _FACTOR_EXPS[] ? _factor_exp_powers(ex; gcd_method) : nothing
    r === nothing || return r
    n, d = numer_denom(_cancel(ex; gcd_method))
    # (a sum that cancels to 0 only once its exponentials are written as powers of one,
    # e^x/(1 + e^x) - 1/(1 + e^-x); SymPy #5153)
    iszero(n) && return ZERO
    atoms = Set{Sym}()
    (_poly_atoms!(atoms, n) && _poly_atoms!(atoms, d)) || return ex
    gs = sort!(collect(atoms); lt = _lt)
    num, den = _factor_poly(Poly{SymNumber}(n, gs); gcd_method), _factor_poly(Poly{SymNumber}(d, gs); gcd_method)
    # the units combined into one coefficient of the whole product (6*(2n + 1)*.../36
    # would distribute 6 into 2n + 1); a sign still goes into the first factor, x - a
    # rather than -(a - x)
    c = num[1] / den[1]
    r = Sym(abs(c)) * (_sqf_sym(c < N0 ? NM1 : N1, num[2]) / _sqf_sym(N1, den[2]))
    # a constant atom among the generators (e from exp(-10)): the factors free of the
    # symbols are a constant, one factor expanded (x*(1 - exp(-10)), not cyclotomic
    # polynomials in e over e^10; SymPy #24998)
    if any(g -> !_hassymbol(g), gs) && r.kind == MUL
        fs = collect(zip(r.args, r.exps))
        k = [i for i in eachindex(fs) if !_hassymbol(fs[i][1])]
        if length(k) >= 2 || (length(k) == 1 && fs[k[1]][1].kind == ADD && !_eq(fs[k[1]][2], ONE))
            cst = expand(prod((fs[i][1]^fs[i][2] for i in k); init = ONE))
            rest = prod((fs[i][1]^fs[i][2] for i in eachindex(fs) if !(i in k)); init = ONE)
            r = Sym(r.num) * cst * rest
        end
    end
    r
end
# a number other than a Julia integer (whose `factor` is Primes', the prime
# factorization; see `SymJ.factorint`) is its own factorization
factor(x::Number; gcd_method::Symbol = :auto, extension = nothing) = Sym(x)

# (off for simplify's factoring candidate: C₁eˣ + C₂e²ˣ is no simpler as (C₁ + C₂eˣ)eˣ)
const _FACTOR_EXPS = ScopedValue(true)
# the exponent w of e as c u, c a rational number: the coefficient of a product, the
# content of a sum (2d*x + 2c is 2(d*x + c)), with the sign that makes the first term's
# coefficient positive (so -c - d*x and c + d*x share u = c + d*x)
function _exp_split(w::Sym)
    w.kind == MUL && isexact(w.num) && return (w.num, w / Sym(w.num))
    if w.kind == ADD && all(isexact, w.coefs) && isexact(w.num)
        cs = SymNumber[c for c in w.coefs]
        iszero(w.num) || push!(cs, w.num)
        g = SymNumber(reduce(gcd, (big(_numerator(c)) for c in cs)) // reduce(lcm, (big(_denominator(c)) for c in cs)))
        w.coefs[1] < N0 && (g = -g)
        _eq(Sym(g), ONE) && return (N1, w)
        return (g, expand(w / Sym(g)))
    end
    (N1, w)
end
function _factor_exp_powers(ex::Sym; gcd_method::Symbol = :auto)
    # a power base^w with base e, or an integer > 1 as p^k (its smallest root: 4^x is
    # 2^(2x), so 4^x - 2^x - 2 = (2^x - 2)(2^x + 1); SymPy #19776): (p, c, u) with the
    # exponent k w = c u, or nothing
    function key(b::Sym, w::Sym)
        _hassymbol(w) || return nothing
        if b === E
            c, u = _exp_split(w)
            return (E, c, u)
        end
        if !(b.kind == NUMBER && isexact(b.num) && _isint(b.num) && b.num > N1)
            # any other base (a symbol f, a rational number), keyed by itself: with
            # t = b^(u/q), b^(c u) = t^(c q) for c q an integer, as (b^(u/q))^n = b^(n u/q)
            (b.kind == NUMBER && !isexact(b.num)) && return nothing
            c, u = _exp_split(w)
            return (b, c, u)
        end
        p, k = _int_root_power(BigInt(_numerator(b.num)))
        c, u = _exp_split(expand(k * w))
        (Sym(p), c, u)
    end
    groups = Dict{Tuple{Sym,Sym},Vector{SymNumber}}()
    note(b, w) = (r = key(b, w); r === nothing || push!(get!(groups, (r[1], r[3]), SymNumber[]), r[2]); nothing)
    _replace_walk(ex) do t
        if t.kind == POW
            note(t.args[1], t.args[2])
        elseif t.kind == MUL
            for (b, q) in zip(t.args, t.exps)
                note(b, q)
            end
        end
        nothing
    end
    # (or one c with a numerator of 2 or more: e^(2x) - 1 = (e^x - 1)(e^x + 1))
    gs = [g for (g, cs) in groups if length(unique(cs)) >= 2 || abs(_numerator(only(unique(cs)))) >= 2]
    # no polynomial of a degree past 1000 in the generator: e^(-18000000x) as t^18000000
    # ran for minutes (SymPy #14300)
    deg(cs) = (q = reduce(lcm, (_denominator(c) for c in cs); init = big(1)); maximum(abs(_numerator(c)) * (q ÷ _denominator(c)) for c in cs))
    any(g -> deg(groups[g]) > 1000, gs) && return nothing
    isempty(gs) && return nothing
    reps = Dict{Tuple{Sym,Sym},Tuple{Sym,BigInt}}()
    used = ex
    for g in sort!(gs; by = g -> (string(g[1]), string(g[2])))
        q = reduce(lcm, (_denominator(c) for c in groups[g]); init = big(1))
        # (a name ordered after the others: the factors led by them, y - e^(x/7))
        k = 1
        while has(used, Sym(Symbol("ω_e", k)))
            k += 1
        end
        t = Sym(Symbol("ω_e", k))
        used += t
        reps[g] = (t, q)
    end
    function sw(b, w)
        r = key(b, w)
        r === nothing && return nothing
        haskey(reps, (r[1], r[3])) || return nothing
        t, q = reps[(r[1], r[3])]
        t^Sym(r[2] * SymNumber(q))
    end
    h = _replace_walk(ex) do t
        if t.kind == POW
            return sw(t.args[1], t.args[2])
        elseif t.kind == MUL
            changed = false
            fs = Sym[]
            for (b, q) in zip(t.args, t.exps)
                v = sw(b, q)
                v === nothing || (changed = true)
                push!(fs, v === nothing ? b^q : v)
            end
            return changed ? Sym(t.num) * prod(fs) : nothing
        end
        nothing
    end
    # (one not replaced: a power of the same generator left)
    left = Ref(false)
    _replace_walk(h) do t
        t.kind == POW && (r = key(t.args[1], t.args[2]); r !== nothing && haskey(reps, (r[1], r[3])) && (left[] = true))
        nothing
    end
    left[] && return nothing
    f = _factor_sym(h; gcd_method)
    _eq(f, h) && return nothing
    subs(f, [t => (p === E ? exp(u / Sym(q)) : p^(u / Sym(q))) for ((p, u), (t, q)) in reps]...)
end
# n = p^k with k as large as possible: (p, k)
function _int_root_power(n::BigInt)
    for k in (ndigits(n; base = 2) - 1):-1:2
        r = round(BigInt, BigFloat(n)^(1 / BigFloat(k)))
        for s in (r - 1, r, r + 1)
            s > 1 && s^k == n && return (s, k)
        end
    end
    (n, 1)
end

# irreducible factors of a squarefree, primitive, positive polynomial
function _factor_sqfree(q::Poly{SymNumber})
    act = [i for i in eachindex(q.gens) if _deg_in_all(q, i) > 0]
    isempty(act) && return Poly{SymNumber}[]
    total = degree(q)
    total == 1 && return [q]
    length(act) == 1 && return _factor_univariate(q, only(act))
    try
        return _factor_eez(q, act)
    catch err
        err isa OverflowError || rethrow()       # packed exponents of L^(r-1) q
        return _factor_kronecker(q, act)
    end
end

_deg_in_all(p::Poly, i::Int) = maximum((_exponent(m, p.layout, length(p.gens), i) for m in p.monos); init = 0)

## univariate

function _factor_univariate(q::Poly{SymNumber}, i::Int)
    n = length(q.gens)
    f = zeros(BigInt, _deg_in_all(q, i) + 1)
    for (m, c) in zip(q.monos, q.coefs)
        f[_exponent(m, q.layout, n, i) + 1] = big(_numerator(c))
    end
    s = _shift(q.layout, n, i)
    map(_zassenhaus(f)) do g
        M = eltype(q.monos)
        monos = M[M(e - 1) << s for e in length(g):-1:1 if !iszero(g[e])]
        coefs = SymNumber[SymNumber(g[e]) for e in length(g):-1:1 if !iszero(g[e])]
        _positive(Poly{SymNumber}(q.gens, q.layout, monos, coefs))
    end
end

# irreducible factors (primitive, positive leading coefficient) of a squarefree
# primitive f ∈ Z[x], given as coefficients low to high
function _zassenhaus(f::Vector{BigInt})
    n = length(f) - 1
    n <= 1 && return [f]
    p, modfacs = _choose_prime(f)
    length(modfacs) == 1 && return [f]
    if length(modfacs) >= _VANHOEIJ_MIN_FACTORS          # many modular factors: lattices
        fs = _vanhoeij(f, modfacs, p)
        fs === nothing || return fs
    end
    # p^k > 2 |lc| B, with B = 2^n ‖f‖₂ bounding the coefficients of any factor
    B = big(2)^n * (isqrt(sum(c -> c^2, f)) + 1)
    bound = 2 * abs(f[end]) * B
    k, pk = 1, big(p)
    while pk <= bound
        k += 1
        pk *= p
    end
    T = _lift_type(pk, n)
    m = T(pk)
    _recombine(f, _hensel_lift(_zmod(f, m), modfacs, p, k), m)
end

# The integer type for Hensel lifting and recombination mod M, for f of degree n: Int or
# Int128 when no product can overflow (coefficients below 2M, the leading one of h in
# _hensel2 before it is reduced; sums of at most n + 1 products in _zmul), else BigInt.
# (van Hoeij's precision is often just past 64 bits: BigInts that small spent most of
# their time being allocated)
function _lift_type(M::Integer, n::Int)
    M <= isqrt(typemax(Int) ÷ (4 * (n + 1))) && return Int
    M <= isqrt(typemax(Int128) ÷ (4 * (n + 1))) && return Int128
    BigInt
end

const _FACTOR_PRIMES = filter(_isprime32, 3:2:3000)

# a prime with lc(f) ≢ 0 and f squarefree mod p; of the first few, the one giving the
# fewest modular factors. Returns p and the monic modular factors.
function _choose_prime(f::Vector{BigInt})
    best = nothing
    tried = 0
    for p in _FACTOR_PRIMES
        _check_deadline()
        mod(f[end], p) == 0 && continue
        fp = _umonic(_utrim!(Int[mod(c, p) for c in f]), p)
        _udeg(_ugcd(fp, _uderiv(fp, p), p)) == 0 || continue
        dd = _ddf(fp, p)
        nf = sum(_udeg(g) ÷ d for (g, d) in dd)
        if best === nothing || nf < best[1]
            best = (nf, p, fp, dd)
        end
        tried += 1
        (nf == 1 || tried >= 5) && break
    end
    best === nothing && error("no suitable prime for factoring")
    _, p, fp, dd = best
    facs = Vector{Int}[]
    for (g, d) in dd
        append!(facs, _edf(g, d, p))
    end
    p, facs
end

## arithmetic in Z_p[x] beyond modgcd.jl

_uderiv(a::Vector{Int}, p::Int) = _utrim!(Int[mod((i - 1) * a[i], p) for i in 2:length(a)])

function _usub(a::Vector{Int}, b::Vector{Int}, p::Int)
    r = zeros(Int, max(length(a), length(b)))
    for i in eachindex(a)
        r[i] = a[i]
    end
    for i in eachindex(b)
        r[i] = _submod(r[i], b[i], p)
    end
    _utrim!(r)
end

_umulmod(a::Vector{Int}, b::Vector{Int}, m::Vector{Int}, p::Int) = _udivrem(_umul(a, b, p), m, p)[2]

function _upowmod(a::Vector{Int}, e::Integer, m::Vector{Int}, p::Int)
    r, b = Int[1], _udivrem(a, m, p)[2]
    while e > 0
        _check_deadline()
        isodd(e) && (r = _umulmod(r, b, m, p))
        e >>= 1
        e > 0 && (b = _umulmod(b, b, m, p))
    end
    r
end

# extended Euclid: (g, s, t) with s*a + t*b = g monic
function _uxgcd(a::Vector{Int}, b::Vector{Int}, p::Int)
    r0, r1 = a, b
    s0, s1 = Int[1], Int[]
    t0, t1 = Int[], Int[1]
    while !isempty(r1)
        q, r = _udivrem(r0, r1, p)
        r0, r1 = r1, r
        s0, s1 = s1, _usub(s0, _umul(q, s1, p), p)
        t0, t1 = t1, _usub(t0, _umul(q, t1, p), p)
    end
    c = invmod(r0[end], p)
    _uscale(r0, c, p), _uscale(s0, c, p), _uscale(t0, c, p)
end

# distinct-degree factorization of a monic squarefree f: [(g, d)], g the product of
# the irreducible factors of degree d
function _ddf(f::Vector{Int}, p::Int)
    out = Tuple{Vector{Int},Int}[]
    w = Int[0, 1]                         # x
    d = 0
    while 2 * (d + 1) <= _udeg(f)
        _check_deadline()
        d += 1
        w = _upowmod(w, p, f, p)
        g = _ugcd(_usub(w, Int[0, 1], p), f, p)
        if _udeg(g) > 0
            push!(out, (g, d))
            f = _udivrem(f, g, p)[1]
            w = _udivrem(w, f, p)[2]
        end
    end
    _udeg(f) > 0 && push!(out, (f, _udeg(f)))
    out
end

# a small deterministic generator for the random choices of Cantor–Zassenhaus
mutable struct _XorShift
    s::UInt64
end
function _next!(r::_XorShift)
    x = r.s
    x ⊻= x << 13; x ⊻= x >> 7; x ⊻= x << 17
    r.s = x
end

# equal-degree factorization (p odd): the monic irreducible factors of degree d of g
function _edf(g::Vector{Int}, d::Int, p::Int, rng = _XorShift(0x9e3779b97f4a7c15))
    _udeg(g) == d && return [g]
    # (an Int when p^d fits: a BigInt exponent made each squaring step a BigInt shift)
    e = d * log2(p) < 62 ? (p^d - 1) ÷ 2 : (big(p)^d - 1) ÷ 2
    while true
        _check_deadline()
        a = _utrim!(Int[Int(_next!(rng) % UInt64(p)) for _ in 1:_udeg(g)])
        _udeg(a) < 1 && continue
        h = _ugcd(a, g, p)
        if 0 < _udeg(h) < _udeg(g)
            return vcat(_edf(h, d, p, rng), _edf(_udivrem(g, h, p)[1], d, p, rng))
        end
        b = _usub(_upowmod(a, e, g, p), Int[1], p)
        h = _ugcd(b, g, p)
        if 0 < _udeg(h) < _udeg(g)
            return vcat(_edf(h, d, p, rng), _edf(_udivrem(g, h, p)[1], d, p, rng))
        end
    end
end

## integer polynomials (Vector{BigInt}, low to high)

_ztrim!(a::Vector{<:Integer}) = (while !isempty(a) && iszero(a[end]); pop!(a); end; a)
_zmod(a::Vector{<:Integer}, m::T) where {T<:Integer} = _ztrim!(T[mod(c, m) for c in a])
_zsym(a::Vector{T}, m::T) where {T<:Integer} = _ztrim!(T[(r = mod(c, m); r > m >> 1 ? r - m : r) for c in a])

function _zmul(a::Vector{T}, b::Vector{T}) where {T<:Integer}
    (isempty(a) || isempty(b)) && return T[]
    r = zeros(T, length(a) + length(b) - 1)
    for i in eachindex(a)
        _check_deadline()               # (a row of big-integer products: SymJ's time limit)
        for j in eachindex(b)
            r[i+j-1] += a[i] * b[j]
        end
    end
    _ztrim!(r)
end

function _zsub(a::Vector{T}, b::Vector{T}) where {T<:Integer}
    r = zeros(T, max(length(a), length(b)))
    for i in eachindex(a)
        r[i] += a[i]
    end
    for i in eachindex(b)
        r[i] -= b[i]
    end
    _ztrim!(r)
end

# a / b if b divides a exactly over Z, else nothing
function _zdivexact(a::Vector{BigInt}, b::Vector{BigInt})
    r = copy(a)
    db = length(b) - 1
    length(r) - 1 < db && return isempty(r) ? BigInt[] : nothing
    q = zeros(BigInt, length(r) - db)
    for i in (length(r) - 1):-1:db
        _check_deadline()
        c, rem_ = divrem(r[i+1], b[end])
        iszero(rem_) || return nothing
        q[i-db+1] = c
        iszero(c) && continue
        for j in 0:db
            r[i-db+j+1] -= c * b[j+1]
        end
    end
    all(iszero, r) ? _ztrim!(q) : nothing
end

function _zprimitive(a::Vector{BigInt})
    g = reduce(gcd, a; init = big(0))
    a = isone(g) ? a : a .÷ g
    a[end] < 0 ? -a : a
end

## Hensel lifting

# F ≡ g*h mod p, g monic, lc(h) = lc(F), gcd(g, h) = 1 mod p: lift to F ≡ G*H mod p^k
# (linear lifting, one power of p per step)
function _hensel2(F::Vector{T}, g::Vector{T}, h::Vector{T}, p::Int, k::Int) where {T<:Integer}
    M = T(p)^k
    gp = _utrim!(Int[mod(c, p) for c in g])
    hp = _utrim!(Int[mod(c, p) for c in h])
    _, s, t = _uxgcd(gp, hp, p)
    pj = T(p)
    for _ in 1:(k - 1)
        _check_deadline()
        e = _zmod(_zsub(F, _zmul(g, h)), M)
        ep = _utrim!(Int[mod(c ÷ pj, p) for c in e])
        if !isempty(ep)
            q, τ = _udivrem(_umul(t, ep, p), gp, p)
            σ = _utrim!(_usub(_umul(s, ep, p), _usub(Int[], _umul(q, hp, p), p), p))
            g = _zadd_scaled(g, τ, pj)
            h = _zadd_scaled(h, σ, pj)
        end
        pj *= p
    end
    _zmod(g, M), _zmod(h, M)
end

function _zadd_scaled(a::Vector{T}, b::Vector{Int}, c::T) where {T<:Integer}
    r = zeros(T, max(length(a), length(b)))
    for i in eachindex(a)
        r[i] = a[i]
    end
    for i in eachindex(b)
        r[i] += c * b[i]
    end
    _ztrim!(r)
end

# F ≡ lc(F) Π facs mod p (facs monic, coprime): monic lifts of the facs mod p^k
function _hensel_lift(F::Vector{T}, facs::Vector{Vector{Int}}, p::Int, k::Int) where {T<:Integer}
    M = T(p)^k
    l = F[end]
    length(facs) == 1 && return [_zmod(F .* invmod(l, M), M)]
    mid = length(facs) ÷ 2
    g = foldl((a, b) -> _umul(a, b, p), facs[1:mid])
    h = _uscale(foldl((a, b) -> _umul(a, b, p), facs[(mid+1):end]), Int(mod(l, p)), p)
    hb = T.(h)
    hb[end] = l                            # exact leading coefficient
    G, H = _hensel2(F, T.(g), hb, p, k)
    vcat(_hensel_lift(G, facs[1:mid], p, k), _hensel_lift(H, facs[(mid+1):end], p, k))
end

## recombination

# subsets of 1:n of size s, in lexicographic order
function _subsets(n::Int, s::Int)
    out = Vector{Int}[]
    idx = collect(1:s)
    s > n && return out
    while true
        push!(out, copy(idx))
        i = s
        while i >= 1 && idx[i] == n - s + i
            i -= 1
        end
        i == 0 && return out
        idx[i] += 1
        for j in (i + 1):s
            idx[j] = idx[j-1] + 1
        end
    end
end

# (lifted and M are Ints when M is small, see _zassenhaus; the trial division is over BigInt)
function _recombine(f::Vector{BigInt}, lifted::Vector{Vector{T}}, M::T) where {T<:Integer}
    out = Vector{BigInt}[]
    rest = collect(eachindex(lifted))
    s = 1
    while 2s <= length(rest)
        found = false
        for S in _subsets(length(rest), s)
            _check_deadline()
            cand = T[mod(f[end], M)]
            for i in S
                cand = _zmod(_zmul(cand, lifted[rest[i]]), M)
            end
            g = _zprimitive(BigInt.(_zsym(cand, M)))
            # (a factor's constant term divides f's: most candidates fail here, before
            # the division)
            iszero(f[1]) || (!iszero(g[1]) && iszero(rem(f[1], g[1]))) || continue
            q = _zdivexact(f, g)
            q === nothing && continue
            push!(out, g)
            f = q
            deleteat!(rest, S)
            found = true
            break
        end
        found || (s += 1)
    end
    length(f) > 1 && push!(out, _zprimitive(f))
    out
end

## multivariate: Kronecker substitution

const _KRONECKER_MAX_DEGREE = 4000

function _factor_kronecker(q0::Poly{SymNumber}, act::Vector{Int})
    # (q0 for the closures, q reassigned below: a reassigned capture is boxed)
    q = q0
    n = length(q.gens)
    degs = [_deg_in_all(q0, i) for i in act]
    w = ones(Int, length(act))
    for j in 2:length(act)
        w[j] = w[j-1] * (degs[j-1] + 1)
    end
    D = sum(degs .* w)
    D <= _KRONECKER_MAX_DEGREE || throw(ArgumentError(
        "multivariate factorization by Kronecker substitution would need degree $D; too large"))
    # the image in Z[t], factored (it need not be squarefree)
    t = Sym(:t)
    img = Dict{Int,SymNumber}()
    for (m, c) in zip(q.monos, q.coefs)
        e = sum(_exponent(m, q0.layout, n, act[j]) * w[j] for j in eachindex(act))
        img[e] = c
    end
    F = Poly{SymNumber}([t], _uniform(1, 64), UInt64[e for e in sort!(collect(keys(img)); rev = true)],
                        SymNumber[img[e] for e in sort!(collect(keys(img)); rev = true)])
    _, ufacs = _factor_poly(F)
    us = Poly{SymNumber}[]
    for (u, m) in ufacs, _ in 1:m
        push!(us, u)
    end
    # recombine: products of subsets, decoded, tested by division
    out = Poly{SymNumber}[]
    rest = collect(eachindex(us))
    s = 1
    while 2s <= length(rest) && !isone(q)
        found = false
        for S in _subsets(length(rest), s)
            prodp = foldl((a, i) -> a * us[rest[i]], S; init = one(F))
            g = _kronecker_decode(prodp, q, act, degs, w)
            g === nothing && continue
            ok, quo = divides(q, g)
            ok || continue
            push!(out, g)
            q = quo
            deleteat!(rest, S)
            found = true
            break
        end
        found || (s += 1)
    end
    q.monos[1] == 0 || push!(out, _positive(q))
    out
end

# the multivariate polynomial whose Kronecker image is u, or nothing if a term of u
# does not decode within the degree bounds
function _kronecker_decode(u::Poly{SymNumber}, q::Poly{SymNumber}, act, degs, w)
    n = length(q.gens)
    M = eltype(q.monos)
    monos, coefs = M[], SymNumber[]
    for (m, c) in zip(u.monos, u.coefs)
        e = Int(m)
        code = zero(M)
        for j in length(act):-1:1
            dj, e = divrem(e, w[j])
            dj > degs[j] && return nothing
            code |= M(dj) << _shift(q.layout, n, act[j])
        end
        push!(monos, code)
        push!(coefs, c)
    end
    perm = sortperm(monos; rev = true)
    _positive(Poly{SymNumber}(q.gens, q.layout, monos[perm], coefs[perm]))
end
