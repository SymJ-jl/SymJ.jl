# Rational expressions: common denominators and cancellation of common factors.

"""
    SymJ.numer_denom(ex) -> (numerator, denominator)

Write `ex` as a single fraction. Rational coefficients and factors with negative
exponents move to the denominator, and sums are brought over a common denominator.
Nothing is expanded or cancelled; see [`cancel`](@ref).

```julia
numer_denom(x/y + 1)       # (x + y, y)
numer_denom(3x/4)          # (3*x, 4)
```
"""
function numer_denom(ex::Sym)
    k = ex.kind
    if k == NUMBER
        isexact(ex.num) || return (ex, ONE)
        return Sym(SymNumber(_numerator(ex.num))), Sym(SymNumber(_denominator(ex.num)))
    elseif k == ADD
        n, d = numer_denom(Sym(ex.num))
        # (the numerators over each denominator summed at once: added one at a time, a
        # polynomial of 1800 terms was rebuilt 1800 times, gigabytes; SymPy #14694)
        groups = Tuple{Vector{Sym},Sym}[]
        for i in eachindex(ex.args)
            ni, di = numer_denom(_with_coef(ex.coefs[i], ex.args[i]))
            j = findfirst(p -> _eq(p[2], di), groups)
            j === nothing ? push!(groups, (Sym[ni], di)) : push!(groups[j][1], ni)
        end
        parts = Tuple{Sym,Sym}[(length(ns) == 1 ? ns[1] : _add_many(ns), di) for (ns, di) in groups]
        if length(parts) <= 16
            for (ni, di) in parts
                if _eq(d, di)
                    n = n + ni
                else
                    n, d = n * di + ni * d, d * di
                end
            end
            return n, d
        end
        # many denominators: over their product as one flat sum Σ nᵢ Πⱼ≠ᵢ dⱼ (folding
        # n*dᵢ + nᵢ*d term by term nests one level per term: 1176 deep for a sum of
        # radicals, and recursive walkers overflow the stack)
        isone(d) || push!(parts, (n, d))
        iszero(n) && isone(d) && length(parts) == 0 && return ZERO, ONE
        ds = [p[2] for p in parts]
        n = _add_many(p[1] * prod(ds[j] for j in eachindex(ds) if j != i) for (i, p) in enumerate(parts)) +
            (isone(d) ? n * prod(ds) : ZERO)
        return n, prod(ds)
    elseif k == MUL
        n, d = numer_denom(Sym(ex.num))
        for i in eachindex(ex.args)
            ni, di = numer_denom(_mkpow(ex.args[i], ex.exps[i]))
            n, d = n * ni, d * di
        end
        return n, d
    elseif k == POW
        b, e = ex.args
        if e.kind == NUMBER && _isint(e.num)
            nb, db = numer_denom(b)
            m = _toint(e.num)
            return m > 0 ? (nb^m, db^m) : (db^(-m), nb^(-m))
        end
        _negexp(e) && return (ONE, pow(b, -e))
    end
    ex, ONE
end
numer_denom(x::Number) = numer_denom(Sym(x))

# Collect the generators for viewing ex as a polynomial: symbols, constants, function
# applications and non-integer powers. Returns false for inexact (float) coefficients.
function _poly_atoms!(s::Set{Sym}, ex::Sym)
    k = ex.kind
    k == NUMBER && return isexact(ex.num)
    if k == ADD
        isexact(ex.num) && all(isexact, ex.coefs) || return false
        return all(t -> _poly_atoms!(s, t), ex.args)
    elseif k == MUL
        isexact(ex.num) || return false
        for i in eachindex(ex.args)
            if _nonneg_int(ex.exps[i])
                _poly_atoms!(s, ex.args[i]) || return false
            else
                push!(s, _mkpow(ex.args[i], ex.exps[i]))
            end
        end
        return true
    elseif k == POW && _nonneg_int(ex.args[2])
        return _poly_atoms!(s, ex.args[1])
    end
    push!(s, ex)
    true
end

# ex with its polynomial atoms (as `_poly_atoms!` finds them) replaced through D, and
# nothing inside them
function _replace_atoms(ex::Sym, D::Dict{Sym,Sym})::Sym
    k = ex.kind
    k == NUMBER && return ex
    if k == ADD
        # (in one pass: a + per term rebuilt the growing sum, quadratic in a big one)
        return _add_many(Iterators.flatten(((Sym(ex.num),), (Sym(c) * _replace_atoms(a, D) for (c, a) in zip(ex.coefs, ex.args)))))
    elseif k == MUL
        out = Sym(ex.num)
        for (b, e) in zip(ex.args, ex.exps)
            _check_deadline()
            out *= _nonneg_int(e) ? _replace_atoms(b, D)^e : get(D, _mkpow(b, e), _mkpow(b, e))
        end
        return out
    elseif k == POW && _nonneg_int(ex.args[2])
        return _replace_atoms(ex.args[1], D)^ex.args[2]
    end
    get(D, ex, ex)
end

"""
    cancel(ex; gcd_method = :auto, maxtime = nothing, extension = nothing)

Write `ex` as `p/q` with `p` and `q` expanded polynomials that have no common factor.
`q` has a positive leading coefficient and the integer content is shared out, so a
polynomial input comes back expanded.

Symbols, function applications such as `sin(x)`, and non-integer powers such as
`sqrt(x)` are treated as independent variables. This is always valid, but relations
among them are mostly not used. Powers of one base with exponents that are rational
multiples of each other are powers of one generator: `x`, `sqrt(x)` and `x^(5/4)` of
`x^(1/4)`, so `(x - 1)/(sqrt(x) - 1)` is `sqrt(x) + 1`; `exp(2x)` and `exp(x)` of
`exp(x)`. Another exception is square roots of rational numbers, whose squares are known: a common factor
through them is cancelled, as in `cancel((x^2 + 2sqrt(2)x + 2)/(x + sqrt(2))) ==
x + sqrt(2)`.
Expressions with floating point coefficients are returned unchanged.
`gcd_method` (`:auto`, `:dense` or `:zippel`; see [`gcd`](@ref)) chooses the gcd method.
`maxtime = s` limits the work to about `s` seconds; when that runs out `ex` is returned
unchanged (nothing cancelled, always a correct answer). See [`SymJ.with_time_limit`](@ref)
for a limit on a larger computation.

`extension` names numbers the common factor may use, as for [`factor`](@ref): `im`, a
root of a rational number, or a tuple of them. The common factor is then found over the
rationals with those numbers added, and the denominator's leading coefficient is made
rational.

```julia
cancel((x^2 - 1)/(x + 1))                  # x - 1
cancel(1/x + 1/x^2)                        # (x + 1)/x^2
cancel((sin(x)^2 - 1)/(sin(x) + 1))        # sin(x) - 1
cancel((x^2 + 1)/(x^3 + im); extension = im)                 # (x + im)/(x^2 + im*x - 1)
cancel((x^3 - 2)/(x^2 - 2^(2//3)); extension = Sym(2)^(1//3))
```
"""
function cancel(ex::Sym; gcd_method::Symbol = :auto, maxtime = nothing, extension = nothing)::Sym
    exts = _extension_list(extension)
    run() = exts === nothing ? _with_widening(_cancel, ex; gcd_method) : _with_widening(_cancel_ext, ex, exts; gcd_method)
    maxtime === nothing && return run()
    try
        with_time_limit(run, maxtime)
    catch err
        err isa TimeLimitExceeded || rethrow()
        ex
    end
end
function _cancel(ex::Sym; gcd_method::Symbol = :auto)::Sym
    _check_gcd_method(gcd_method)
    # a piecewise function: each piece cancelled (SymPy #7022)
    if ex.kind == FN && ex.name === :piecewise
        return _mkfn_node(:piecewise, Sym[iseven(i) ? _cancel(a; gcd_method) : a for (i, a) in enumerate(ex.args)])
    end
    n, d = numer_denom(ex)
    # nested fractions whose common numerator would expand to millions of terms (a
    # circuit's transfer function: 16M; SymPy #24537): over the lcm of the denominators,
    # level by level, the denominators kept factored
    if estimate_expand_size(n) > 1e5
        r = _together_lcm(ex)
        r === nothing || ((n, d) = r)
    end
    atoms = Set{Sym}()
    (_poly_atoms!(atoms, n) && _poly_atoms!(atoms, d)) || return ex
    # powers of one base whose symbolic exponents are rational multiples of each other
    # (exp(2x), exp(x)): as powers of one generator, so they cancel ((exp(2x) - 1)/(exp(x) - 1)
    # is exp(x) + 1; SymPy #12787)
    sub = _common_generator_subs(atoms)
    if sub !== nothing
        fwd, back = sub
        # (the atoms replaced where _poly_atoms! found them, not inside other atoms: subs
        # put a = w^4 into (c/a)^(1/4), and a^(1/4) came back as (w^4)^(1/4), a new
        # generator duplicating w, so degrees past 100 and a gcd of minutes)
        D = Dict{Sym,Sym}(fwd)
        r = _cancel(_replace_atoms(n, D) / _replace_atoms(d, D); gcd_method)
        return subs(r, back...)
    end
    # square roots of rationals last: the leading coefficient, and so the sign
    # normalization, is then decided by the other atoms
    gs = sort!(collect(atoms); lt = (a, b) -> _isrationalsqrt(a) == _isrationalsqrt(b) ? _lt(a, b) : _isrationalsqrt(b))
    P, Q = Poly{SymNumber}(n, gs), Poly{SymNumber}(d, gs)
    # (an infinity among the factors, -∞ from log(0), leaves no denominator to divide by)
    (iszero(Q) || any(c -> isfloat(c) && !isfinite(Float64(c)), [P.coefs; Q.coefs])) && return ex
    g = _gcd_poly(P, Q; method = gcd_method)
    P, Q = divexact(P, g), divexact(Q, g)
    r = _cancel_radicals(P, Q, gs, gcd_method)
    r === nothing || ((P, Q) = r)
    if sign(Q.coefs[1]) < 0
        P, Q = -P, -Q
    end
    if Q.monos[1] == 0                                 # constant denominator
        return Sym(_scale(P, inv(Q.coefs[1])))
    end
    Sym(P) / Sym(Q)
end
cancel(x::Number; gcd_method::Symbol = :auto, maxtime = nothing, extension = nothing) = Sym(x)

"""
    SymJ.together(ex)

`ex` as one fraction over a common denominator, as SymPy's `together`: the denominator the
least common multiple of the terms' denominators, kept factored, and nothing cancelled, so
it differs from [`cancel`](@ref), which also cancels common factors and multiplies the
denominator out (`together((x + 1)/x + 1/(x + 1))` is `(x^2 + 3x + 1)/(x*(x + 1))`, `cancel`
gives `(x^2 + 3x + 1)/(x^2 + x)`). The numerator is expanded. Identical factors still merge
as in any product, so `1/x + 1/(x*(x - 1))` is `1/(x - 1)` either way. Function arguments
are left as they are. Not exported.
"""
function together(ex::Sym)::Sym
    r = _together_lcm(ex)
    if r === nothing                                # (a denominator not factored)
        n, d = numer_denom(ex)
        return n / d
    end
    n, d = r
    n / d
end
together(x::Number) = Sym(x)

# atoms b^e₁, b^e₂, … with eᵢ/e₁ rational, as wᵏⁱ for one fresh w = b^g: symbolic
# exponents (exp(2x), exp(x)), or numbers, b itself among them (b, b^(5/4), b^(9/4) as
# w⁴, w⁵, w⁹ for w = b^(1/4), as (b^(1/4))^k = b^(k/4) for principal powers; for numbers
# b, square roots are `_cancel_radicals`'). (substitutions there, and back), or nothing
# when no base has two such powers
function _common_generator_subs(atoms)
    groups = Dict{Tuple{Sym,Bool},Vector{Sym}}()
    for a in atoms
        # (constant exponents too, not numbers: exp(1 + i) and exp(-1 - i); SymPy #6932)
        a.kind == POW || continue
        num = a.args[2].kind == NUMBER
        num && (a.args[1].kind == NUMBER || !isexact(a.args[2].num)) && continue
        push!(get!(groups, (a.args[1], num), Sym[]), a)
    end
    for ((b, num), as) in groups
        num && b in atoms && push!(as, b)
    end
    fwd, back = Pair{Sym,Sym}[], Pair{Sym,Sym}[]
    expo(a, b) = _eq(a, b) ? ONE : a.args[2]
    for ((b, _), as) in groups
        length(as) >= 2 || continue
        e1 = expo(as[1], b)
        rs = [cancel(expo(a, b) / e1) for a in as]
        all(r -> r.kind == NUMBER && isexact(r.num), rs) || continue
        L = reduce(lcm, (_denominator(r.num) for r in rs); init = 1)
        # (not for powers of w past 1000, as x and x^(1/50000000000): a gcd in such
        # degrees is out of reach, they stay apart)
        all(r -> abs(r.num * L) <= 1000, rs) || continue
        w = Sym(Symbol("_cgen", objectid(b)))
        for (a, r) in zip(as, rs)
            push!(fwd, a => w^(r * L))
        end
        push!(back, w => b^(e1 / L))
    end
    isempty(fwd) ? nothing : (fwd, back)
end

# Square roots of rational numbers are generators like any other atom, so the gcd above
# does not use sqrt(2)^2 = 2: (x^2 + 2sqrt(2)x + 2)/(x + sqrt(2)) stays as it is. So when
# the denominator Q involves such roots s_i, both sides are multiplied by Q's other
# conjugates (each s_i -> ±s_i), which makes the denominator rational; the gcd of that
# denominator and every coefficient of the numerator (grouped by its s-monomial) is a
# common factor. When only the numerator P involves them, the same with the roles
# swapped: (x + sqrt(2)y)/(x^2 - 2y^2) -> 1/(x - sqrt(2)y). The result is kept only when
# the denominator's degree goes down, so 1/(x - sqrt(2)) is not turned into
# (x + sqrt(2))/(x^2 - 2). nothing if there is no gain.
function _cancel_radicals(P::Poly{SymNumber}, Q::Poly{SymNumber}, gs::Vector{Sym}, gcd_method::Symbol)
    # (i only among symbols and square roots of rationals: with function calls besides, as a
    # dsolve check's trigonometric forms, the conjugate products grew without end)
    plain = all(g -> _isnamed(g) || _isrationalsqrt(g), gs)
    rad = [i for i in eachindex(gs) if _isrationalsqrt(gs[i]) && (plain || !_eq(gs[i], IM))]
    isempty(rad) && return nothing
    # (only for roots independent modulo squares: with √6 = √2√3 among √2, √3, √6, the
    # conjugate -√2√3 + √6 is 0, and so the product of the conjugates, and √2√3 + √6 was
    # taken to be 0)
    _rational_sqrts_independent(gs, rad) || return nothing
    inQ = [i for i in rad if _maxdegs(Q)[i] > 0]
    inP = [i for i in rad if _maxdegs(P)[i] > 0]
    if !isempty(inQ)
        r = _conj_cancel(Q, P, gs, inQ, gcd_method)       # Q rationalized
        (r === nothing || r === :zero) && return nothing
        Q2, P2 = r
    elseif !isempty(inP)
        r = _conj_cancel(P, Q, gs, inP, gcd_method)       # P rationalized
        r === :zero && return zero(P), one(Q)             # P was zero: sqrt(2)^2 - 2, unexpanded
        r === nothing && return nothing
        P2, Q2 = r
    else
        return nothing
    end
    _degree_without(Q2, rad) < _degree_without(Q, rad) ? (P2, Q2) : nothing
end

# total degree, not counting the generators gs[rad]
_degree_without(p::Poly, rad) =
    maximum((sum(e for (i, e) in enumerate(ev) if !(i in rad); init = 0) for ev in exponent_vectors(p)); init = -1)

# R and S times R's other conjugates in the roots gs[rad] (so R becomes free of them),
# then divided by the gcd of the new R and every s-monomial coefficient of the new S
function _conj_cancel(R::Poly{SymNumber}, S::Poly{SymNumber}, gs::Vector{Sym}, rad::Vector{Int}, gcd_method::Symbol)
    length(rad) > 3 && return nothing                      # 2^k - 1 conjugates
    Rs = Sym(R)
    conjs = Sym[]
    for mask in 1:(2^length(rad) - 1)
        push!(conjs, subs(Rs, (gs[rad[j]] => -gs[rad[j]] for j in eachindex(rad) if (mask >> (j - 1)) & 1 == 1)...))
    end
    c = prod(conjs)
    rn, sn = expand(Rs * c), expand(Sym(S) * c)
    iszero(rn) && return :zero
    any(i -> has(rn, gs[i]), rad) && return nothing
    # the products may leave the generators (sqrt(r^2)^2 = r^2): no gain to be had then
    atoms = Set{Sym}()
    (_poly_atoms!(atoms, rn) && _poly_atoms!(atoms, sn) && all(a -> any(g -> _eq(a, g), gs), atoms)) || return nothing
    Rn, Sn = Poly{SymNumber}(rn, gs), Poly{SymNumber}(sn, gs)
    n = length(gs)
    groups = Dict{Vector{Int},Vector{Tuple{Vector{Int},SymNumber}}}()
    for (ev, cf) in zip(exponent_vectors(Sn), coefficients(Sn))
        push!(get!(groups, ev[rad], Tuple{Vector{Int},SymNumber}[]), (ev, cf))
    end
    g = Rn
    for terms in values(groups)
        A = Poly{SymNumber}(_add_many(Sym(cf) * prod((gs[i]^ev[i] for i in 1:n if !(i in rad) && ev[i] > 0); init = ONE)
                                       for (ev, cf) in terms), gs)
        g = _gcd_poly(g, A; method = gcd_method)
        g.monos[1] == 0 && return nothing
    end
    # (over radical generators the gcd need not divide: then no gain, not an error; the
    # eigenvectors of a 4×4 in Δ, ω, G raised "division is not exact"; SymPy #17732)
    okR, qR = divides(Rn, g)
    okR || return nothing
    okS, qS = divides(Sn, g)
    okS ? (qR, qS) : nothing
end
# (i = (-1)^(1/2) too, conjugated i -> -i: (p² + 1)/(i p - 1) is -i p - 1; SymPy #6336)
# whether the square roots gs[rad] of rationals (and i) are multiplicatively independent
# modulo squares: their radicands' squarefree parts, as sets of primes (-1 for a sign),
# linearly independent over GF(2)
function _rational_sqrts_independent(gs::Vector{Sym}, rad::Vector{Int})
    basis = Dict{Int,Set{Int}}()                      # pivot (largest prime) => vector
    for i in rad
        v = _squarefree_support(Rational{BigInt}(_rat(gs[i].args[1].num)))
        v === nothing && return false
        while !isempty(v)
            p = maximum(v)
            haskey(basis, p) || (basis[p] = v; break)
            v = symdiff(v, basis[p])
        end
        isempty(v) && return false                     # a product of the others, up to squares
    end
    true
end
# the primes to an odd power in r (-1 when r < 0); nothing when r has a large factor left
function _squarefree_support(r::Rational{BigInt})
    s = Set{Int}()
    r < 0 && push!(s, -1)
    m = abs(numerator(r)) * denominator(r)
    p = 2
    while p * p <= m
        p > 10^6 && return nothing
        e = 0
        while iszero(m % p)
            m ÷= p
            e += 1
        end
        isodd(e) && push!(s, p)
        p += p == 2 ? 1 : 2
    end
    if m > 1
        m > typemax(Int) && return nothing
        push!(s, Int(m))
    end
    s
end
_isrationalsqrt(a::Sym) = a.kind == POW && a.args[2] == HALF && a.args[1].kind == NUMBER &&
    isexact(a.args[1].num) && (a.args[1].num > N0 || _isN1(-a.args[1].num))

# e as (N, D): N expanded, D the product of the irreducible factors of the denominators,
# each to the largest power a term needs (the lcm of a sum's denominators, not their
# product); nothing when a denominator cannot be factored
function _together_lcm(e::Sym)
    r = _tog(e)
    r === nothing && return nothing
    N, D = r
    N, prod((f^m for (f, m) in D); init = ONE)
end
function _tog(e::Sym)
    k = e.kind
    if k == ADD
        parts = Tuple{Sym,Dict{Sym,Int}}[]
        for (c, a) in zip(e.coefs, e.args)
            _check_deadline()
            t = _tog(Sym(c) * a)
            t === nothing && return nothing
            push!(parts, t)
        end
        iszero(e.num) || push!(parts, (Sym(e.num), Dict{Sym,Int}()))
        L = Dict{Sym,Int}()
        for (_, d) in parts, (f, m) in d
            L[f] = max(get(L, f, 0), m)
        end
        N = _add_many(expand(n * prod((f^(L[f] - get(d, f, 0)) for f in keys(L)); init = ONE)) for (n, d) in parts)
        return (expand(N), L)
    elseif k == MUL
        N, D = Sym(e.num), Dict{Sym,Int}()
        for (b, p) in zip(e.args, e.exps)
            _check_deadline()
            t = _tog(b^p)
            t === nothing && return nothing
            N = expand(N * t[1])
            for (f, m) in t[2]
                D[f] = get(D, f, 0) + m
            end
        end
        return (N, D)
    elseif k == POW && e.args[2].kind == NUMBER && isexact(e.args[2].num) && _isint(e.args[2].num)
        q = _toint(e.args[2].num)
        t = _tog(e.args[1])
        t === nothing && return nothing
        nb, db = t
        q >= 0 && return (expand(nb^q), Dict{Sym,Int}(f => m * q for (f, m) in db))
        # 1/(nb/db)^|q|: db^|q| over nb^|q|, nb factored
        fb = try factor(nb) catch err; err isa ArgumentError || rethrow(); return nothing end
        c = fb.kind == MUL ? Sym(fb.num) : ONE
        fs = fb.kind == MUL ? collect(zip(fb.args, fb.exps)) : fb.kind == POW ? [(fb.args[1], fb.args[2])] : [(fb, ONE)]
        D = Dict{Sym,Int}()
        for (f, m) in fs
            if f.kind == NUMBER
                c *= f^m
            else
                (m.kind == NUMBER && _isint(m.num)) || return nothing
                D[f] = get(D, f, 0) + _toint(m.num) * (-q)
            end
        end
        return (expand(prod((f^(m * (-q)) for (f, m) in db); init = ONE) / c^(-q)), D)
    end
    (e, Dict{Sym,Int}())
end
