## trigonometric factorization
#
# The functions of each base angle g (as simplify_trig finds them) are written in
# t = tan(g/2): sin g = 2t/(1 + t²), cos g = (1 - t²)/(1 + t²). The expression is then a
# rational function in the t's, whose numerator and denominator are factored as
# polynomials. A factor f of degree 2k in t, over (1 + t²)^k, is a polynomial in sin g and
# cos g again, through
#     1/(1 + t²) = (1 + cos g)/2,   t/(1 + t²) = sin(g)/2,   t²/(1 + t²) = (1 - cos g)/2,
# so each factor of even degree in every t is a trigonometric factor. The factors of odd
# degree (sin g is 2t/(1 + t²), of degree 1) are kept together as one factor, with the
# powers of 1 + t² left over.

"""
    SymJ.factor_trig(ex)

`ex` factored as a polynomial in the trigonometric functions of its angles, modulo
`sin² + cos² = 1`: the factorization that [`factor`](@ref), which takes `sin(a)` and
`cos(a)` as unrelated, does not see. The functions of each base angle (as
[`SymJ.simplify_trig`](@ref) finds them: `2x` and `x` share the base `x`) are written in
`t = tan(g/2)`, the rational function in the `t`'s is factored, and its factors are
written back in `sin` and `cos`. Each factor is then simplified by `SymJ.simplify_trig`.
An expression with no such factorization is returned as `factor` returns it (unchanged when
that has none either). Not exported.

```julia
@syms a b c x
e = sin(a)^2 + sin(b)^2*cos(a)^2 - (sin(a)*cos(c) + sin(b)*sin(c)*cos(a))^2
SymJ.factor_trig(e)                    # (cos(a)*cos(c)*sin(b) - sin(a)*sin(c))^2
SymJ.factor_trig(1 - cos(a)^4)         # (cos(a)^2 + 1)*sin(a)^2
SymJ.factor_trig(x*sin(a)^2 - x)       # -cos(a)^2*x
SymJ.factor_trig(sin(2a) + sin(a))     # (2*cos(a) + 1)*sin(a)
SymJ.factor_trig(sin(a) + cos(a))      # cos(a) + sin(a): no factorization
```

The first is SymPy #28214, where the square root of `e` is then `abs(cos(a)*cos(c)*sin(b) -
sin(a)*sin(c))` by `simplify` with the angles real. The factors are polynomials in the
sines and cosines of the base angles, not functions of sums of them: `sin(a)*cos(b) +
cos(a)*sin(b)` is left as it is, not written as `sin(a + b)`. Hyperbolic functions are
factored as `factor` does, `sinh` and `cosh` as unrelated.

Like Mathematica's `TrigFactor`. The cost grows with the number of base angles (each is
a variable of the polynomial factored); past four the expression is returned unchanged.
"""
factor_trig(ex) = _factor_trig(Sym(ex))

const _FACTOR_TRIG_MAX_BASES = 4

function _factor_trig(e::Sym)
    M = _TRIGMODE
    bases = _circ_bases(e, M)
    (isempty(bases) || length(bases) > _FACTOR_TRIG_MAX_BASES) && return _ft_plain(e)
    used = e
    fresh(name) = (k = 1; while has(used, Sym(Symbol(name, k))); k += 1; end; s = Sym(Symbol(name, k)); used += s; s)
    vars = [(fresh("_ftS"), fresh("_ftC")) for _ in bases]
    p = _circ_poly(e, bases, vars, M)
    p === nothing && return _ft_plain(e)
    ts = [fresh("_ftT") for _ in bases]
    half = Pair{Sym,Sym}[]
    for ((S, C), t) in zip(vars, ts)
        push!(half, S => 2t / (1 + t^2), C => (1 - t^2) / (1 + t^2))
    end
    n, d = numer_denom(cancel(subs(p, half...)))
    iszero(n) && return ZERO
    atoms = Set{Sym}(ts)
    (_poly_atoms!(atoms, n) && _poly_atoms!(atoms, d)) || return _ft_plain(e)
    gens = sort!(collect(atoms); lt = _lt)
    fs = try
        (_factor_poly(Poly{SymNumber}(n, gens)), _factor_poly(Poly{SymNumber}(d, gens)))
    catch err
        err isa ArgumentError || rethrow()
        return _ft_plain(e)                         # too large to factor
    end
    (un, nf), (ud, df) = fs
    c = Sym(un / ud)
    entries = vcat(Tuple{Poly{SymNumber},Int}[(q, m) for (q, m) in nf], Tuple{Poly{SymNumber},Int}[(q, -m) for (q, m) in df])
    # the power of each 1 + t² left after the even factors took theirs
    left = zeros(Int, length(ts))
    blocks = Tuple{Sym,Int}[]                     # (factor in S, C; multiplicity)
    oddn, oddd = Tuple{Sym,Vector{Int}}[], Tuple{Sym,Vector{Int}}[]   # copies of odd factors
    for (q, m) in entries
        f = Sym(q)
        i = findfirst(t -> _eq(f, 1 + t^2), ts)
        if i !== nothing
            left[i] += m
            continue
        end
        degs = [degree(q, t) for t in ts]
        if all(iseven, degs)
            ks = degs .÷ 2
            push!(blocks, (_ft_back(f, ts, ks, vars), m))
            left .+= m .* ks
        else
            # a factor of odd degree in some t is not a function of the angles; products
            # of such factors may be (t_b - t_a)(t_a t_b + 1) is sin a - sin b, over
            # (1 + t_a²)(1 + t_b²))
            length(oddn) + length(oddd) + abs(m) > _FACTOR_TRIG_MAX_ODD && return _ft_plain(e)
            for _ in 1:abs(m)
                push!(m > 0 ? oddn : oddd, (f, degs))
            end
        end
    end
    # the odd factors grouped, the smallest groups first, into products of even degree in
    # every t; those left over go into the rest
    restn, restd = ONE, ONE
    for (odd, sgn) in ((oddn, 1), (oddd, -1))
        while !isempty(odd)
            g = _ft_even_group(odd, f -> _nodes(_ft_back(f[1], ts, f[2], vars)))
            if g === nothing
                for (f, _) in odd
                    sgn > 0 ? (restn *= f) : (restd *= f)
                end
                break
            end
            f = expand(prod(odd[i][1] for i in g))
            ks = sum(odd[i][2] for i in g) .÷ 2
            push!(blocks, (_ft_back(f, ts, ks, vars), sgn))
            left .+= sgn .* ks
            deleteat!(odd, sort(g))
        end
    end
    # the rest, restn/restd times Π (1 + t²)^left, as one factor: restn over (1 + t²)^a and
    # restd over (1 + t²)^b, a - b = -left, each a power large enough for its degree
    as, bs = Int[], Int[]
    for (i, t) in enumerate(ts)
        dn, dd = _ft_degree(restn, t), _ft_degree(restd, t)
        a = max(cld(dn, 2), cld(dd, 2) - left[i], 0)
        push!(as, a); push!(bs, a + left[i])
    end
    rest = _ft_back(restn, ts, as, vars) / _ft_back(restd, ts, bs, vars)
    # back in sin and cos of the bases, each factor simplified
    trig = Pair{Sym,Sym}[]
    for ((S, C), g) in zip(vars, bases)
        push!(trig, S => sin(g), C => cos(g))
    end
    # each factor with its numeric content and the sign of its first term taken into the
    # constant, which multiplies the product at the end (a number times one sum would be
    # distributed over it)
    k = c
    fs = Tuple{Sym,Int}[]
    for (f, m) in vcat(blocks, [(rest, 1)])
        g = simplify_trig(subs(f, trig...))
        if !_hassymbol(g)
            k *= g^m
            continue
        end
        q, h = _trig_split(g)
        if h.kind == ADD && startswith(string(h), "-")
            h = expand(-h)
            q = -q
        end
        k *= Sym(SymNumber(q))^m
        push!(fs, (h, m))
    end
    # two factors with one exponent merged when their product simplifies to a smaller
    # product ((cos g + 1)(cos g - 1) is -sin(g)^2)
    merged = true
    while merged
        merged = false
        for i in eachindex(fs), j in (i + 1):length(fs)
            (fi, m), (fj, mj) = fs[i], fs[j]
            m == mj || continue
            p = expand(fi * fj)
            r = simplify_trig(p)
            # (a product or a power: not a function of a multiple angle, cos(2g))
            (r.kind in (MUL, POW) && _nodes(r) < _nodes(fi) + _nodes(fj)) || continue
            q, h = _trig_split(r)                # (q signed for a product)
            k *= Sym(SymNumber(q))^m
            fs[i] = (h, m)
            deleteat!(fs, j)
            merged = true
            break
        end
    end
    nf = sum((_ft_nfactors(h) * abs(m) for (h, m) in fs); init = 0)
    out = k * prod((h^m for (h, m) in fs); init = ONE)
    nf >= 2 ? out : _ft_plain(e)
end

const _FACTOR_TRIG_MAX_ODD = 12

# e factored with sin(g), cos(g) as atoms (as `factor` does)
_ft_plain(e::Sym) = factor(e)

# the factors of a product that have symbols, counted with their multiplicities
function _ft_nfactors(r::Sym)
    r.kind == MUL || return _hassymbol(r) ? (r.kind == POW && r.args[2].kind == NUMBER && _isint(r.args[2].num) ? abs(Int(r.args[2].num)) : 1) : 0
    sum((_hassymbol(b) ? (p.kind == NUMBER && _isint(p.num) ? abs(Int(p.num)) : 1) : 0 for (b, p) in zip(r.args, r.exps)); init = 0)
end

# indices of a smallest group of odd's factors whose degrees sum to even ones in every t;
# among the groups of that size the one whose function of the angles is smallest
# ((1 - t)(1 + t), cos g, before (1 - t)², 1 - sin g), by size((product, ks))
function _ft_even_group(odd, size)
    n = length(odd)
    for k in 2:min(n, 4)
        best, bsize = nothing, typemax(Int)
        for g in _ft_combinations(n, k)
            ds = sum(odd[i][2] for i in g)
            all(iseven, ds) || continue
            sz = size((expand(prod(odd[i][1] for i in g)), ds .÷ 2))
            sz < bsize && ((best, bsize) = (g, sz))
        end
        best === nothing || return best
    end
    nothing
end
function _ft_combinations(n::Int, k::Int)
    out = Vector{Int}[]
    rec(start, acc) = length(acc) == k ? push!(out, copy(acc)) :
        for i in start:n
            push!(acc, i); rec(i + 1, acc); pop!(acc)
        end
    rec(1, Int[])
    out
end

# the degree of the polynomial f in t
function _ft_degree(f::Sym, t::Sym)
    has(f, t) || return 0
    atoms = Set{Sym}([t])
    _poly_atoms!(atoms, f) || throw(ArgumentError("factor_trig: not a polynomial in $t: $f"))
    degree(Poly{SymNumber}(f, sort!(collect(atoms); lt = _lt)), t)
end

# f / Π (1 + tᵢ²)^kᵢ written in Sᵢ, Cᵢ (f of degree at most 2kᵢ in tᵢ): each tʲ/(1 + t²)^k
# as ((1 - C)/2)^a (S/2)^b ((1 + C)/2)^(k - a - b), j = 2a + b
function _ft_back(f::Sym, ts, ks, vars)
    r = expand(f)
    for (t, k, (S, C)) in zip(ts, ks, vars)
        has(r, t) || k == 0 || (r = r * ((1 + C) / 2)^k; continue)
        has(r, t) || continue
        dj = _ft_degree(r, t)
        acc = ZERO
        for j in 0:dj
            cj = coeff(r, t, j)
            iszero(cj) && continue
            a, b = divrem(j, 2)
            acc += cj * ((1 - C) / 2)^a * (S / 2)^b * ((1 + C) / 2)^(k - a - b)
        end
        r = expand(acc)
    end
    r
end
