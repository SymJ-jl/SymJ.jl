# Integer solutions of polynomial equations (Diophantine equations), for `solve` with its
# unknowns assumed integers (assume = (x ∈ ℤ, y ∈ ℤ)).
#
# The equation's polynomial (integer coefficients, no other symbols) is factored over ℚ
# and each irreducible factor solved: a linear one by the integer linear system code
# (linsolve.jl); a quadratic in two unknowns, a x² + b xy + c y² + d x + e y + f, by its
# discriminant D = b² - 4ac:
#   xy-forms (a = c = 0): (b x + e)(b y + d) = de - bf, through the divisors;
#   D = 0 (parabolic): with a x² + b xy + c y² = k (u x + v y)² and w = u x + v y, the
#     equation is linear in a second coordinate z: families quadratic in a parameter,
#     one for each residue of w that the linear coefficient divides;
#   D ≠ 0: with Y = D y + (bd - 2ae) and X = 2a x + b y + d it is Y² - D X² = K, and
#     D < 0 (an ellipse): finitely many, X bounded;
#     D > 0 a square: (Y - sX)(Y + sX) = K, through the divisors;
#     D > 0 not a square (Pell-type): the fundamental solutions of each class, by
#     continued fractions (the Lagrange–Matthews–Mollin algorithm, as in Robertson,
#     "Solving the generalized Pell equation"), times the powers of the fundamental unit
#     t + u√D of t² - Du² = 1: families in an integer parameter. Which powers give
#     integer x and y is periodic: the sequence modulo 2aD is purely periodic.
# A family's parameter is C1 (as for linear systems). Other forms are an error, not the
# real solutions (a family x = √(25 - y²) is not integer solutions).

const _DIO_MAX_SEARCH = 10^7     # beyond this many candidates a search is an error

# is u a polynomial in the vars (any coefficients)?
_ispoly_in_vars(u::Sym, vars::Vector{Sym}) = try
    Poly{Sym}(u, vars); true
catch err
    err isa ArgumentError || rethrow()
    false
end

const _DIO_FAMILY_MSG = "solve: the integer solutions of this system are not implemented"

# a solution of a system with integer unknowns that gives one of them as a family in free
# unknowns that is not a polynomial with integer coefficients (x = ±√(25 - y²), z = y²/2):
# not integer solutions, so an error. (Affine ones are narrowed to the integers by
# _family_narrow; coefficients with parameters are left as they are, as there.)
function _dio_check_families(sols, vs::Vector{Sym}, A)
    sols isa AbstractVector || return sols
    for s in sols
        s isa AbstractDict || continue
        free = Sym[v for v in vs if _eq(get(s, v, v), v)]
        for v in vs
            get(A.dom, v, _CR) <= _ZR || continue
            w = Sym(get(s, v, v))
            _eq(w, v) && continue
            fs = Sym[t for t in free if has(w, t)]
            isempty(fs) && continue
            if _ispoly_in_vars(w, fs)
                P = Poly{Sym}(w, fs)
                all(ev -> sum(ev) <= 1, exponent_vectors(P)) && continue
                all(c -> c.kind != NUMBER || _isinteger(c, Assumptions()) === true, coefficients(P)) && continue
            end
            throw(ArgumentError(_DIO_FAMILY_MSG * " (the real solutions have $v = $w)"))
        end
    end
    sols
end

_dio_err(msg) = throw(ArgumentError("solve: the integer solutions of " * msg * " are not implemented"))

# the equations' integer solutions as solve's dicts, or nothing when they are not one
# polynomial equation with numeric coefficients in the unknowns (left to the general code)
function _diophantine(eqs::AbstractVector{<:Relation}, vars::Vector{Sym}, A)
    length(eqs) == 1 || return nothing
    eq = only(eqs)
    eq.op === :eq || return nothing
    n, den = numer_denom(cancel(eq.lhs - eq.rhs))
    any(v -> has(den, v), vars) && return nothing
    all(s -> any(v -> _eq(s, v), vars), _named(n)) || return nothing    # other symbols
    P = try
        Poly{SymNumber}(n, vars)
    catch err
        err isa ArgumentError || rethrow()
        return nothing
    end
    iszero(P) && return nothing
    out = Dict{Sym,Sym}[]
    for (g, _) in factor(P)[2]
        append!(out, _dio_irreducible(g, vars, A))
    end
    unique!(out)
end

# a polynomial over ℤ (exponent vectors => integers), from one over ℚ, made primitive
function _dio_intcoeffs(g)
    evs = collect(exponent_vectors(g))
    cs = [_rat(c) for c in coefficients(g)]
    L = reduce(lcm, denominator.(cs); init = big(1))
    zs = [numerator(c) * (L ÷ denominator(c)) for c in cs]
    G = reduce(gcd, zs; init = big(0))
    Dict(ev => z ÷ G for (ev, z) in zip(evs, zs))
end

function _dio_irreducible(g, vars::Vector{Sym}, A)
    C = _dio_intcoeffs(g)
    deg = maximum(sum, keys(C))
    used = [i for i in eachindex(vars) if any(ev -> ev[i] > 0, keys(C))]
    if deg == 1
        e = sum(Sym(c) * prod((vars[i]^ev[i] for i in eachindex(vars)); init = ONE) for (ev, c) in C)
        r = solve(Relation[Relation(:eq, e, ZERO)], vars; assume = A)
        r isa AbstractVector || _dio_err("$e = 0 with conditions")
        return Dict{Sym,Sym}[Dict{Sym,Sym}(k => v for (k, v) in s) for s in r]
    end
    # irreducible of degree ≥ 2 in one unknown: no rational root, so no integer one
    length(used) == 1 && return Dict{Sym,Sym}[]
    r = _dio_linear_in_one(C, vars, used)
    r === nothing || return r
    if length(used) == 2 && deg == 2
        i, j = used
        coef(p, q) = get(C, [k == i ? p : k == j ? q : 0 for k in eachindex(vars)], big(0))
        a, b, c, d, e, f = coef(2, 0), coef(1, 1), coef(0, 2), coef(1, 0), coef(0, 1), coef(0, 0)
        out = Dict{Sym,Sym}[]
        for (xv, yv) in _dio_quadratic2(a, b, c, d, e, f)
            s = Dict{Sym,Sym}(v => v for v in vars)         # the other unknowns free
            s[vars[i]] = xv
            s[vars[j]] = yv
            push!(out, s)
        end
        return out
    end
    r = _dio_pythagorean(C, vars, used)
    r === nothing || return r
    r = _dio_bounded(C, vars, used)
    r === nothing || return r
    _dio_err(string(_dio_expr(C, vars), " = 0"))
end

_dio_expr(C, vars) = sum(Sym(c) * prod((vars[k]^ev[k] for k in eachindex(vars)); init = ONE) for (ev, c) in C)
_dio_eval(C, vals) = sum(c * prod(vals .^ ev) for (ev, c) in C)

## an unknown of degree 1 with a constant coefficient: c x_i + G = 0

# x_i = -G/c; for c = ±1 the unknowns in G are free, else each takes the residues mod |c|
# where G ≡ 0 (G's value mod |c| depends only on them): u = r + |c| C_j. nothing when
# no unknown is of that kind (the one with the fewest residue classes is chosen).
function _dio_linear_in_one(C, vars::Vector{Sym}, used::Vector{Int})
    best = nothing
    for i in used
        evs = [ev for ev in keys(C) if ev[i] > 0]
        (length(evs) == 1 && only(evs)[i] == 1 && sum(only(evs)) == 1) || continue
        c = abs(C[only(evs)])
        others = [j for j in used if j != i]
        cost = c == 1 ? big(1) : big(c)^length(others)
        (best === nothing || cost < best[1]) && (best = (cost, i, C[only(evs)], others))
    end
    best === nothing && return nothing
    cost, i, c, others = best
    cost > _DIO_MAX_SEARCH && _dio_err(string(_dio_expr(C, vars), " = 0 (", cost, " residue classes)"))
    G = Dict(ev => v for (ev, v) in C if ev[i] == 0)
    if abs(c) == 1
        s = Dict{Sym,Sym}(v => v for v in vars)
        s[vars[i]] = expand(-_dio_expr(G, vars) / Sym(c))
        return [s]
    end
    m = abs(c)
    out = Dict{Sym,Sym}[]
    Cs = Sym[Sym(Symbol("C", k)) for k in eachindex(others)]
    for rs in Iterators.product(ntuple(_ -> big(0):(m - 1), length(others))...)
        _check_deadline()
        vals = zeros(BigInt, length(vars))
        for (k, j) in enumerate(others)
            vals[j] = rs[k]
        end
        iszero(mod(_dio_eval(G, vals), m)) || continue
        s = Dict{Sym,Sym}(v => v for v in vars)
        for (k, j) in enumerate(others)
            s[vars[j]] = Sym(rs[k]) + Sym(m) * Cs[k]
        end
        s[vars[i]] = expand(-subs(_dio_expr(G, vars), (vars[j] => s[vars[j]] for j in others)...) / Sym(c))
        push!(out, s)
    end
    out
end

## Pythagorean triples: x² + y² = z²

# every solution is (k(m² - n²), 2kmn, k(m² + n²)) or that with x and y swapped, for
# integers k, m, n (some more than once): a primitive triple has one of x, y even, and the
# signs come from those of k, n and the order of m, n
function _dio_pythagorean(C, vars::Vector{Sym}, used::Vector{Int})
    (length(used) == 3 && length(C) == 3) || return nothing
    sq = Dict{Int,BigInt}()
    for (ev, c) in C
        (sum(ev) == 2 && count(!iszero, ev) == 1) || return nothing
        sq[findfirst(!iszero, ev)] = c
    end
    pos = [i for i in used if sq[i] == 1]
    neg = [i for i in used if sq[i] == -1]
    length(pos) == 1 && length(neg) == 2 && ((pos, neg) = (neg, pos))
    (length(pos) == 2 && length(neg) == 1) || return nothing
    C1, C2, C3 = Sym(:C1), Sym(:C2), Sym(:C3)
    a, b, h = expand(C3 * (C1^2 - C2^2)), 2C1 * C2 * C3, expand(C3 * (C1^2 + C2^2))
    out = Dict{Sym,Sym}[]
    for (u, w) in ((a, b), (b, a))
        s = Dict{Sym,Sym}(v => v for v in vars)
        s[vars[pos[1]]], s[vars[pos[2]]], s[vars[only(neg)]] = u, w, h
        push!(out, s)
    end
    out
end

## bounded: Σ p_i(x_i) = S, each p_i of even degree with a positive leading coefficient

# finitely many solutions (sums of squares, x⁴ + y⁴ = 97), by a search: each x_i where
# p_i(x_i) ≤ S - Σ_(j≠i) min p_j, the last unknown's value looked up
function _dio_bounded(C, vars::Vector{Sym}, used::Vector{Int})
    ps0 = Dict(i => Dict{Int,BigInt}() for i in used)
    f0 = big(0)
    for (ev, c) in C
        nz = findall(!iszero, ev)
        if isempty(nz)
            f0 = c
        elseif length(nz) == 1
            ps0[only(nz)][ev[only(nz)]] = c
        else
            return nothing                     # a mixed term
        end
    end
    degs = Dict(i => maximum(keys(ps0[i])) for i in used)
    all(i -> iseven(degs[i]), used) || return nothing
    sg = sign(ps0[used[1]][degs[used[1]]])
    all(i -> sign(ps0[i][degs[i]]) == sg, used) || return nothing
    # (one binding each: a reassigned capture is boxed)
    ps = sg < 0 ? Dict(i => Dict(k => -c for (k, c) in ps0[i]) for i in used) : ps0
    S = sg < 0 ? f0 : -f0
    pv(i, x) = sum(c * x^k for (k, c) in ps[i])
    # each p_i's least value over the integers: at an integer next to a real critical point,
    # within the Cauchy bound of p_i'
    mins = Dict{Int,BigInt}()
    for i in used
        d, lead = degs[i], ps[i][degs[i]]
        R0 = 1 + maximum((abs(k * c) for (k, c) in ps[i] if 0 < k < d); init = big(0)) ÷ (d * lead) + 1
        R0 > _DIO_MAX_SEARCH && _dio_err("a sum of powers with large coefficients")
        mins[i] = minimum(pv(i, x) for x in -R0:R0)
    end
    total = sum(values(mins))
    total > S && return Dict{Sym,Sym}[]
    vals = Dict{Int,Vector{Tuple{BigInt,BigInt}}}()     # (x, p_i(x)) with p_i(x) ≤ its budget
    for i in used
        d, lead = degs[i], ps[i][degs[i]]
        M = S - (total - mins[i])
        A = sum((abs(c) for (k, c) in ps[i] if k < d); init = big(0))
        R = (A + max(M, 0) + 1) ÷ lead + 2
        R > _DIO_MAX_SEARCH && _dio_err("a sum of powers equal to $S (|x| up to $R)")
        vals[i] = [(x, v) for x in -R:R for v in (pv(i, x),) if v <= M]
    end
    order = sort(used; by = i -> length(vals[i]))
    il = pop!(order)
    lookup = Dict{BigInt,Vector{BigInt}}()
    for (x, v) in vals[il]
        push!(get!(lookup, v, BigInt[]), x)
    end
    out = Dict{Sym,Sym}[]
    cur = Dict{Int,BigInt}()
    nodes = Ref(0)
    function search(k, rest)
        nodes[] += 1
        nodes[] > _DIO_MAX_SEARCH && _dio_err("a sum of powers equal to $S (too many candidates)")
        if k > length(order)
            for x in get(lookup, rest, BigInt[])
                s = Dict{Sym,Sym}(v => v for v in vars)
                for (j, w) in cur
                    s[vars[j]] = Sym(w)
                end
                s[vars[il]] = Sym(x)
                push!(out, s)
            end
            return
        end
        i = order[k]
        later = sum((mins[j] for j in order[(k + 1):end]); init = big(0)) + mins[il]
        for (x, v) in vals[i]
            v + later <= rest || continue
            cur[i] = x
            search(k + 1, rest - v)
        end
        delete!(cur, i)
    end
    search(1, S)
    sort!(out; by = s -> [Float64(N(s[vars[i]])) for i in used])
end

## binary quadratics

# the integer (x, y) with a x² + b xy + c y² + d x + e y + f = 0, irreducible over ℚ:
# points (integers) and families (expressions in C1)
function _dio_quadratic2(a::BigInt, b::BigInt, c::BigInt, d::BigInt, e::BigInt, f::BigInt)
    if iszero(a) && iszero(c)                  # b ≠ 0: (b x + e)(b y + d) = de - bf
        R = d * e - b * f
        iszero(R) && return Tuple{Sym,Sym}[]   # (reducible: not here)
        out = Tuple{Sym,Sym}[]
        for p in _dio_divisors(R)
            q = R ÷ p
            (iszero(mod(p - e, b)) && iszero(mod(q - d, b))) || continue
            push!(out, (Sym((p - e) ÷ b), Sym((q - d) ÷ b)))
        end
        return _dio_sorted(out)
    end
    if iszero(a)                               # c ≠ 0: the roles of x and y swapped
        return [(x, y) for (y, x) in _dio_quadratic2(c, b, a, e, d, f)]
    end
    D = b^2 - 4a * c
    iszero(D) && return _dio_parabolic(a, b, c, d, e, f)
    β = b * d - 2a * e
    K = β^2 - D * (d^2 - 4a * f)
    # (Y, X) back to (x, y): y = (Y - β)/D, x = (X - b y - d)/(2a), when integers
    back(Y, X) = (iszero(mod(Y - β, D)) && (y = (Y - β) ÷ D; iszero(mod(X - b * y - d, 2a)))) ?
                 ((X - b * y - d) ÷ (2a), y) : nothing
    pts = Tuple{BigInt,BigInt}[]
    addYX(Y, X) = (xy = back(Y, X); xy === nothing || push!(pts, xy))
    if iszero(K)                               # Y² = D X²: D not a square here, so X = Y = 0
        addYX(big(0), big(0))
    elseif D < 0                               # Y² + |D| X² = K: X bounded
        K < 0 && return Tuple{Sym,Sym}[]
        Xmax = isqrt(K ÷ -D)
        Xmax > _DIO_MAX_SEARCH && _dio_err("a quadratic with a large ellipse (|x| up to $Xmax)")
        for X in big(0):Xmax
            _check_deadline()
            Y2 = K + D * X^2
            Y = isqrt(Y2)
            Y^2 == Y2 || continue
            for sy in (iszero(Y) ? (1,) : (1, -1)), sx in (iszero(X) ? (1,) : (1, -1))
                addYX(sy * Y, sx * X)
            end
        end
    elseif (s = isqrt(D); s^2 == D)            # (Y - sX)(Y + sX) = K
        for p in _dio_divisors(K)
            q = K ÷ p
            (iseven(p + q) && iszero(mod(q - p, 2s))) || continue
            addYX((p + q) ÷ 2, (q - p) ÷ (2s))
        end
    else
        return _dio_pell_families(D, K, a, b, d, β)
    end
    _dio_sorted([(Sym(x), Sym(y)) for (x, y) in unique!(pts)])
end

_dio_sorted(ps) = sort!(unique!(ps); by = p -> (Float64(N(p[1])), Float64(N(p[2]))))

# the divisors of R ≠ 0, both signs
function _dio_divisors(R::BigInt)
    ds = divisors(abs(R))
    length(ds) > _DIO_MAX_SEARCH && _dio_err("a quadratic with $(length(ds)) divisor pairs")
    BigInt[ds; -ds]
end

# D = 0: a x² + b xy + c y² = k (u x + v y)², gcd(u, v) = 1 (a ≠ 0); with u t - v s = 1,
# w = u x + v y and z = s x + t y are coordinates over ℤ (x = t w - v z, y = -s w + u z)
# and the equation is k w² + h w + m z + f = 0, h = dt - es, m = eu - dv
function _dio_parabolic(a, b, c, d, e, f)
    k = sign(a) * gcd(a, c)
    u = isqrt(a ÷ k)
    v = sign(b) * isqrt(c ÷ k)
    _, α, β = gcdx(u, v)                       # α u + β v = 1
    t, s = α, -β
    h, m = d * t - e * s, e * u - d * v
    C1 = Sym(:C1)
    out = Tuple{Sym,Sym}[]
    if iszero(m)                               # k w² + h w + f = 0: lines z = C1
        Δ = h^2 - 4k * f
        Δ < 0 && return out
        r = isqrt(Δ)
        r^2 == Δ || return out
        for num in unique([-h + r, -h - r])
            iszero(mod(num, 2k)) || continue
            w = num ÷ (2k)
            push!(out, (Sym(t * w) - Sym(v) * C1, Sym(-s * w) + Sym(u) * C1))
        end
        return out
    end
    M = abs(m)
    M > _DIO_MAX_SEARCH && _dio_err("a parabolic quadratic with modulus $M")
    for r in big(0):(M - 1)
        _check_deadline()
        iszero(mod(k * r^2 + h * r + f, M)) || continue
        w = Sym(r) + Sym(M) * C1
        z = expand(-(Sym(k) * w^2 + Sym(h) * w + Sym(f)) / Sym(m))
        push!(out, (expand(Sym(t) * w - Sym(v) * z), expand(Sym(-s) * w + Sym(u) * z)))
    end
    out
end

## Pell-type: Y² - D X² = K, D > 0 not a square, K ≠ 0

# floor((P + √D)/Q) for D not a square (rD = isqrt(D))
_pqa_floor(P, Q, rD) = Q > 0 ? fld(P + rD, Q) : -(fld(P + rD, -Q) + 1)

# the least t, u > 0 with t² - D u² = 1, and the least with t² - D u² = -1 (or nothing),
# from the continued fraction of √D (its convergents at the ends of periods)
function _pell_units(D::BigInt)
    rD = isqrt(D)
    P, Q = big(0), big(1)
    G2, G1, B2, B1 = big(0), big(1), big(1), big(0)
    minus = nothing
    while true
        _check_deadline()
        q = _pqa_floor(P, Q, rD)
        G, B = q * G1 + G2, q * B1 + B2
        P = q * Q - P
        Q = (D - P^2) ÷ Q
        if Q == 1
            nrm = G^2 - D * B^2
            nrm == 1 && return (G, B), minus
            nrm == -1 && minus === nothing && (minus = (G, B))
        end
        G2, G1, B2, B1 = G1, G, B1, B
    end
end

# fundamental solutions of x² - D y² = N (N ≠ 0), one in each class, by the
# Lagrange–Matthews–Mollin algorithm: for f² | N, m = N/f², and z² ≡ D (mod |m|) with
# -|m|/2 < z ≤ |m|/2, the continued fraction of (z + √D)/|m| up to the first Q_i = ±1;
# its convergent (r, s) has r² - D s² = ±m
function _pell_fundamental(D::BigInt, N::BigInt, unit1, unitm1)
    rD = isqrt(D)
    out = Tuple{BigInt,BigInt}[]
    for f in big(1):isqrt(abs(N))
        iszero(mod(N, f^2)) || continue
        m = N ÷ f^2
        am = abs(m)
        am > _DIO_MAX_SEARCH && _dio_err("a Pell-type quadratic with x² - $(D)y² = $N")
        for z in (fld(-am, 2) + 1):fld(am, 2)
            _check_deadline()
            iszero(mod(z^2 - D, am)) || continue
            P, Q = big(z), am
            G2, G1, B2, B1 = -big(z), am, big(1), big(0)
            seen = Set{Tuple{BigInt,BigInt}}()
            while (P, Q) ∉ seen
                push!(seen, (P, Q))
                q = _pqa_floor(P, Q, rD)
                G, B = q * G1 + G2, q * B1 + B2
                P = q * Q - P
                Q = (D - P^2) ÷ Q
                if abs(Q) == 1
                    nrm = G^2 - D * B^2
                    if nrm == m
                        push!(out, (f * G, f * B))
                    elseif nrm == -m && unitm1 !== nothing
                        t, u = unitm1
                        push!(out, (f * (G * t + B * u * D), f * (G * u + B * t)))
                    end
                    break
                end
                G2, G1, B2, B1 = G1, G, B1, B
            end
        end
    end
    out
end

# the families: ±(Y0 + X0√D)(t + u√D)^n over n ∈ ℤ for each fundamental (Y0, X0), the n
# with integer x and y periodic (period T modulo 2aD): for each good residue r, the
# family (Y_r + X_r√D) ((t + u√D)^T)^C1
function _dio_pell_families(D, K, a, b, d, β)
    unit1, unitm1 = _pell_units(D)
    t, u = unit1
    M = abs(2a * D)
    mul(p, q) = (p[1] * q[1] + D * p[2] * q[2], p[1] * q[2] + p[2] * q[1])   # (Y + X√D)(Y' + X'√D)
    ok(p) = iszero(mod(p[1] - β, D)) && iszero(mod(p[2] - b * ((p[1] - β) ÷ D) - d, 2a))
    C1 = Sym(:C1)
    sD = sqrt(Sym(D))
    out = Tuple{Sym,Sym}[]
    for (Y0, X0) in _pell_fundamental(D, K, unit1, unitm1), σ in (1, -1)
        α = (σ * Y0, σ * X0)
        # the period of α εⁿ modulo M
        start = (mod(α[1], M), mod(α[2], M))
        p = α
        orbit = [α]
        while true
            _check_deadline()
            p = mul(p, unit1)
            (mod(p[1], M), mod(p[2], M)) == start && break
            push!(orbit, p)
            length(orbit) > _DIO_MAX_SEARCH && _dio_err("a Pell-type quadratic with a long period")
        end
        # the good residues: periodic with the least period T0 dividing T (all good: T0 = 1,
        # one family through every power of the unit)
        good = ok.(orbit)
        any(good) || continue
        T = length(orbit)
        T0 = findfirst(q -> T % q == 0 && all(r -> good[r] == good[mod1(r, q)], 1:T), 1:T)
        E = (big(1), big(0))
        for _ in 1:T0
            E = mul(E, unit1)
        end
        U, V = E
        for (pr, g) in zip(orbit[1:T0], good[1:T0])
            g || continue
            Yr, Xr = pr
            P1 = (Sym(Yr) + Sym(Xr) * sD) * (Sym(U) + Sym(V) * sD)^C1
            P2 = (Sym(Yr) - Sym(Xr) * sD) * (Sym(U) - Sym(V) * sD)^C1
            Y = (P1 + P2) / 2
            X = (P1 - P2) / (2sD)
            y = (Y - Sym(β)) / Sym(D)
            x = (X - Sym(b) * y - Sym(d)) / Sym(2a)
            push!(out, (expand(x), expand(y)))
        end
    end
    out
end
