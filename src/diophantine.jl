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
#     a x² + c y² + f (b = d = e = 0, f ≠ 0) is taken as (a x)² - (-ac) y² = -a f instead
#     (or with x and y exchanged when |c| < |a|): the unit of -ac, not of D = -4ac, which
#     may be its square and split each family in two (x² - 3y² = 1: (2 + √3)ⁿ, two
#     families, not four in (7 + 4√3)ⁿ).
# A family's parameter is C1 (as for linear systems). Other forms are an error, not the
# real solutions (a family x = √(25 - y²) is not integer solutions).

const _DIO_MAX_SEARCH = 10^7     # beyond this many candidates a search is an error

# The way back from a Pell-type (Y, X) to the unknowns: x = (αx Y + βx X + γx)/δx and
# y = (αy Y + βy X + γy)/δy, integers or not
struct _PellBack
    cx::NTuple{4,BigInt}        # (αx, βx, γx, δx)
    cy::NTuple{4,BigInt}
end
_pb_num(c, Y, X) = c[1] * Y + c[2] * X + c[3]
_pb_ok(B::_PellBack, Y, X) = iszero(mod(_pb_num(B.cx, Y, X), B.cx[4])) && iszero(mod(_pb_num(B.cy, Y, X), B.cy[4]))
_pb_xy(B::_PellBack, Y, X) = (_pb_num(B.cx, Y, X) ÷ B.cx[4], _pb_num(B.cy, Y, X) ÷ B.cy[4])
_pb_sym(c, Y::Sym, X::Sym) = (Sym(c[1]) * Y + Sym(c[2]) * X + Sym(c[3])) / Sym(c[4])
# the general change of unknowns: y = (Y - β)/D, x = (X - b y - d)/(2a) = (D X - b Y + bβ - dD)/(2aD)
_pb_general(D, a, b, d, β) = _PellBack((-b, D, b * β - d * D, 2a * D), (big(1), big(0), -β, D))

# A Pell-type family's data, for narrowing it by facts: the members are (Y, X) = pr·Eⁿ in
# Y + X√D (n ∈ ℤ; E of norm 1), and x, y from them by back; xe, ye are the family's
# expressions in C1 (n = C1)
struct _PellFam
    D::BigInt
    back::_PellBack
    pr::Tuple{BigInt,BigInt}
    E::Tuple{BigInt,BigInt}
    xe::Sym
    ye::Sym
end

# the Pell families built while solving, for _int_narrow (nothing: not recorded)
const _PELL_REG = ScopedValue{Union{Nothing,Vector{_PellFam}}}(nothing)

# An integer family cut by facts into a ray (or a set with conditions): the unknowns'
# values in the integer parameters `params`, which satisfy `conds`
struct _IntFam
    vals::Dict{Sym,Sym}
    params::Vector{Sym}
    conds::Vector{Relation}
end

# where solveset collects the rays (nothing: solve, which raises an error on one)
const _INT_RAYS = ScopedValue{Union{Nothing,Vector{_IntFam}}}(nothing)

# is u a polynomial in the vars (any coefficients)?
_ispoly_in_vars(u::Sym, vars::Vector{Sym}) = try
    Poly{Sym}(u, vars); true
catch err
    err isa ArgumentError || rethrow()
    false
end

const _DIO_FAMILY_MSG = "solve: the integer solutions of this system are not implemented"
const _INT_RAY_MSG = "solve: with these facts the integer solutions are a family cut to a ray (n ≥ k) or by inequalities, which solve does not write; SymJ.solveset(eqs, vars; domain = ℤ, assume = (…)) gives them"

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
    if iszero(b) && iszero(d) && iszero(e) && !iszero(f) && D > 0 && (s = isqrt(D); s^2 != D)
        # a x² + c y² = -f as (a x)² - (-ac) y² = -a f, Y = a x, X = y (or x and y exchanged)
        B = abs(a) <= abs(c) ? _PellBack((big(1), big(0), big(0), a), (big(0), big(1), big(0), big(1))) :
                               _PellBack((big(0), big(1), big(0), big(1)), (big(1), big(0), big(0), c))
        return _dio_pell_families(-a * c, abs(a) <= abs(c) ? -a * f : -c * f, B)
    end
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
        return _dio_pell_families(D, K, _pb_general(D, a, b, d, β))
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

# the families of Y² - D X² = K: ±(Y0 + X0√D)(t + u√D)^n over n ∈ ℤ for each fundamental
# (Y0, X0), the n with integer x and y (by back) periodic (period T modulo back's
# denominators): for each good residue r, the family (Y_r + X_r√D) ((t + u√D)^T)^C1
function _dio_pell_families(D, K, back::_PellBack)
    unit1, unitm1 = _pell_units(D)
    t, u = unit1
    M = abs(lcm(back.cx[4], back.cy[4]))
    mul(p, q) = (p[1] * q[1] + D * p[2] * q[2], p[1] * q[2] + p[2] * q[1])   # (Y + X√D)(Y' + X'√D)
    ok(p) = _pb_ok(back, p[1], p[2])
    C1 = Sym(:C1)
    sD = sqrt(Sym(D))
    out = Tuple{Sym,Sym}[]
    inv1 = (t, -u)
    pmag(p) = abs(p[1]) + abs(p[2])
    for (Y0, X0) in _pell_fundamental(D, K, unit1, unitm1), σ in (1, -1)
        α = (σ * Y0, σ * X0)
        # the class's least member as the start: (1, 0) for K = 1, not the unit itself
        # (the same family, written without an extra factor)
        for w in (inv1, unit1)
            while pmag(mul(α, w)) < pmag(α)
                α = mul(α, w)
            end
        end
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
            xe, ye = expand(_pb_sym(back.cx, Y, X)), expand(_pb_sym(back.cy, Y, X))
            push!(out, (xe, ye))
            reg = _PELL_REG[]
            reg === nothing || push!(reg, _PellFam(D, back, (Yr, Xr), E, xe, ye))
        end
    end
    out
end

## integer families narrowed by the facts

# A family of integer unknowns (values in integer parameters: free unknowns or C1, C2, …)
# against the sets the facts give the unknowns (x ≫ 0, 0 ≦ y ≦ 9): solve's dicts (the
# family itself when the facts do not cut it; its points) and _IntFam rays, the family
# with conditions on its parameters. x + y = 10 with x, y > 0 is (1, 9), …, (9, 1); with
# x > 0 alone, the family with y ≤ 9.
# a family's parameters in a fixed order: free unknowns as the unknowns are given, then
# C1, C2, … by number (`_named`'s canonical order differs between Julia versions)
function _int_param_order!(P::Vector{Sym}, vars::Vector{Sym})
    key(q) = (i = findfirst(v -> _eq(v, q), vars); i === nothing ?
              (1, something(tryparse(Int, string(q)[2:end]), typemax(Int)), string(q)) : (0, i, ""))
    sort!(P; by = key)
end

function _int_narrow(s::AbstractDict, vars::Vector{Sym}, A)
    asis = Any[s]
    all(v -> get(A.dom, v, _CR) <= _ZR, vars) || return asis
    # the unknowns with constant values against their domains and sets (x = 12 with
    # x ≦ 5, x = -3/4: no members)
    _system_sol_ok(s, vars, A) || return Any[]
    any(v -> haskey(A.sets, v), vars) || return asis
    vals = Dict{Sym,Sym}(v => Sym(get(s, v, v)) for v in vars)
    isfree(q) = any(v -> _eq(q, v) && _eq(vals[v], v), vars) || occursin(r"^C\d+$", string(q))
    P = Sym[]
    for v in vars, q in _named(vals[v])
        isfree(q) || return asis                       # (another symbol: a parameter)
        any(p -> _eq(p, q), P) || push!(P, q)
    end
    _int_param_order!(P, vars)
    isempty(P) && return asis
    T = typeof(s)
    point(pt) = T(k => expand(subs(vals[k], (P[i] => Sym(pt[i]) for i in eachindex(P))...)) for k in vars)
    ray(conds) = _IntFam(vals, P, conds)
    if !all(w -> all(p -> _ispoly_in(w, p), P), values(vals))
        r = length(P) == 1 ? _int_pell(vals, vars, only(P), A) : nothing
        r === nothing && return asis
        r === :whole && return asis
        pts, rays = r
        return Any[Any[T(k => w[k] for k in vars) for w in pts]; Any[ray(c) for c in rays]]
    end
    if length(P) == 1
        r = _int_rays1(vals, vars, only(P), A)
        (r === nothing || r === :whole) && return asis
        pts, rays = r
        return Any[Any[point([n]) for n in pts]; Any[ray(c) for c in rays]]
    end
    pts = _int_pointsk(vals, vars, P, A)
    pts === nothing && return asis
    pts isa Vector && return Any[point(pt) for pt in pts]
    # unbounded (or too many points): the facts themselves as the conditions
    conds = Relation[]
    for v in vars
        S = get(A.sets, v, nothing)
        (S === nothing || !_hassymbol(vals[v])) && continue
        I = only(S.intervals)
        I.lo === nothing || push!(conds, Relation(I.lclosed ? :ge : :gt, vals[v], I.lo))
        I.hi === nothing || push!(conds, Relation(I.rclosed ? :le : :lt, vals[v], I.hi))
    end
    Any[ray(conds)]
end

# the integers in an interval, as (first, last), nothing for an unbounded end
function _int_ends(I::SymInterval)
    lo = I.lo === nothing ? nothing : (c = ceil(BigInt, I.lo); !I.lclosed && iszero(expand(Sym(c) - I.lo)) ? c + 1 : c)
    hi = I.hi === nothing ? nothing : (c = floor(BigInt, I.hi); !I.rclosed && iszero(expand(Sym(c) - I.hi)) ? c - 1 : c)
    lo, hi
end

# one parameter p, values polynomial in it: the set where every unknown's value is in its
# set, through _set_where; its bounded pieces as points (or as conditions when there are
# too many), its unbounded ones as rays p ≥ k, p ≤ k. :whole when it is every p; nothing
# when a set can't be found.
function _int_rays1(vals, vars, p::Sym, A)
    T = SymSet([SymInterval(nothing, nothing, false, false)], p)
    for v in vars
        S = get(A.sets, v, nothing)
        w = vals[v]
        (S === nothing || !has(w, p)) && continue
        U = try
            reduce(union, (_set_where(w, I, p) for I in S.intervals); init = SymSet(SymInterval[], p))
        catch err
            err isa ArgumentError || rethrow()
            return nothing
        end
        T = intersect(T, U)
    end
    length(T.intervals) == 1 && (I = only(T.intervals); I.lo === nothing && I.hi === nothing) && return :whole
    pts = BigInt[]
    rays = Vector{Relation}[]
    for I in T.intervals
        lo, hi = _int_ends(I)
        if lo !== nothing && hi !== nothing
            lo > hi && continue
            if hi - lo + length(pts) > _DIO_MAX_SEARCH
                push!(rays, [Relation(:ge, p, Sym(lo)), Relation(:le, p, Sym(hi))])
            else
                append!(pts, (n for n in lo:hi if Sym(n) in T))
            end
        elseif lo !== nothing
            push!(rays, [Relation(:ge, p, Sym(lo))])
        elseif hi !== nothing
            push!(rays, [Relation(:le, p, Sym(hi))])
        end
    end
    pts, rays
end

# A Pell-type family (registered in _PELL_REG) cut by facts on its two unknowns: the n
# where each fact holds are finitely many exceptions and up to two rays, as the members'
# values grow like ±P Eⁿ at +∞ and ±P' E⁻ⁿ at -∞ (P = Y₀ + X₀√D, P' its conjugate).
# Beyond a threshold K, found from those terms, each fact holds or fails for good; the
# n in [-K, K] are checked exactly. Returns (points, rays), :whole, or nothing.
function _int_pell(vals, vars, p::Sym, A)
    reg = _PELL_REG[]
    reg === nothing && return nothing
    e = nothing
    ux = uy = nothing
    for f in reg, u in vars, w in vars
        u === w && continue
        if _eq(vals[u], f.xe) && _eq(vals[w], f.ye)
            e, ux, uy = f, u, w
            break
        end
    end
    e === nothing && return nothing
    # the other unknowns are constants; one outside its set: no members
    for v in vars
        (v === ux || v === uy) && continue
        _hassymbol(vals[v]) && return nothing
        S = get(A.sets, v, nothing)
        S === nothing || Sym(vals[v]) in S || return (BigInt[], Vector{Relation}[])
    end
    D, back = e.D, e.back
    U, V = e.E
    mul(q, r) = (q[1] * r[1] + D * q[2] * r[2], q[1] * r[2] + q[2] * r[1])
    Einv = (U, -V)                                     # (norm 1)
    cache = Dict{BigInt,Tuple{BigInt,BigInt}}(big(0) => e.pr)
    function member(n::BigInt)
        haskey(cache, n) && return cache[n]
        q = n > 0 ? mul(member(n - 1), e.E) : mul(member(n + 1), Einv)
        cache[n] = q
        q
    end
    xy(n) = (q = member(n); _pb_xy(back, q[1], q[2]))
    Sx, Sy = get(A.sets, ux, nothing), get(A.sets, uy, nothing)
    inS(S, v) = S === nothing || Sym(v) in S
    holds(n) = (q = xy(n); inS(Sx, q[1]) && inS(Sy, q[2]))
    # value = c0 + cY Y + cX X, from back
    coef(c) = (BigFloat(c[1]) / c[4], BigFloat(c[2]) / c[4], BigFloat(c[3]) / c[4])
    setprecision(BigFloat, 256) do
        sD = sqrt(BigFloat(D))
        Pp = BigFloat(e.pr[1]) + BigFloat(e.pr[2]) * sD
        Pm = BigFloat(e.pr[1]) - BigFloat(e.pr[2]) * sD
        Ef = BigFloat(U) + BigFloat(V) * sD
        K = 0
        tailP = tailM = true
        for (S, (cY, cX, c0)) in ((Sy, coef(back.cy)), (Sx, coef(back.cx)))
            S === nothing && continue
            B = maximum((abs(Float64(N(z))) for I in S.intervals for z in (I.lo, I.hi) if z !== nothing); init = 0.0)
            for (dom, sub, plus) in (((cY + cX / sD) * Pp, (cY - cX / sD) * Pm, true), ((cY - cX / sD) * Pm, (cY + cX / sD) * Pp, false))
                rhs = 2 * (abs(c0) + abs(sub) / 2 + B + 1)
                k = abs(dom) / 2 >= rhs ? 0 : ceil(Int, log(rhs / (abs(dom) / 2)) / log(Ef)) + 1
                K = max(K, k)
                # for large n the value has dom's sign and is past every finite end of S
                good = dom > 0 ? S.intervals[end].hi === nothing : S.intervals[1].lo === nothing
                plus ? (tailP &= good) : (tailM &= good)
            end
        end
        K > 10^6 && return nothing
        Kb = big(K)
        hiend = Kb + 1                                 # rays: n ≥ hiend, n ≤ loend
        if tailP
            while hiend - 1 >= -Kb && holds(hiend - 1)
                hiend -= 1
            end
        end
        loend = -Kb - 1
        if tailM
            top = tailP ? hiend - 1 : Kb
            while loend + 1 <= top && holds(loend + 1)
                loend += 1
            end
        end
        tailP && tailM && loend >= hiend - 1 && return :whole
        # the points as values (from the recurrence, not the closed form)
        pts = Dict{Sym,Sym}[]
        for n in (tailM ? loend + 1 : -Kb):(tailP ? hiend - 1 : Kb)
            holds(n) || continue
            x, y = xy(n)
            push!(pts, Dict{Sym,Sym}(v => (v === ux ? Sym(x) : v === uy ? Sym(y) : vals[v]) for v in vars))
        end
        rays = Vector{Relation}[]
        tailP && push!(rays, [Relation(:ge, p, Sym(hiend))])
        tailM && push!(rays, [Relation(:le, p, Sym(loend))])
        (pts, rays)
    end
end

# several parameters, every value affine: the facts as a·p ≤ b (or <), each parameter's
# range by Fourier–Motzkin elimination of the later ones, the points by a search within
# them. :unbounded when a range is unbounded (or the points too many); nothing when a
# value is not affine, a set not one interval or an end not rational
function _int_pointsk(vals, vars, P::Vector{Sym}, A)
    k = length(P)
    cons = Tuple{Vector{Rational{BigInt}},Rational{BigInt},Bool}[]      # (a, b, strict)
    for v in vars
        S = get(A.sets, v, nothing)
        S === nothing && continue
        length(S.intervals) == 1 || return nothing
        I = only(S.intervals)
        w = vals[v]
        w0 = subs(w, (p => ZERO for p in P)...)
        cs = [subs(w, (q => (_eq(q, p) ? ONE : ZERO) for q in P)...) - w0 for p in P]
        iszero(expand(w - w0 - sum(c * p for (c, p) in zip(cs, P)))) || return nothing
        all(c -> c.kind == NUMBER && _isrational(c, Assumptions()) === true, [w0; cs]) || return nothing
        a = Rational{BigInt}[_rat(c.num) for c in cs]
        c0 = _rat(w0.num)
        for (e, upper, closed) in ((I.hi, true, I.rclosed), (I.lo, false, I.lclosed))
            e === nothing && continue
            (e.kind == NUMBER && _isrational(e, Assumptions()) === true) || return nothing
            b = _rat(e.num) - c0
            upper ? push!(cons, (a, b, !closed)) : push!(cons, (-a, -b, !closed))   # a·p ≤ b
        end
    end
    # the systems with p_(j+1), …, p_k eliminated, j = k down to 1
    sys = Vector{typeof(cons)}(undef, k)
    sys[k] = cons
    for j in k:-1:2
        cur = sys[j]
        pos = [c for c in cur if c[1][j] > 0]
        neg = [c for c in cur if c[1][j] < 0]
        nxt = [c for c in cur if iszero(c[1][j])]
        length(pos) * length(neg) > 10^4 && return :unbounded
        for (a1, b1, s1) in pos, (a2, b2, s2) in neg
            λ, μ = -a2[j], a1[j]
            push!(nxt, (λ .* a1 .+ μ .* a2, λ * b1 + μ * b2, s1 || s2))
        end
        sys[j - 1] = nxt
    end
    # p_j's bounds given p_1, …, p_(j-1): from sys[j], its other entries fixed
    function range_of(j, fixed)
        lo, hi = nothing, nothing
        for (a, b, st) in sys[j]
            iszero(a[j]) && continue
            any(i -> i > j && !iszero(a[i]), eachindex(a)) && continue
            r = (b - sum((a[i] * fixed[i] for i in 1:(j - 1)); init = zero(Rational{BigInt}))) / a[j]
            if a[j] > 0
                h = st && isinteger(r) ? numerator(r) - 1 : floor(BigInt, r)
                hi = hi === nothing ? h : min(hi, h)
            else
                l = st && isinteger(r) ? numerator(r) + 1 : ceil(BigInt, r)
                lo = lo === nothing ? l : max(lo, l)
            end
        end
        lo, hi
    end
    pts = Vector{BigInt}[]
    nodes = Ref(0)
    function search(fixed)
        j = length(fixed) + 1
        if j > k
            push!(pts, copy(fixed))
            return true
        end
        lo, hi = range_of(j, fixed)
        (lo === nothing || hi === nothing) && return false
        for n in lo:hi
            nodes[] += 1
            nodes[] > _DIO_MAX_SEARCH && return false
            push!(fixed, n)
            ok = search(fixed)
            pop!(fixed)
            ok || return false
        end
        true
    end
    search(BigInt[]) || return :unbounded
    pts
end
