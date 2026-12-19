# Factoring over an algebraic extension of the rationals, K = ℚ(α) with α a root of a
# monic irreducible m(t) over ℚ: ℚ(i), ℚ(√2), ... (factor's `extension` keyword). _Ext is
# the coefficient domain: the generators, m, and K's arithmetic on polynomials.
#
# A polynomial over K is an ordinary Poly{SymNumber} whose last generator t stands for α,
# kept of degree less than deg m in t (reduced by m). So K[X] needs only the arithmetic
# of rational polynomials, and the fast gcd and factoring over ℚ are at hand.
#
# For a quadratic m = t² - d (`conj`), a + bt ↦ a - bt is the conjugate, the norm
# N(p) = p p̄ is free of t, and dividing by c is multiplying by c̄ and dividing by N(c)
# over ℚ. In general the inverse of an element of K is a linear system over ℚ, a
# polynomial is divided by one with leading coefficient 1 term by term, and the norm is
# the determinant of the multiplication by the polynomial.
#
# Factoring is Trager's method. For squarefree f, the variables are shifted, x_k → x_k -
# s k α, until the norm g of the shifted f is squarefree over ℚ. Then g's irreducible
# factors over ℚ (the existing factor) are the norms of f's irreducible factors over K,
# and each of those is the gcd over K of the shifted f with a factor of g, shifted back.
# The gcd over K is computed from its images modulo primes (_kgcd_modular).

struct _Ext
    G::Vector{Sym}             # the generators: x_1, …, x_n, t
    ti::Int                    # t's index (the last)
    t::Poly{SymNumber}
    T::Poly{SymNumber}         # m(t), monic
    n::Int                     # its degree
    conj::Bool                 # m = t² - d, and the arithmetic by conjugates
end
# m by its coefficients, the constant first, the last 1 (conj = false: the general
# arithmetic for a quadratic too, as the tests compare)
function _Ext(G::Vector{Sym}, m::Vector{SymNumber}; conj::Bool = length(m) == 3 && iszero(m[2]))
    t = G[end]
    T = Poly{SymNumber}(sum(Sym(m[k]) * t^(k - 1) for k in eachindex(m)), G)
    _Ext(G, length(G), Poly{SymNumber}(t, G), T, length(m) - 1, conj)
end
_Ext(G::Vector{Sym}, d::SymNumber) = _Ext(G, SymNumber[-d, N0, N1])

_kred(E::_Ext, p::Poly) = iszero(p) ? p : divrem(p, E.T)[2]
_kmul(E::_Ext, a::Poly, b::Poly) = _kred(E, a * b)
_kconj(E::_Ext, a::Poly) = a - Poly{SymNumber}(Sym(2), E.G) * E.t * diff(a, E.G[E.ti])
# the norm, up to sign: free of t
_knorm(E::_Ext, a::Poly) = E.conj ? _kmul(E, a, _kconj(E, a)) : _knorm_det(E, a)

# p's coefficients at 1, t, …, t^(n-1): polynomials free of t
function _ktcoeffs(E::_Ext, p::Poly{C}) where {C}
    ng = length(p.gens)
    clear = ~(eltype(p.monos)(_fieldmask(p.layout, E.ti)) << _shift(p.layout, ng, E.ti))
    ms = [eltype(p.monos)[] for _ in 1:E.n]
    cs = [C[] for _ in 1:E.n]
    for (m, c) in zip(p.monos, p.coefs)
        k = _exponent(m, p.layout, ng, E.ti) + 1
        push!(ms[k], m & clear)
        push!(cs[k], c)
    end
    [Poly{C}(p.gens, p.layout, ms[k], cs[k]) for k in 1:E.n]
end
# the norm of a: the determinant of the multiplication by a on K[X]'s basis 1, t, …,
# t^(n-1) (the columns are a, a t, …), by fraction-free elimination. (The resultant of a
# and m in t is the same polynomial, but resultant's methods are made for two large
# polynomials: minutes here.)
function _knorm_det(E::_Ext, a::Poly{C}) where {C}
    n = E.n
    M = Matrix{Poly{C}}(undef, n, n)
    at = a
    for j in 1:n
        M[:, j] = _ktcoeffs(E, at)
        j < n && (at = _kmul(E, at, E.t))
    end
    prev, neg = one(a), false
    for k in 1:(n-1)
        _check_deadline()
        if iszero(M[k, k])
            i = findfirst(i -> !iszero(M[i, k]), (k+1):n)
            i === nothing && return zero(a)
            M[[k, k + i], :] = M[[k + i, k], :]
            neg = !neg
        end
        for i in (k+1):n, j in (k+1):n
            M[i, j] = divexact(M[i, j] * M[k, k] - M[i, k] * M[k, j], prev)
        end
        prev = M[k, k]
    end
    neg ? -M[n, n] : M[n, n]
end
function _kdiv(E::_Ext, a::Poly, c::Poly)
    E.conj && return divexact(_kmul(E, a, _kconj(E, c)), _knorm(E, c))
    _kisconst(E, c) && return _kmul(E, a, _kinv(E, c))
    ok, q = _kdivides(E, a, c)
    ok || throw(ArgumentError("division is not exact"))
    q
end
# a = c q in K[X]? (ok, q)
function _kdivides(E::_Ext, a::Poly, c::Poly)
    E.conj && return divides(_kmul(E, a, _kconj(E, c)), _knorm(E, c))
    _kisconst(E, c) && return true, _kmul(E, a, _kinv(E, c))
    li = _kinv(E, _klead(E, c))
    ok, q = _kdivides_monic(E, a, _kmul(E, c, li))
    ok, ok ? _kmul(E, q, li) : q
end
# no x_k in p: an element of K
_kisconst(E::_Ext, p::Poly) = all(i -> _deg_in_all(p, i) == 0, 1:(E.ti-1))

# an element of K (no x_k, reduced) as its n rational coordinates on 1, t, …, t^(n-1)
function _kvec(E::_Ext, c::Poly)
    v = zeros(Rational{BigInt}, E.n)
    for (m, q) in zip(c.monos, c.coefs)
        v[_exponent(m, c.layout, length(c.gens), E.ti)+1] = _numerator(q) // _denominator(q)
    end
    v
end
# m's coefficients, the constant first (the last 1)
function _kvec_T(E::_Ext)
    v = zeros(SymNumber, E.n + 1)
    for (m, q) in zip(E.T.monos, E.T.coefs)
        v[_exponent(m, E.T.layout, length(E.T.gens), E.ti)+1] = q
    end
    v
end
# 1/c for c ≠ 0 in K: c y = 1 as a linear system in y's coordinates (the columns of the
# matrix are c, c t, …, c t^(n-1)), by elimination over ℚ
function _kinv(E::_Ext, c::Poly)
    n = E.n
    M = Matrix{Rational{BigInt}}(undef, n, n)
    ct = c
    for j in 1:n
        M[:, j] = _kvec(E, ct)
        ct = _kmul(E, ct, E.t)
    end
    e1 = zeros(Rational{BigInt}, n, 1)
    e1[1, 1] = 1
    y = _rat_solve(M, e1)
    t = E.G[E.ti]
    Poly{SymNumber}(sum(Sym(SymNumber(y[k, 1])) * t^(k - 1) for k in 1:n), E.G)
end
# A⁻¹B over ℚ by elimination (A square; a singular A is a DivideError)
function _rat_solve(A::Matrix{Rational{BigInt}}, B::Matrix{Rational{BigInt}})
    n = size(A, 1)
    M = hcat(A, B)
    for j in 1:n
        k = findfirst(i -> !iszero(M[i, j]), j:n)
        k === nothing && throw(DivideError())
        k += j - 1
        k == j || (M[[j, k], :] = M[[k, j], :])
        M[j, :] ./= M[j, j]
        for i in 1:n
            (i == j || iszero(M[i, j])) && continue
            M[i, :] .-= M[i, j] .* M[j, :]
        end
    end
    M[:, (n+1):end]
end

# the terms of p with its leading monomial in the x_k: L(t) x^e (they come first, t
# being the last generator), and e
function _kleadterm(E::_Ext, p::Poly{C}) where {C}
    n = length(p.gens)
    clear = ~(eltype(p.monos)(_fieldmask(p.layout, E.ti)) << _shift(p.layout, n, E.ti))
    k = 1
    while k < length(p.monos) && p.monos[k+1] & clear == p.monos[1] & clear
        k += 1
    end
    Poly{C}(p.gens, p.layout, p.monos[1:k], p.coefs[1:k]), [_exponent(p.monos[1], p.layout, n, i) for i in 1:(E.ti-1)]
end
# a = c q + r for c with leading coefficient 1: the division of polynomials in the x_k,
# K's arithmetic on the coefficients, until r's leading monomial is not a multiple of
# c's (with one x: deg r < deg c). (q, r)
function _kdivrem_monic(E::_Ext, a::Poly, c::Poly)
    lc, ec = _kleadterm(E, c)
    q, r = zero(a), a
    while !iszero(r)
        _check_deadline()
        lr, er = _kleadterm(E, r)
        all(er .>= ec) || break
        u = divexact(lr, lc)
        q += u
        r -= _kmul(E, u, c)
    end
    q, r
end
_kdivides_monic(E::_Ext, a::Poly, c::Poly) = ((q, r) = _kdivrem_monic(E, a, c); (iszero(r), q))
# the same for any c ≠ 0 (not a constant of K)
function _kdivrem(E::_Ext, a::Poly, c::Poly)
    li = _kinv(E, _klead(E, c))
    q, r = _kdivrem_monic(E, a, _kmul(E, c, li))
    _kmul(E, q, li), r
end
# a⁻¹ modulo m in K[x], for coprime a and m in one x (extended Euclid)
function _kinvmod(E::_Ext, a::Poly, m::Poly)
    r0, r1 = m, _kdivrem(E, a, m)[2]
    t0, t1 = zero(a), one(a)
    while !iszero(r1)
        _kisconst(E, r1) && return _kmul(E, t1, _kinv(E, r1))
        q, r = _kdivrem(E, r0, r1)
        r0, r1 = r1, r
        t0, t1 = t1, t0 - _kmul(E, q, t1)
    end
    throw(ArgumentError("not coprime"))
end

# the coefficient in K of p's leading monomial in the x_k (lex)
function _klead(E::_Ext, p::Poly)
    L = p
    for i in 1:(E.ti-1)
        L = _lc_in(L, i)
    end
    L
end
# p times the unit of K that makes its leading coefficient a positive integer and its
# coefficients integers without a common factor
_knormal(E::_Ext, p::Poly) = iszero(p) ? p : _integer_scaled(_kdiv(E, p, _klead(E, p)))

function _kcontent(E::_Ext, p::Poly, i::Int)
    g = zero(p)
    for c in _coeffs_in(p, i)
        g = _kgcd_prs(E, g, c)
        _kisconst(E, g) && break
    end
    g
end
_kprimpart(E::_Ext, p::Poly, i::Int) = (c = _kcontent(E, p, i); _knormal(E, _kisconst(E, c) ? p : _kdiv(E, p, c)))

# pseudo-remainder of a by b in x_i (the generators before i absent)
function _kprem(E::_Ext, a::Poly, b::Poly, i::Int)
    db, lcb = _deg_in(b, i), _lc_in(b, i)
    r = a
    while !iszero(r) && (dr = _deg_in(r, i)) >= db
        _check_deadline()
        r = _kmul(E, lcb, r) - _kmul(E, _lc_in(r, i), b * Poly{SymNumber}(E.G[i]^(dr - db), E.G))
    end
    r
end

# gcd in K[X], normalized (_knormal), by images modulo primes. For a prime p where m has
# n = deg m distinct roots r_1, …, r_n, the maps α ↦ r_j take K[X] onto Z_p[X] n times,
# and the gcd's images are ordinary gcds modulo p: modgcd.jl's _pgcd (Brown's algorithm,
# or Zippel's sparse interpolation). With the gcd's leading coefficient 1 in K, a
# coefficient Σ c_k α^k has the images Σ c_k r_j^k, which give the c_k modulo p (a
# Vandermonde system); the Chinese remainder theorem over several primes and rational
# reconstruction give them in ℚ. The candidate is checked by division. (The remainder
# sequence took over a minute from three variables on; these take milliseconds.)
function _kgcd(E::_Ext, a::Poly, b::Poly)
    iszero(a) && return _knormal(E, b)
    iszero(b) && return _knormal(E, a)
    (_kisconst(E, a) || _kisconst(E, b)) && return one(a)
    g = _kgcd_modular(E, a, b)
    g === nothing ? _kgcd_prs(E, a, b) : g
end

# n/m ≡ x (mod M) with |n|, m ≤ √(M/2), or nothing
function _rational_reconstruct(x::BigInt, M::BigInt)
    B = isqrt(M >> 1)
    r0, r1, t0, t1 = M, mod(x, M), big(0), big(1)
    while r1 > B
        q = r0 ÷ r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    end
    (iszero(t1) || abs(t1) > B || gcd(r1, t1) != 1) && return nothing
    t1 < 0 ? (-r1) // (-t1) : r1 // t1
end

# a rational number modulo p (p not dividing its denominator)
_modq(c::SymNumber, p::Int) = Int(mod(mod(_numerator(c), p) * invmod(mod(_denominator(c), p), p), p))

# the roots modulo p of the monic f (coefficients modulo p, the constant first) when it
# has deg f distinct ones, or nothing: f divides x^p - x exactly then
function _roots_if_split(f::Vector{Int}, p::Int)
    x = Int[0, 1]
    isempty(_usub(_upowmod(x, p, f, p), _udivrem(x, f, p)[2], p)) || return nothing
    Int[_submod(0, g[1], p) for g in _edf(f, 1, p)]
end

# the inverse modulo p of the Vandermonde matrix V[j, k] = r_j^(k-1)
function _vandermonde_inv(rs::Vector{Int}, p::Int)
    n = length(rs)
    M = zeros(Int, n, 2n)
    for j in 1:n
        M[j, n+j] = 1
        for k in 1:n
            M[j, k] = powermod(rs[j], k - 1, p)
        end
    end
    for c in 1:n
        k = findfirst(i -> M[i, c] != 0, c:n) + c - 1
        k == c || (M[[c, k], :] = M[[k, c], :])
        w = invmod(M[c, c], p)
        for l in 1:2n; M[c, l] = _mulmod(M[c, l], w, p); end
        for i in 1:n
            (i == c || M[i, c] == 0) && continue
            u = M[i, c]
            for l in 1:2n; M[i, l] = _submod(M[i, l], _mulmod(u, M[c, l], p), p); end
        end
    end
    M[:, (n+1):2n]
end

# the image of P (integer coefficients) modulo p with t ↦ r: the terms that differ only
# in t are neighbours, t being the last generator
function _mp_at(P::Poly{SymNumber}, ti::Int, r::Int, p::Int)
    n = length(P.gens)
    clear = ~(eltype(P.monos)(_fieldmask(P.layout, ti)) << _shift(P.layout, n, ti))
    monos, coefs = eltype(P.monos)[], Int[]
    k = 1
    while k <= length(P.monos)
        m0, acc = P.monos[k] & clear, 0
        while k <= length(P.monos) && P.monos[k] & clear == m0
            e = _exponent(P.monos[k], P.layout, n, ti)
            acc = _addmod(acc, _mulmod(_modq(P.coefs[k], p), powermod(r, e, p), p), p)
            k += 1
        end
        acc == 0 || (push!(monos, m0); push!(coefs, acc))
    end
    _MP(monos, coefs)
end

function _kgcd_modular(E::_Ext, a::Poly, b::Poly; maxprimes::Int = 60, maxtried::Int = 20_000)
    a, b = _unify(_integer_scaled(a), _integer_scaled(b))
    n, ng, ti = E.n, length(a.gens), E.ti
    mT = _kvec_T(E)                                       # m's coefficients, the constant first
    clear = ~(eltype(a.monos)(_fieldmask(a.layout, ti)) << _shift(a.layout, ng, ti))
    la, lb = a.monos[1] & clear, b.monos[1] & clear       # the leading monomials in the x_k
    sparse = _use_zippel(a, b)
    Hm = [eltype(a.monos)[] for _ in 1:n]                 # the gcd's part at t^(k-1): monomials,
    Hc = [BigInt[] for _ in 1:n]                          # and coefficients modulo M
    M = big(1)
    lmH = nothing
    p = _MODPRIME_START + 1
    used, tried = 0, 0
    while used < maxprimes
        _check_deadline()
        p = _prevprime(p)
        (tried += 1) > maxtried && break
        any(c -> mod(_denominator(c), p) == 0, mT) && continue
        rs = _roots_if_split(Int[_modq(c, p) for c in mT], p)
        rs === nothing && continue
        ctx = _Ctx(a.layout, ng, p, sparse)
        Cs = _MP{eltype(a.monos)}[]
        ok = true
        for r in rs
            fa, fb = _mp_at(a, ti, r, p), _mp_at(b, ti, r, p)
            # (a leading coefficient that vanishes at this root: another prime)
            if _mpiszero(fa) || _mpiszero(fb) || fa.monos[1] != la || fb.monos[1] != lb
                ok = false
                break
            end
            push!(Cs, _pgcd(fa, fb, ctx))
        end
        ok || continue
        any(C -> C.monos[1] == 0, Cs) && return one(a)                # a lucky image is never too small
        lm = Cs[1].monos[1]
        all(C -> C.monos[1] == lm, Cs) || continue                    # unlucky at one of the roots
        lmH !== nothing && lm > lmH && continue                       # unlucky prime
        # the coordinates on 1, t, …, t^(n-1), monomial by monomial
        Vi = _vandermonde_inv(rs, p)
        ds = [Dict(zip(C.monos, C.coefs)) for C in Cs]
        ms = sort!(collect(reduce(union, (keys(d) for d in ds))); rev = true)
        Pm = [eltype(ms)[] for _ in 1:n]
        Pc = [Int[] for _ in 1:n]
        v = zeros(Int, n)
        for m in ms
            for j in 1:n; v[j] = get(ds[j], m, 0); end
            for k in 1:n
                c = 0
                for j in 1:n; c = _addmod(c, _mulmod(Vi[k, j], v[j], p), p); end
                c == 0 || (push!(Pm[k], m); push!(Pc[k], c))
            end
        end
        if lmH === nothing || lm < lmH                                # the first prime, or the earlier ones unlucky
            for k in 1:n; Hm[k], Hc[k] = Pm[k], BigInt.(Pc[k]); end
            M, lmH = big(p), lm
        else
            M2 = M
            for k in 1:n; Hm[k], Hc[k], M2 = _crt(Hm[k], Hc[k], M, _MP(Pm[k], Pc[k]), p); end
            M = M2
        end
        used += 1
        g = zero(a)
        for k in 1:n
            rc = [_rational_reconstruct(mod(c, M), M) for c in Hc[k]]
            if any(isnothing, rc)
                g = nothing
                break
            end
            Pk = _sorted_poly(a.gens, a.layout, copy(Hm[k]), SymNumber[SymNumber(q) for q in rc])
            g += k == 1 ? Pk : Pk * E.t^(k - 1)
        end
        g === nothing && continue
        g = _knormal(E, g)
        _kdivides(E, a, g)[1] && _kdivides(E, b, g)[1] && return g
    end
    nothing
end

# gcd in K[X] by the recursive primitive remainder sequence of polygcd.jl's _gcd, with K's
# arithmetic (K is a field: constants have gcd 1). Its cost grows fast with the number of
# variables: the fallback of _kgcd.
function _kgcd_prs(E::_Ext, a::Poly, b::Poly)
    iszero(a) && return _knormal(E, b)
    iszero(b) && return _knormal(E, a)
    (_kisconst(E, a) || _kisconst(E, b)) && return one(a)
    i = _mainvar(a, b)
    _deg_in(a, i) == 0 && return _kgcd_prs(E, a, _kcontent(E, b, i))
    _deg_in(b, i) == 0 && return _kgcd_prs(E, _kcontent(E, a, i), b)
    ca, cb = _kcontent(E, a, i), _kcontent(E, b, i)
    c = _kgcd_prs(E, ca, cb)
    pa = _kisconst(E, ca) ? a : _kdiv(E, a, ca)
    pb = _kisconst(E, cb) ? b : _kdiv(E, b, cb)
    _deg_in(pa, i) < _deg_in(pb, i) && ((pa, pb) = (pb, pa))
    while true
        _check_deadline()
        r = _kprem(E, pa, pb, i)
        iszero(r) && break
        if _deg_in(r, i) == 0
            pb = one(pb)
            break
        end
        pa, pb = pb, _kprimpart(E, r, i)
    end
    _knormal(E, _kmul(E, c, _kprimpart(E, pb, i)))
end

# p with x_k → x_k - s k t
function _kshift(E::_Ext, p::Poly, s::Int)
    s == 0 && return p
    t = E.G[E.ti]
    e = Sym(p)
    for k in 1:(E.ti-1)
        e = subs(e, E.G[k] => E.G[k] - s * k * t)
    end
    _kred(E, Poly{SymNumber}(expand(e), E.G))
end

# the degree in the x_k together
_kdegree(E::_Ext, p::Poly) = maximum((sum(ev[1:(E.ti-1)]; init = 0) for ev in exponent_vectors(p)); init = 0)

# f in K[X] as (unit in K, [irreducible factor => multiplicity]), the factors normalized
function _kfactor(E::_Ext, f::Poly)
    facs = Pair{Poly{SymNumber},Int}[]
    _kisconst(E, f) && return f, facs
    L = _klead(E, f)
    f1 = _kdiv(E, f, L)
    # the squarefree part: f over its gcd with all its partial derivatives (with one
    # derivative alone, a factor free of that variable would go too)
    g = f1
    for i in 1:(E.ti-1)
        _kisconst(E, g) && break
        g = _kgcd(E, g, diff(f1, E.G[i]))
    end
    r = _knormal(E, _kisconst(E, g) ? f1 : _kdiv(E, f1, g))
    irr = nothing
    for s in (0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 7, -7, 11, -11)
        _check_deadline()
        rs = _kshift(E, r, s)
        _, gs = _factor_poly(_integer_scaled(_knorm(E, rs)))
        all(gm -> gm.second == 1, gs) || continue
        cand = [_knormal(E, _kshift(E, _kgcd(E, rs, gm.first), -s)) for gm in gs]
        sum(p -> _kdegree(E, p), cand; init = 0) == _kdegree(E, r) || continue
        irr = cand
        break
    end
    irr === nothing && throw(ArgumentError("factor: no shift found with a squarefree norm over the extension"))
    cur = f1
    for p in irr
        m = 0
        while true
            ok, q = _kdivides(E, cur, p)
            ok || break
            cur, m = q, m + 1
        end
        m > 0 && push!(facs, p => m)
    end
    _kisconst(E, cur) || throw(ArgumentError("factor: incomplete factorization over the extension"))
    _kmul(E, L, cur), facs
end

# factor's `extension` as the list of its numbers: (α,) or [α] is α, several are the
# field of them all, and an empty list is no extension (nothing)
function _extension_list(ext)
    ext === nothing && return nothing
    ext isa Union{Tuple,AbstractVector} || return Any[ext]
    es = unique!(Any[e isa Complex && e == im ? IM : e for e in ext])
    isempty(es) ? nothing : es
end

# q^r, q and r rational and r not an integer: i, √2, 2^(1/3), (-1)^(1/4), …
_is_radical_number(a::Sym) = a.kind == POW && a.args[1].kind == NUMBER && a.args[2].kind == NUMBER &&
    isexact(a.args[1].num) && isexact(a.args[2].num)

# a/b when it is rational, for roots of rational numbers a and b (4^(1/3)/2^(2/3) = 1,
# which the quotient as an expression does not show): the numerical ratio names the
# rational number, and equal rational powers of a and r b confirm it
function _rational_ratio(a::Sym, b::Sym)
    q = a / b
    q.kind == NUMBER && return isexact(q.num) ? q : nothing
    v = N(a) / N(b)
    (isfinite(v) && abs(imag(v)) <= 1e-10 * abs(v)) || return nothing
    r = rationalize(Int, real(v); tol = 1e-12 * abs(v))
    abs(denominator(r)) < 10^6 || return nothing
    L = lcm(Int[Int(_denominator(e.num)) for e in _radical_exponents(a)]..., Int[Int(_denominator(e.num)) for e in _radical_exponents(b)]...)
    rs = Sym(SymNumber(r))
    u, w = a^L, (rs * b)^L
    u.kind == NUMBER && w.kind == NUMBER && u.num == w.num ? rs : nothing
end
# the exponents of the roots of numbers in a product of them
_radical_exponents(a::Sym) = a.kind == POW ? Sym[a.args[2]] : a.kind == MUL ? a.exps : Sym[]

# α for factor's `extension`: i or a root of a rational number, as α::Sym and its minimal
# polynomial's coefficients, the constant first. With αⁿ = c rational, the minimal
# polynomial is the factor of tⁿ - c over ℚ that vanishes at α (t² - t + 1 for
# (-1)^(1/3), a factor of t³ + 1).
function _extension_of(ext)
    α = ext isa Complex && ext == im ? IM : ext isa Sym ? ext : nothing
    α === nothing && throw(ArgumentError("factor: extension must be im or a root of a rational number, sqrt(Sym(2)) or Sym(2)^(1//3)"))
    # a RootOf: its polynomial is its minimal polynomial (some root: when irreducible)
    if _isrootof(α)
        c = _rootof_coefs(α)
        all(a -> a.kind == NUMBER && isexact(a.num), c) ||
            throw(ArgumentError("factor: the extension $α has symbols in its polynomial"))
        (_rootof_index(α) > 0 || length(_factor_poly(Poly{SymNumber}(_rootof_poly(α, _ROOTVAR), Sym[_ROOTVAR]))[2]) == 1) ||
            throw(ArgumentError("factor: the extension $α is some root of a polynomial that is not irreducible over the rationals; give an index, RootOf(p, x, k)"))
        return α, SymNumber[a.num / c[end].num for a in c], length(c) - 1
    end
    # (2*sqrt(2), as sqrt(Sym(8)) is stored: the same field as sqrt(2); and a product of
    # roots, im*sqrt(3) for sqrt(Sym(-3)))
    α.kind == MUL && all(i -> _is_radical_number(α.args[i]^α.exps[i]), eachindex(α.args)) && (α = α / Sym(α.num))
    es = _radical_exponents(α)
    ((α.kind == MUL || _is_radical_number(α)) && !isempty(es) && all(e -> e.kind == NUMBER && isexact(e.num), es)) ||
        throw(ArgumentError("factor: extension must be im or a root of a rational number, not $ext"))
    n = lcm(Int[Int(_denominator(e.num)) for e in es])
    # (2^(2/3) gives the field of 2^(1/3), its factors written with that)
    α.kind == POW && (α = α.args[1]^Sym(SymNumber(1 // n)))
    c = α^n
    (c.kind == NUMBER && isexact(c.num)) ||
        throw(ArgumentError("factor: extension must be im or a root of a rational number, not $ext"))
    tt = Sym(:_fxt)
    _, fs = _factor_poly(_integer_scaled(Poly{SymNumber}(tt^n - c, Sym[tt])))
    f = length(fs) == 1 ? fs[1].first : argmin(g -> abs(N(subs(Sym(g), tt => α))), first.(fs))
    m = zeros(SymNumber, degree(f) + 1)
    for (mo, q) in zip(f.monos, f.coefs)
        m[_exponent(mo, f.layout, 1, 1)+1] = q
    end
    α, SymNumber[q / m[end] for q in m], n
end

# K = ℚ(α_1, …, α_r), the field of several roots of rational numbers, as ℚ(γ) for a
# primitive element γ: K's arithmetic stays that of one generator t.
struct _Field
    m::Vector{SymNumber}       # γ's minimal polynomial: the coefficients, the constant first
    γ::Sym                     # γ in the α_i (a sum of integer multiples of them)
    αs::Vector{Sym}
    nrs::Vector{Int}           # α_i^nrs[i] is rational
    imgs::Vector{Sym}          # α_i as a polynomial in t
    basis::Vector{Sym}         # a basis of K over ℚ: products of powers of the α_i,
    bimgs::Vector{Sym}         # and the same as polynomials in t
end
const _FXT, _FXX = Sym(:_fxt), Sym(:_fxx)

# a polynomial in t alone, reduced by m
_tred(m::Vector{SymNumber}, e::Sym) = (E = _Ext(Sym[_FXT], m); Sym(_kred(E, Poly{SymNumber}(expand(e), E.G))))

function _field_of(exts::Vector{Any})
    t, x = _FXT, _FXX
    α, m, nr = _extension_of(exts[1])
    F = _Field(m, α, Sym[α], Int[nr], Sym[t], Sym[α^k for k in 0:(length(m)-2)], Sym[t^k for k in 0:(length(m)-2)])
    for k in 2:length(exts)
        F = _adjoin(F, exts[k])
    end
    F
end

# K(β). β's minimal polynomial over ℚ is factored over K, and h is its factor with the
# root β: β's minimal polynomial over K. When h has degree 1, β is in K. Otherwise
# γ' = β + sγ is a primitive element for an integer s that leaves the norm of h(x - sγ)
# squarefree: that norm is γ''s minimal polynomial over ℚ, and γ is the root of the gcd
# over ℚ(γ') of γ's minimal polynomial and h(γ' - s x) with γ = x in its coefficients
# (Trager's primitive element).
function _adjoin(F::_Field, ext)
    t, x = _FXT, _FXX
    β, mβ, nrβ = _extension_of(ext)
    # (some root, with others: which of its conjugates over the field so far is not said)
    any(a -> _isrootof(a) && _rootof_index(a) == 0, Sym[F.αs; β]) &&
        throw(ArgumentError("factor: a RootOf without an index cannot be one of several extensions; give an index, RootOf(p, x, k)"))
    E = _Ext(Sym[x, t], F.m)
    _, fs = _kfactor_pieces(E, Poly{SymNumber}(sum(Sym(mβ[k]) * x^(k - 1) for k in eachindex(mβ)), E.G))
    h = length(fs) == 1 ? fs[1].first : argmin(g -> abs(N(subs(Sym(g), x => β, t => F.γ))), first.(fs))
    dh = _deg_in_all(h, 1)
    linroot(g) = (gs = Sym(g); expand(-subs(gs, x => ZERO) / diff(gs, x)))      # the root of g = L x + c(t)
    if dh == 1
        return _Field(F.m, F.γ, Sym[F.αs; β], Int[F.nrs; nrβ], Sym[F.imgs; _tred(F.m, linroot(h))], F.basis, F.bimgs)
    end
    for s in (1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 7, -7, 11, -11)
        _check_deadline()
        nm = Poly{SymNumber}(Sym(_integer_scaled(_knorm(E, _kshift(E, h, s)))), Sym[x])
        degree(gcd(nm, diff(nm, x))) == 0 || continue
        m2 = zeros(SymNumber, degree(nm) + 1)
        for (mo, q) in zip(nm.monos, nm.coefs)
            m2[_exponent(mo, nm.layout, 1, 1)+1] = q
        end
        m2 = SymNumber[q / m2[end] for q in m2]
        E2 = _Ext(Sym[x, t], m2)
        u, v = Sym(:_fxu), Sym(:_fxv)
        A = Poly{SymNumber}(sum(Sym(F.m[k]) * x^(k - 1) for k in eachindex(F.m)), E2.G)
        B = _kred(E2, Poly{SymNumber}(expand(subs(subs(Sym(h), x => u, t => v), u => t - s * x, v => x)), E2.G))
        g = _kgcd(E2, A, B)
        _deg_in_all(g, 1) == 1 || continue
        pγ = _tred(m2, linroot(g))                           # the old γ in the new t
        comp(e) = _tred(m2, subs(e, t => pγ))
        pβ = _tred(m2, t - s * pγ)
        basis, bimgs = Sym[], Sym[]
        for j in 0:(dh-1), i in eachindex(F.basis)
            push!(basis, F.basis[i] * β^j)
            push!(bimgs, _tred(m2, comp(F.bimgs[i]) * pβ^j))
        end
        return _Field(m2, β + s * F.γ, Sym[F.αs; β], Int[F.nrs; nrβ], Sym[Sym[comp(e) for e in F.imgs]; pβ], basis, bimgs)
    end
    throw(ArgumentError("factor: no primitive element found for the extension by $ext"))
end

# W with t^(k-1) = Σ_j W[j, k] basis[j]: the powers of t in K's basis of products of the α_i
function _field_back(F::_Field)
    n = length(F.m) - 1
    E = _Ext(Sym[_FXT], F.m)
    B = Matrix{Rational{BigInt}}(undef, n, n)
    for j in 1:n
        B[:, j] = _kvec(E, Poly{SymNumber}(F.bimgs[j], E.G))
    end
    _rat_solve(B, Matrix{Rational{BigInt}}(LinearAlgebra.I, n, n))
end

# ex factored over ℚ(α): its numerator and denominator, the atoms other than α as
# variables (fresh symbols meanwhile: a shift of x must not reach into sin(x))
# f in K[X]: first factored over ℚ with t as one more variable (those factors hold in
# K[X] too, and the pieces are smaller), then each piece over K
function _kfactor_pieces(E::_Ext, f::Poly; gcd_method::Symbol = :auto)
    facs = Pair{Poly{SymNumber},Int}[]
    _kisconst(E, f) && return f, facs
    c, pieces = _factor_poly(_integer_scaled(f); gcd_method)
    # (f = l⁻¹ (l f), l the lcm of the denominators)
    l = reduce(lcm, (_denominator(q) for q in f.coefs); init = 1)
    unit = Poly{SymNumber}(Sym(c) / Sym(SymNumber(l)), E.G)
    for (p, m) in pieces
        if _kisconst(E, p)                      # t alone: into the unit
            for _ in 1:m; unit = _kmul(E, unit, p); end
        else
            u, fs = _kfactor(E, p)
            for _ in 1:m; unit = _kmul(E, unit, u); end
            # two pieces, coprime over ℚ, can share a factor over K (i x + 1 and x² + 1,
            # with x - i): one entry for it, its factors being normalized (_knormal)
            for (q, k) in fs
                i = findfirst(g -> g.first == q, facs)
                i === nothing ? push!(facs, q => k * m) : (facs[i] = q => facs[i].second + k * m)
            end
        end
    end
    unit, facs
end

# Expressions over K = ℚ(α_1, …, α_r) as polynomials in K[X] and back: the atoms of the
# expressions are the generators (fresh symbols meanwhile: a shift of x must not reach
# into sin(x)), but for the roots of numbers that are in K.
struct _KCtx
    F::_Field
    E::_Ext
    D::Dict{Sym,Sym}                                 # an atom => its generator, or its polynomial in t
    toatoms::Vector{Pair{Sym,Sym}}                   # a generator => its atom
    W::Union{Nothing,Matrix{Rational{BigInt}}}       # the powers of t in F.basis (several α_i)
end
function _kctx(exts::Vector{Any}, atoms::Set{Sym}; first::Union{Nothing,Sym} = nothing)
    F = _field_of(exts)
    # the atoms in K: rational multiples of powers of an α_i (2^(2/3) for α = 2^(1/3))
    # are their polynomial in t; another root of a number stays a symbol of its own
    D = Dict{Sym,Sym}()
    for a in atoms
        if _isrootof(a)
            i = findfirst(α -> _eq(α, a), F.αs)
            i === nothing || (D[a] = F.imgs[i])
            continue
        end
        _is_radical_number(a) || continue
        for i in eachindex(F.αs), k in 1:(F.nrs[i]-1)
            _isrootof(F.αs[i]) && continue
            r = _rational_ratio(a, F.αs[i]^k)
            if r !== nothing
                D[a] = r * F.imgs[i]^k
                break
            end
        end
    end
    # (the leading variable the one printed first, x + im*y; not _lt's order, which is by
    # hash and differs between Julia versions, and here the results depend on it)
    as = _display_sort(Sym[a for a in atoms if !haskey(D, a)])
    first === nothing || (as = Sym[first; Sym[a for a in as if !_eq(a, first)]])      # (apart's variable)
    ys = Sym[Sym(Symbol("_fx", k)) for k in eachindex(as)]
    for (a, y) in zip(as, ys); D[a] = y; end
    _KCtx(F, _Ext(Sym[ys; _FXT], F.m), D, Pair{Sym,Sym}[y => a for (y, a) in zip(ys, as)],
          length(F.αs) == 1 ? nothing : _field_back(F))
end
_ktopoly(C::_KCtx, e::Sym) = _kred(C.E, Poly{SymNumber}(expand(_replace_atoms(e, C.D)), C.E.G))
# p's coordinates on F.basis: polynomials free of t
_kinbasis(C::_KCtx, p::Poly) = [sum((_scale(c, SymNumber(C.W[j, k])) for (k, c) in enumerate(_ktcoeffs(C.E, p)) if !iszero(C.W[j, k])); init = zero(p))
                                for j in 1:C.E.n]
# p as an expression in the atoms. With one α, t is α. With several, the powers of t are
# written in the products of the α_i.
_kexpr(C::_KCtx, p::Poly) = C.W === nothing ? subs(Sym(p), _FXT => C.F.αs[1], C.toatoms...) : _kexpr(C, _kinbasis(C, p))
_kexpr(C::_KCtx, qs::Vector{<:Poly}) = expand(subs(sum(Sym(qs[j]) * C.F.basis[j] for j in eachindex(qs)), C.toatoms...))
# (the expression of λp, λ) for the rational λ > 0 that leaves integer coefficients
# without a common factor on the basis: a factor's integer coefficients on the powers of
# t leave a common factor when written in the products of the α_i
function _kexpr_primitive(C::_KCtx, p::Poly)
    qs = C.W === nothing ? [p] : _kinbasis(C, p)
    den = reduce(lcm, (big(_denominator(c)) for q in qs for c in q.coefs); init = big(1))
    g = reduce(gcd, (big(_numerator(c)) * (den ÷ _denominator(c)) for q in qs for c in q.coefs); init = big(0))
    λ = den // max(g, 1)
    isone(λ) || (qs = [_scale(q, SymNumber(λ)) for q in qs])
    (C.W === nothing ? _kexpr(C, qs[1]) : _kexpr(C, qs)), λ
end

function _factor_ext(ex::Sym, exts::Vector{Any}; gcd_method::Symbol = :auto)::Sym
    iszero(ex) && (_field_of(exts); return ZERO)
    n, dn = numer_denom(_cancel(ex; gcd_method))
    iszero(n) && return ZERO
    atoms = Set{Sym}()
    (_poly_atoms!(atoms, n) && _poly_atoms!(atoms, dn)) || return ex
    C = _kctx(exts, atoms)
    E = C.E
    un, fn = _kfactor_pieces(E, _ktopoly(C, n); gcd_method)
    ud, fd = _kfactor_pieces(E, _ktopoly(C, dn); gcd_method)
    # each factor back in ex's atoms, then the product (substituting into the product
    # would distribute a rational unit into a factor); a factor's rational multiple goes
    # into the unit
    function conv(u, fs)
        out = Pair{Sym,Int}[]
        for (p, k) in fs
            e, λ = _kexpr_primitive(C, p)
            push!(out, e => k)
            isone(λ) || (u = _scale(u, SymNumber(inv(λ)^k)))
        end
        u, sort!(out; by = fm -> (fm.second, _nodes(fm.first), string(fm.first)))
    end
    un, fn = conv(un, fn)
    ud, fd = conv(ud, fd)
    u = _kdiv(E, un, ud)
    prod_of(c, fs) = foldl((r, fm) -> r * fm.first^fm.second, fs; init = Sym(c))
    if _deg_in_all(u, E.ti) == 0                       # a rational unit: as in _factor_sym
        c = u.coefs[1]
        return Sym(abs(c)) * (prod_of(c < N0 ? NM1 : N1, fn) / prod_of(N1, fd))
    end
    _kexpr(C, u) * (prod_of(N1, fn) / prod_of(N1, fd))
end

# gcd over K of two expressions polynomial in their atoms: its leading coefficient a
# positive integer, the coefficients integers without a common factor
function _gcd_ext(a::Sym, b::Sym, exts::Vector{Any})::Sym
    atoms = Set{Sym}()
    (_poly_atoms!(atoms, a) && _poly_atoms!(atoms, b)) ||
        throw(ArgumentError("gcd requires polynomials with numeric coefficients"))
    C = _kctx(exts, atoms)
    g = _kgcd(C.E, _ktopoly(C, a), _ktopoly(C, b))
    iszero(g) ? ZERO : _kexpr_primitive(C, g)[1]
end

# ex as p/q without a common factor over K: q's leading coefficient a positive integer,
# the integer content shared out
function _cancel_ext(ex::Sym, exts::Vector{Any}; gcd_method::Symbol = :auto)::Sym
    r = _cancel(ex; gcd_method)
    n, d = numer_denom(r)
    iszero(n) && (_field_of(exts); return ZERO)
    atoms = Set{Sym}()
    (_poly_atoms!(atoms, n) && _poly_atoms!(atoms, d)) || return r
    C = _kctx(exts, atoms)
    E = C.E
    P, Q = _ktopoly(C, n), _ktopoly(C, d)
    g = _kgcd(E, P, Q)
    _kisconst(E, g) || ((P, Q) = (_kdiv(E, P, g), _kdiv(E, Q, g)))
    L = _klead(E, Q)
    P, Q = _kdiv(E, P, L), _kdiv(E, Q, L)
    _kisconst(E, Q) && return _kexpr(C, P)
    eq, λ = _kexpr_primitive(C, Q)
    ep, μ = _kexpr_primitive(C, _scale(P, SymNumber(λ)))
    expand(Sym(SymNumber(denominator(μ))) * ep) / expand(Sym(SymNumber(numerator(μ))) * eq)
end

# lcm over K: a b over their gcd, written as the gcd is
function _lcm_ext(a::Sym, b::Sym, exts::Vector{Any})::Sym
    atoms = Set{Sym}()
    (_poly_atoms!(atoms, a) && _poly_atoms!(atoms, b)) ||
        throw(ArgumentError("lcm requires polynomials with numeric coefficients"))
    C = _kctx(exts, atoms)
    E = C.E
    A, B = _ktopoly(C, a), _ktopoly(C, b)
    (iszero(A) || iszero(B)) && return ZERO
    g = _kgcd(E, A, B)
    l = _kmul(E, A, _kisconst(E, g) ? B : _kdiv(E, B, g))
    _kexpr_primitive(C, _knormal(E, l))[1]
end

## K(params)[x]: polynomials in x_1 whose coefficients are fractions over K[x_2, …]
#
# n/d with n in K[X] and d ≠ 0 free of x_1 stands for a polynomial in x_1 over the field
# K(x_2, …). Division is pseudo-division, the powers of the divisor's leading coefficient
# going into d: K's arithmetic alone, and zero is recognized exactly.

# μ a = q b + r in x_1, deg r < deg b, μ a power of b's leading coefficient: (μ, q, r)
function _kpdivrem(E::_Ext, a::Poly, b::Poly)
    db, L = _deg_in(b, 1), _lc_in(b, 1)
    x = Poly{SymNumber}(E.G[1], E.G)
    μ, q, r = one(a), zero(a), a
    while !iszero(r) && _deg_in(r, 1) >= db
        _check_deadline()
        u = _lc_in(r, 1) * x^(_deg_in(r, 1) - db)
        q = _kmul(E, L, q) + u
        r = _kmul(E, L, r) - _kmul(E, u, b)
        μ = _kmul(E, μ, L)
    end
    μ, q, r
end
# n/d in lowest terms, d with leading coefficient 1
function _kfrac(E::_Ext, n::Poly, d::Poly)
    iszero(n) && return n, one(n)
    if !_kisconst(E, d)
        g = _kgcd(E, _kcontent(E, n, 1), d)
        _kisconst(E, g) || ((n, d) = (_kdiv(E, n, g), _kdiv(E, d, g)))
    end
    L = _klead(E, d)
    _kdiv(E, n, L), _kdiv(E, d, L)
end
const _KFrac = Tuple{Poly{SymNumber},Poly{SymNumber}}
_kfmul(E::_Ext, a, b) = _kfrac(E, _kmul(E, a[1], b[1]), _kmul(E, a[2], b[2]))
_kfsub(E::_Ext, a, b) = _kfrac(E, _kmul(E, a[1], b[2]) - _kmul(E, b[1], a[2]), _kmul(E, a[2], b[2]))
# a = q b + r over K(params): (q, r)
function _kfdivrem(E::_Ext, a, b)
    μ, Q, R = _kpdivrem(E, a[1], b[1])
    d = _kmul(E, μ, a[2])
    _kfrac(E, _kmul(E, Q, b[2]), d), _kfrac(E, R, d)
end
# a⁻¹ modulo m over K(params), for coprime a and m (extended Euclid)
function _kfinvmod(E::_Ext, a, m)
    r0, r1 = m, _kfdivrem(E, a, m)[2]
    t0, t1 = (zero(a[1]), one(a[1])), (one(a[1]), one(a[1]))
    while true
        iszero(r1[1]) && throw(ArgumentError("not coprime"))
        _deg_in(r1[1], 1) == 0 && return _kfrac(E, _kmul(E, t1[1], r1[2]), _kmul(E, t1[2], r1[1]))
        q, r = _kfdivrem(E, r0, r1)
        r0, r1 = r1, r
        t0, t1 = t1, _kfsub(E, t0, _kfmul(E, q, t1))
    end
end
# n/d as an expression: d's numbers of K moved to the numerator (d times its cofactor is
# its norm, free of t), the fraction in lowest terms
function _kfexpr(C::_KCtx, f)
    E = C.E
    n, d = f
    iszero(n) && return ZERO
    if !_kisconst(E, d)
        N = _knorm(E, d)
        n, d = _kfrac(E, _kmul(E, n, _kdiv(E, N, d)), N)
    end
    _kisconst(E, d) && return _kexpr(C, _kdiv(E, n, d))
    ed, λ = _kexpr_primitive(C, d)
    _kexpr(C, _scale(n, SymNumber(λ))) / ed
end

# Partial fractions over K of a rational function of x: apart.jl's steps with K's
# arithmetic, the other symbols parameters (the decomposition over K(params)). The
# denominator d = u Π p_i^m_i over K, u gathering the factors free of x; then
# r/d = Σ A_i / p_i^m_i with A_i = (r/u) (d/(u p_i^m_i))⁻¹ mod p_i^m_i, and A_i in powers
# of p_i.
function _apart_ext(ex::Sym, x::Sym, exts::Vector{Any}; gcd_method::Symbol = :auto)::Sym
    _isnamed(x) || throw(ArgumentError("apart: $x is not a symbol"))
    n, d = numer_denom(_cancel_ext(ex, exts; gcd_method))
    atoms = Set{Sym}()
    (_poly_atoms!(atoms, n) && _poly_atoms!(atoms, d)) || throw(ArgumentError("apart needs exact coefficients"))
    push!(atoms, x)
    C = _kctx(exts, atoms; first = x)
    E = C.E
    N, D = _ktopoly(C, n), _ktopoly(C, d)
    I = one(D)
    _deg_in_all(D, 1) == 0 && return _kfexpr(C, (N, D))
    q, r = _kfdivrem(E, (N, I), (D, I))
    result = _kfexpr(C, q)
    iszero(r[1]) && return result
    u, facs = _kfactor_pieces(E, D; gcd_method)
    xfacs = Pair{Poly{SymNumber},Int}[]
    for (p, m) in facs
        _deg_in_all(p, 1) > 0 ? push!(xfacs, p => m) : (u = foldl((a, _) -> _kmul(E, a, p), 1:m; init = u))
    end
    r = _kfrac(E, r[1], _kmul(E, r[2], u))
    Ps = [foldl((a, _) -> _kmul(E, a, p), 1:m; init = I) for (p, m) in xfacs]
    for (i, (p, m)) in enumerate(xfacs)
        other = foldl((a, j) -> j == i ? a : _kmul(E, a, Ps[j]), eachindex(Ps); init = I)
        A = length(Ps) == 1 ? r : _kfdivrem(E, _kfmul(E, r, _kfinvmod(E, (other, I), (Ps[i], I))), (Ps[i], I))[2]
        # A = Σ c_k p^k, so A / p^m = Σ c_k / p^(m - k); p written without a common factor
        # (p = e/λ), which the numerator takes
        e, λ = _kexpr_primitive(C, p)
        k = 0
        while !iszero(A[1])
            A, ck = _kfdivrem(E, A, (p, I))
            iszero(ck[1]) || (result += _kfexpr(C, (_scale(ck[1], SymNumber(λ^(m - k))), ck[2])) / e^(m - k))
            k += 1
        end
    end
    result
end
