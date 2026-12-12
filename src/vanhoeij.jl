# van Hoeij's recombination for Zassenhaus: the subsets of the lifted factors that
# give true factors, found by lattice reduction instead of trying subsets (whose
# number grows exponentially with the number of modular factors).
#
# For the monic lifted factors g_i mod M = p^a of f, the CLDs (coefficients of the
# logarithmic derivative) are the coefficients of f g_i'/g_i mod M. For a true factor
# G, whose lifted factors are those in S, Σ_{i∈S} f g_i'/g_i ≡ f G'/G (mod M), a
# polynomial over Z whose coefficients have computable bounds (_cld_bounds). In a
# lattice of rows [e_i | CLD data of g_i, scaled] and [0 | M, scaled], the vectors
# (e_S, ...) of the true factors are short. After LLL, a basis vector whose
# Gram–Schmidt norm exceeds their bound cannot be in any of them: dropping those leaves
# a span containing the true-factor vectors; once it contains nothing else, its 0/1
# part gives their partition. See _vanhoeij for how the data are fed in.

const _VANHOEIJ_MIN_FACTORS = 9        # fewer modular factors: subsets are cheaper

# LLL reduction (δ = 3/4), all in integers (Cohen, Algorithm 2.6.7): instead of the
# rational Gram–Schmidt data μ_ij and |b*_i|², it keeps d_i = Π_{j≤i} |b*_j|² and
# λ_ij = d_j μ_ij, both integers, every division exact. The same steps as the rational
# algorithm, without the gcd normalizations. Returns the basis and d = [d_0, ..., d_n]
# (the squared Gram–Schmidt norms are d_i / d_(i-1)).
# exact division (GMP's divexact, faster than a general division)
_divexact(a::BigInt, b::BigInt) = _divexact!(BigInt(), a, b)
_divexact!(z::BigInt, a::BigInt, b::BigInt) =
    (ccall((:__gmpz_divexact, Base.GMP.libgmp), Cvoid, (Ref{BigInt}, Ref{BigInt}, Ref{BigInt}), z, a, b); z)

# r -= a * b and r += a * b, in place
_submul!(r::BigInt, a::BigInt, b::BigInt) =
    ccall((:__gmpz_submul, Base.GMP.libgmp), Cvoid, (Ref{BigInt}, Ref{BigInt}, Ref{BigInt}), r, a, b)
_addmul!(r::BigInt, a::BigInt, b::BigInt) =
    ccall((:__gmpz_addmul, Base.GMP.libgmp), Cvoid, (Ref{BigInt}, Ref{BigInt}, Ref{BigInt}), r, a, b)
_cmpabs(a::BigInt, b::BigInt) =
    ccall((:__gmpz_cmpabs, Base.GMP.libgmp), Cint, (Ref{BigInt}, Ref{BigInt}), a, b)

# The updates below work in place (GMP's mpz_* with a destination), on entries that
# are all distinct objects, with a few scratch integers: allocating a new BigInt for
# each step was about half the time on large lattices.
function _lll(b0::Vector{Vector{BigInt}})
    MPZ = Base.GMP.MPZ
    n = length(b0)
    # own, unaliased entries (zeros(BigInt, n) shares one object), updated in place
    b = [BigInt[MPZ.set(e) for e in v] for v in b0]
    d = [BigInt() for _ in 1:(n + 1)]     # d[i+1] = d_i; d_0 = 1
    MPZ.set_si!(d[1], 1)
    λ = [BigInt() for _ in 1:n, _ in 1:n]
    t1, t2, q = BigInt(), BigInt(), BigInt()
    t3 = [BigInt()]                       # (a Vector: a reassigned capture is boxed)
    kmax = 0
    function gs!(k)                       # incremental Gram–Schmidt for b_k
        for j in 1:k
            u = j < k ? λ[k, j] : d[k+1]
            MPZ.set_si!(u, 0)
            bk, bj = b[k], b[j]
            @inbounds for i in eachindex(bk)
                _addmul!(u, bk[i], bj[i])
            end
            for i in 1:(j - 1)            # u = (d_i u - λ_ki λ_ji) / d_(i-1)
                MPZ.mul!(u, u, d[i+1])
                _submul!(u, λ[k, i], λ[j, i])
                _divexact!(u, u, d[i])
            end
        end
        iszero(d[k+1]) && throw(ArgumentError("LLL: the vectors are dependent"))
    end
    function reduce!(k, l)
        MPZ.mul_2exp!(t1, λ[k, l], 1)                         # 2 λ_kl
        _cmpabs(t1, d[l+1]) <= 0 && return
        MPZ.add!(t1, d[l+1])
        MPZ.mul_2exp!(t2, d[l+1], 1)
        MPZ.fdiv_q!(q, t1, t2)                                # the nearest integer
        bk, bl = b[k], b[l]
        @inbounds for i in eachindex(bk)
            iszero(bl[i]) || _submul!(bk[i], q, bl[i])
        end
        _submul!(λ[k, l], q, d[l+1])
        for i in 1:(l - 1)
            _submul!(λ[k, i], q, λ[l, i])
        end
    end
    function swap!(k, kmax)
        b[k], b[k-1] = b[k-1], b[k]
        for j in 1:(k - 2)
            λ[k, j], λ[k-1, j] = λ[k-1, j], λ[k, j]
        end
        m = λ[k, k-1]
        B = MPZ.mul(d[k-1], d[k+1])                           # (d_(k-2) d_k + m²) / d_(k-1)
        _addmul!(B, m, m)
        _divexact!(B, B, d[k])
        x = t3[1]
        for i in (k + 1):kmax
            t = λ[i, k]
            MPZ.mul!(x, d[k+1], λ[i, k-1])                    # new λ_ik
            _submul!(x, m, t)
            _divexact!(x, x, d[k])
            u = λ[i, k-1]                                     # new λ_i,k-1
            MPZ.mul!(u, B, t)
            _addmul!(u, m, x)
            _divexact!(u, u, d[k+1])
            λ[i, k] = x
            x = t                                             # the old object is scratch now
        end
        t3[1] = x
        d[k] = B
    end
    gs!(1)
    kmax = 1
    k = 2
    while k <= n
        _check_deadline()
        if k > kmax
            kmax = k
            gs!(k)
        end
        reduce!(k, k - 1)
        # Lovász: 4 d_k d_(k-2) < 3 d_(k-1)² - 4 λ²
        MPZ.mul!(t1, d[k+1], d[k-1]); MPZ.mul_2exp!(t1, t1, 2)
        MPZ.mul!(t2, d[k], d[k]); MPZ.mul_si!(t2, t2, 3)
        lk = λ[k, k-1]
        MPZ.mul!(q, lk, lk); MPZ.mul_2exp!(q, q, 2)
        MPZ.sub!(t2, t2, q)
        if MPZ.cmp(t1, t2) < 0
            swap!(k, kmax)
            k = max(2, k - 1)
        else
            for l in (k - 2):-1:1
                reduce!(k, l)
            end
            k += 1
        end
    end
    b, d
end

# whether the integer vectors are linearly independent: their rank mod a prime q
# (never more than over ℚ) is their number
function _independent(V::Vector{Vector{BigInt}}, q::Int = 2147483647)
    A = [Int(mod(v[j], q)) for v in V, j in eachindex(V[1])]
    m, n = size(A)
    r = 1
    for c in 1:n
        r > m && break
        piv = findfirst(i -> !iszero(A[i, c]), r:m)
        piv === nothing && continue
        piv += r - 1
        A[r, :], A[piv, :] = A[piv, :], A[r, :]
        inv = invmod(A[r, c], q)
        for i in (r + 1):m
            iszero(A[i, c]) && continue
            t = _mulmod(A[i, c], inv, q)
            for k in c:n
                A[i, k] = mod(A[i, k] - _mulmod(t, A[r, k], q), q)
            end
        end
        r += 1
    end
    r - 1 == m
end

# An upper bound u/2^s for the absolute values of the roots of f: Cauchy's bound, the
# positive root ρ of |f_n| x^n - Σ_(k<n) |f_k| x^k (at most Fujiwara's, often much less:
# 1 for x^n - 1 where Fujiwara gives 2). ρ is estimated in floating point (bisection
# on log x, the sum in logarithms so that nothing overflows) and the bound checked
# exactly, raised until it holds: the polynomial at u/2^s, times 2^(sn), is
# Σ c_k u^k 2^(s(n-k)) (Horner's rule).
const _ROOT_BOUND_BITS = 10
# log |x| in Float64 (log of a BigInt is a BigFloat), from its leading 53 bits
function _logabs(x::BigInt)
    e = max(0, Base.top_set_bit(abs(x)) - 53)
    log(Float64(abs(x) >> e)) + e * log(2.0)
end
function _root_bound(f::Vector{BigInt})
    n, s = length(f) - 1, _ROOT_BOUND_BITS
    c = [k == n ? abs(f[k+1]) : -abs(f[k+1]) for k in 0:n]
    pos(u) = (acc = c[n+1]; for k in (n - 1):-1:0; acc = acc * u + c[k+1] << (s * (n - k)); end; acc >= 0)
    la = Float64[iszero(x) ? -Inf : _logabs(x) for x in f]
    function h(t)                         # log |f_n| x^n - log Σ_(k<n) |f_k| x^k at x = e^t
        m = maximum(la[k+1] + k * t for k in 0:(n - 1))
        m == -Inf && return Inf
        la[n+1] + n * t - (m + log(sum(exp(la[k+1] + k * t - m) for k in 0:(n - 1))))
    end
    lo, hi = -700.0, 700.0
    for _ in 1:60
        mid = (lo + hi) / 2
        h(mid) >= 0 ? (hi = mid) : (lo = mid)
    end
    ρ = exp(hi) * (1 + 2.0^-12)
    u = isfinite(ρ) && ρ < 2.0^900 ? BigInt(ceil(ρ * 2.0^s)) :
        (1 + cld(maximum(abs, f[1:n]), abs(f[end]))) << s     # Cauchy's simple bound
    while !pos(u)
        u += u >> 6 + 1
    end
    u
end

# Bounds on the coefficients of f G'/G for a factor G of f (the CLDs): it is the sum of
# f/(x - α) over the roots α of G, and the coefficient of x^j in f/(x - α) is
# Σ_(k>j) f_k α^(k-j-1) = -Σ_(k≤j) f_k α^(k-j-1): with |α| ≤ R and 1/|α| ≤ R' (the root
# bound of the reversed f), each is bounded by a sum that Horner's rule builds up (in
# integers: R = u/2^s, the sums times powers of 2^s). Small at both ends, j = 0 and
# j = n - 1. Low to high, j = 0..n-1.
function _cld_bounds(f::Vector{BigInt})
    n, s = length(f) - 1, _ROOT_BOUND_BITS
    u = _root_bound(f)
    H = Vector{BigInt}(undef, n)           # H[j+1] = hi_j 2^(s(n-1-j))
    H[n] = abs(f[n+1])
    for j in (n - 2):-1:0
        H[j+1] = abs(f[j+2]) << (s * (n - 1 - j)) + u * H[j+2]
    end
    hi = [cld(H[j+1], big(2)^(s * (n - 1 - j))) for j in 0:(n - 1)]
    iszero(f[1]) && return (n - 1) .* hi
    ur = _root_bound(reverse(f))
    L = Vector{BigInt}(undef, n)           # L[j+1] = lo_j 2^(s(j+1))
    L[1] = ur * abs(f[1])
    for j in 1:(n - 1)
        L[j+1] = ur * (abs(f[j+1]) << (s * j) + L[j])
    end
    lo = [cld(L[j+1], big(2)^(s * (j + 1))) for j in 0:(n - 1)]
    (n - 1) .* min.(hi, lo)      # a proper factor has at most n - 1 roots
end

# the quotient of a by the monic b, mod M (b divides a mod M)
function _zdiv_monic(a::Vector{BigInt}, b::Vector{BigInt}, M::BigInt)
    r = [Base.GMP.MPZ.set(c) for c in a]     # own entries: updated in place below
    db = length(b) - 1
    q = zeros(BigInt, length(a) - db)
    for i in (length(a) - 1):-1:db
        c = mod(r[i+1], M)
        q[i-db+1] = c
        iszero(c) && continue
        for j in 0:(db - 1)
            _submul!(r[i-db+j+1], c, b[j+1])
        end
    end
    q
end

# The CLDs of the lifted factors: coefficients (x^0..x^(n-1)) of f g'/g mod M, symmetric
function _clds(f::Vector{BigInt}, g::Vector{Vector{BigInt}}, M::BigInt)
    n = length(f) - 1
    fM = _zmod(f, M)
    map(g) do gi
        q = _zdiv_monic(fM, gi, M)
        dg = BigInt[(i - 1) * gi[i] for i in 2:length(gi)]
        c = [BigInt() for _ in 1:n]          # distinct entries (zeros(BigInt, n) shares one)
        for (i, qi) in enumerate(q), (j, dj) in enumerate(dg)
            i + j - 1 <= n && _addmul!(c[i+j-1], qi, dj)
        end
        v = _zsym(_zmod(c, M), M)
        length(v) < n ? append!(v, zeros(BigInt, n - length(v))) : v
    end
end

# The true factors from a lattice basis whose 0/1 part (the first r entries of each row)
# spans the true-factor vectors, or nothing. Lifted factors i and i' in the same true
# factor have equal columns (i and i' of the 0/1 parts: each true-factor vector, a
# combination of the rows, is 1 at both or at neither); so the groups of equal columns
# refine the true partition, and when there are as many groups as rows they are its
# candidates: the products of the lifted factors in each group, if they divide f, are
# the factors (a group whose product divides f is a union of true parts).
function _vh_partition(f, rows, r, g, M)
    groups = Dict{Vector{BigInt},Vector{Int}}()
    for i in 1:r
        col = BigInt[row[i] for row in rows]
        all(iszero, col) && return nothing
        push!(get!(groups, col, Int[]), i)
    end
    length(groups) == length(rows) || return nothing
    parts = sort!(collect(values(groups)); by = first)
    out = Vector{BigInt}[]
    rest = f
    for S in parts
        cand = BigInt[f[end]]
        for i in S
            cand = _zmod(_zmul(cand, g[i]), M)
        end
        h = _zprimitive(_zsym(cand, M))
        iszero(rest[1]) || (!iszero(h[1]) && iszero(rem(rest[1], h[1]))) || return nothing
        q = _zdivexact(rest, h)
        q === nothing && return nothing
        push!(out, h)
        rest = q
    end
    length(rest) == 1 ? out : nothing
end

# The true factors of f (squarefree, primitive) from its monic modular factors (mod p)
# or nothing (the caller falls back to subset search).
#
# Gradual feeding (van Hoeij and Novocin; Hart, van Hoeij and Novocin, ISSAC 2011): the
# lattice starts as the identity on the r lifted factors and takes one CLD column at a
# time, smallest bound first. A column j enters as round(c_ij / p^m) for the lifted
# factor i (each basis row gets its 0/1 part times these), with p^m about its bound B_j
# so that a true factor's entry is at most B_j/p^m + r/2, and a new row p^(a-m) for the
# modulus. After each LLL the basis vectors whose Gram–Schmidt norm exceeds the bound
# for true-factor vectors are dropped; once the 0/1 part is a partition whose products
# divide f, those are the factors. When the columns at this precision carry too few
# bits, the factors are lifted twice as far and the columns fed again, to the basis's
# 0/1 parts (or, if those are dependent, to the basis itself: the old columns stay
# valid constraints).
function _vanhoeij(f::Vector{BigInt}, modfacs::Vector{Vector{Int}}, p::Int)
    n, r = length(f) - 1, length(modfacs)
    Bc = _cld_bounds(f)
    # (the top one, x^(n-1), is ℓ Σ deg g_i for every vector: no information)
    order = sortperm(Bc[1:(n-1)])
    lp = log2(p)
    # start some r + 10 bits past the smallest bound; but lifting with BigInts is many
    # times slower than with Int128: stay below that limit when it still leaves 30 bits
    a = max(1, ceil(Int, (log2(Bc[order[1]]) + r + 10) / lp))
    acap = a
    while acap > 1 && _lift_type(big(p)^acap, n) === BigInt
        acap -= 1
    end
    acap * lp - log2(Bc[order[1]]) >= 30 && (a = acap)
    rows = [BigInt[i == j for j in 1:r] for i in 1:r]
    bsq = big(r)                       # squared norm bound for true-factor vectors
    lastcheck = r + 1
    for _ in 1:8                       # precision doublings
        _check_deadline()
        M = big(p)^a
        TM = _lift_type(M, n)
        g = [BigInt.(gi) for gi in _hensel_lift(_zmod(f, TM(M)), modfacs, p, a)]
        C = _clds(f, g, M)
        for j in order
            _check_deadline()
            bits = a * lp - log2(Bc[j])
            bits < 8 && break          # this and the later columns tell too little
            m = max(0, floor(Int, log2(Bc[j]) / lp))
            P = big(p)^m
            ĉ = BigInt[div(C[i][j], P, RoundNearest) for i in 1:r]
            for row in rows
                t = big(0)
                for i in 1:r
                    iszero(row[i]) || _addmul!(t, row[i], ĉ[i])
                end
                push!(row, t)
            end
            w = length(rows[1])
            push!(rows, [zeros(BigInt, w - 1); big(p)^(a - m)])
            bsq += (cld(Bc[j], P) + cld(r, 2) + 1)^2
            b, d = _lll(rows)
            s = length(b)
            while s > 0 && d[s+1] > bsq * d[s]                # |b*_s|² > bound²
                s -= 1
            end
            s == 0 && return nothing
            s == 1 && return [f]                              # only f itself: irreducible
            rows = b[1:s]
            if s < lastcheck
                lastcheck = s
                out = _vh_partition(f, rows, r, g, M)
                out === nothing || return out
            end
        end
        a *= 2
        lastcheck = r + 1
        # start the columns afresh from the 0/1 parts (if they are independent: they
        # still span the true-factor vectors' 0/1 parts), so that the bound does not
        # keep the old columns' share
        E = [row[1:r] for row in rows]
        if _independent(E)
            rows = E
            bsq = big(r)
        end
    end
    nothing
end
