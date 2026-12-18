# A slow, careful generalized hypergeometric function, for checking answers only.
#
# HypergeometricFunctions is fast, but near special values it can be wrong with no sign
# of it: ₂F₁(30, 60; 125; -3.1) is Inf (it is 6.3e-12), ₂F₁(5/2, 1/2; 3/2; 4/5) a
# DomainError, ₃F₂(1, 2, 3; 4, 5; 1) -4.5e150 (it is 1.5647). A numeric check of an
# antiderivative that holds a pFq then calls a right answer wrong. `pFq` here computes
# every value in BigFloat at a working precision that is raised until two evaluations at
# different precisions agree to the precision of the result type; it takes milliseconds
# where HypergeometricFunctions takes microseconds.
#
# It is not part of ordinary evaluation. SymJ's numeric functions for `_₁F₁`, `_₂F₁` and
# `_₃F₂` use it only inside `with(f, SymJ._ACCURATE_HYPERGEOMETRIC => true)`, which code
# that verifies an answer sets (see hypergeometric.jl); `SymJ.accurate_pFq(α, β, z)` calls
# it directly.
#
# Methods (no gamma functions and no connection formulas are used):
#
# * a terminating series (a nonpositive integer upper parameter) is summed exactly to its
#   last term, for any `z`;
# * `p ≤ q`: the power series, with Kummer's transformation for ₁F₁ at `real(z) < 0`,
#   and the working precision raised by the cancellation measured in the sum;
# * `p = q + 1`, `|z|` small (or, for ₂F₁, `|z/(z-1)|` small, by Pfaff's
#   transformation): the power series with a bound on its tail;
# * `p = q + 1` elsewhere: analytic continuation along a path from near 0 to `z`, by
#   Taylor series of the hypergeometric differential equation (DLMF 16.8.3) re-centred
#   at each step, so integer parameter differences, `z` near `exp(±iπ/3)`, `z` near 1 and
#   large `|z|` all go the same way;
# * `p = q + 1`, `z = 1`: the series, extrapolated with its known asymptotic form
#   (convergent when `real(sum(β) - sum(α)) > 0`);
# * `p > q + 1` (a divergent series): Weniger's δ transformation, which works off the
#   positive real axis and is the least checked part.
#
# Conventions:
#
# * A parameter that appears in both `α` and `β` is cancelled. When the shared value is
#   an integer `-n ≤ 0`, the series stops after the `zⁿ` term (as Mathematica does).
# * A lower parameter `-m ≤ 0` (an integer) is a `DomainError`, unless the series stops
#   first (an upper parameter `-n` with `n ≤ m`).
# * For `p = q + 1` the cut is `[1, ∞)`. With the default `cut = :below`, a `z` on the cut
#   takes its value from below, the limit as `imag(z) → 0-` (as in Mathematica, and as
#   SymJ's ₂F₁), whatever the sign of its zero imaginary part. With `cut = :signedzero`,
#   `x + 0.0im` is above and `x - 0.0im` below, as for `log`. A real `z > 1` is a
#   `DomainError`, so pass `complex(z)` to get a complex value.
# * Exact parameters (`Integer`, `Rational`, `π`, …) are converted at the working
#   precision, so `5//6` is exact where `5/6` is the nearest `Float64`.
# * SymJ's time limit (`with_time_limit`) is checked in the long loops.

module AccuratePFQ

import LinearAlgebra
using ..SymJ: _check_deadline

# ---------------------------------------------------------------------------------------
# Types

_bits(::Type{T}) where {T} = precision(real(T))

# the type the parameters promote to (Union{} for none)
_eltypes(t::Tuple) = promote_type(Union{}, map(typeof, t)...)
_eltypes(v::AbstractVector) = isconcretetype(eltype(v)) || isempty(v) ? eltype(v) :
    promote_type(Union{}, map(typeof, v)...)

# x converted at the current BigFloat precision (exact for Integer and Rational to that
# precision, the exact value of a binary float of up to that many bits)
_big(x::Real) = BigFloat(x)
_big(x::Complex) = Complex(BigFloat(real(x)), BigFloat(imag(x)))
_toS(::Type{BigFloat}, x) = _big(x)
_toS(::Type{Complex{BigFloat}}, x) = complex(_big(x))

_isnpint(x) = isreal(x) && isinteger(real(x)) && real(x) <= 0
_negint(x) = -Int(real(x))

_f64abs(x) = Float64(abs(x))

# ---------------------------------------------------------------------------------------
# Public entry point

"""
    SymJ.AccuratePFQ.pFq(α, β, z; cut = :below, maxbits = nothing)

The generalized hypergeometric function
``{}_pF_q(α; β; z) = \\sum_{k≥0} \\frac{(α_1)_k⋯(α_p)_k}{(β_1)_k⋯(β_q)_k}\\frac{z^k}{k!}``
and its analytic continuation. `α` and `β` are tuples or vectors of numbers. The result
has the floating-point type that the parameters and `z` promote to (as in arithmetic:
`Int`, `Rational` and `π` take the type of the floats beside them, and give `Float64`
when all arguments are exact), and is correct to about that type's precision. `maxbits` caps the working precision; past it the
last value is returned with a warning.
"""
function pFq(α, β, z; cut::Symbol = :below, maxbits::Union{Nothing,Integer} = nothing)
    cut in (:below, :signedzero) || throw(ArgumentError("cut must be :below or :signedzero"))
    T = _result_type(α, β, z)
    T <: Union{AbstractFloat,Complex{<:AbstractFloat}} ||
        throw(ArgumentError("pFq: unsupported argument types, promoting to $T"))
    a, b, N = _prepare(α, β)
    p, q = length(a), length(b)
    target = _bits(T)
    mb = maxbits === nothing ? max(64 * target, 4096) : Int(maxbits)

    # domain checks that do not depend on precision
    if T <: Real && N < 0
        if p == q + 1 && z > 1 && !(p == 1 && isinteger(a[1]))
            throw(DomainError(z, "pFq: z > 1 is on the branch cut; pass complex(z) for a complex value"))
        elseif p > q + 1 && z > 0
            throw(DomainError(z, "pFq: a divergent series (p > q + 1) at z > 0; pass complex(z) off the real axis"))
        end
    end
    if N < 0 && p == q + 1 && z == 1
        s = sum(b; init = 0) - sum(a; init = 0)
        real(s) > 0 || throw(DomainError(z, "pFq: the series diverges at z = 1 (real(sum(β) - sum(α)) ≤ 0)"))
    end
    if N < 0 && p > q + 1 && isreal(z) && real(z) > 0
        throw(DomainError(z, "pFq: a divergent series (p > q + 1) on the positive real axis"))
    end

    S = T <: Complex ? Complex{BigFloat} : BigFloat
    v = _escalate(target, mb) do w
        A = S[_toS(S, x) for x in a]
        B = S[_toS(S, x) for x in b]
        Z = _toS(S, z)
        if S <: Complex && cut === :below && iszero(imag(Z)) && real(Z) > 1
            Z = Complex(real(Z), -zero(BigFloat))
        end
        _evaluate(A, B, Z, N, w, target + 16)
    end
    return _convert(T, v, target)
end

_convert(::Type{T}, v, target) where {T<:AbstractFloat} =
    T === BigFloat ? BigFloat(real(v); precision = target) : T(real(v))
_convert(::Type{Complex{T}}, v, target) where {T<:AbstractFloat} =
    Complex(_convert(T, real(v), target), _convert(T, imag(v), target))

# the floating-point type of pFq(α, β, z)
_result_type(α, β, z) = float(promote_type(_eltypes(α), _eltypes(β), typeof(z)))

# Cancel parameters common to α and β; return (a, b, N) with N ≥ 0 the degree of a
# terminating series, or N = -1.
function _prepare(α, β)
    a = Any[x for x in α]
    b = Any[x for x in β]
    N = typemax(Int)
    i = 1
    while i <= length(a)
        j = findfirst(y -> y == a[i], b)
        if j === nothing
            i += 1
        else
            _isnpint(a[i]) && (N = min(N, _negint(a[i])))
            deleteat!(a, i)
            deleteat!(b, j)
        end
    end
    for x in a
        _isnpint(x) && (N = min(N, _negint(x)))
    end
    for y in b
        if _isnpint(y) && _negint(y) < N
            throw(DomainError(y, "pFq: a nonpositive integer lower parameter (a pole)"))
        end
    end
    return a, b, N == typemax(Int) ? -1 : N
end

# Evaluate f(w) at working precisions w until two agree to `target` bits. f returns
# (value, lost) where lost estimates the bits lost to cancellation.
function _escalate(f, target::Int, maxbits::Int)
    w = target + 32
    prev = nothing
    while true
        _check_deadline()
        v, lost = setprecision(BigFloat, w) do
            f(w)
        end
        if w - lost < target + 16 && w < maxbits
            # not enough bits survived the cancellation: retry with enough of them
            w = min(maxbits, max(w + 32, ceil(Int, target + lost + 48)))
            prev = nothing
            continue
        end
        if prev !== nothing && _agree(prev, v, target)
            return v
        end
        if w >= maxbits
            @warn "pFq: no agreement to $target bits within maxbits = $maxbits; the value may be inaccurate"
            return v
        end
        prev = v
        w = min(maxbits, w + 32 + target ÷ 2)
    end
end

function _agree(u, v, target)
    iszero(u) && iszero(v) && return true
    d = abs(v - u)
    return d <= ldexp(abs(v), -(target + 4))
end

# ---------------------------------------------------------------------------------------
# Dispatch at working precision w (inside setprecision)

function _evaluate(a::Vector{S}, b::Vector{S}, z::S, N::Int, w::Int, goal::Int) where {S}
    p, q = length(a), length(b)
    iszero(z) && return one(S), 0.0
    if N >= 0
        v, lost = _series(a, b, z, w; N = N)
        return v[1], lost
    end
    if p == 0 && q == 0
        return exp(z), 0.0
    elseif p == 1 && q == 0
        return _one_f_zero(a[1], z), 0.0
    elseif p <= q
        if p == 1 && q == 1 && real(z) < 0      # Kummer: e^z ₁F₁(b - a; b; -z)
            v, lost = _series(S[b[1] - a[1]], b, -z, w)
            return exp(z) * v[1], lost
        end
        v, lost = _series(a, b, z, w)
        return v[1], lost
    elseif p == q + 1
        if z == 1
            return _at_one(a, b, w)
        end
        if p == 2                                # Pfaff: (1-z)^(-a) ₂F₁(a, c-b; c; z/(z-1))
            ζ = z / (z - 1)
            if abs(ζ) < abs(z) && abs(ζ) <= 0.8
                v, lost = _series(S[a[1], b[1] - a[2]], b, ζ, w)
                return _one_f_zero(a[1], z) * v[1], lost
            elseif abs(z) <= 0.8
                v, lost = _series(a, b, z, w)
                return v[1], lost
            end
        elseif abs(z) <= 0.75
            v, lost = _series(a, b, z, w)
            return v[1], lost
        end
        return _continue_ode(a, b, z, w)
    else
        return _weniger(a, b, z, w, goal)
    end
end

# (1 - z)^(-a), principal branch (with an integer a, any z)
function _one_f_zero(a, z)
    if isreal(a) && isinteger(real(a))
        return (1 - z)^(-Int(real(a)))
    end
    return exp(-a * log1p(-z))
end

# ---------------------------------------------------------------------------------------
# Power series. Returns ([F(z), F'(z), F''(z)/2!, …] (M entries), lost bits). With N ≥ 0
# the terms up to zᴺ are summed; otherwise the sum stops when a bound on the tail (term
# ratios bounded by a decreasing function of k, as in Johansson, arXiv:1606.06977,
# Theorem 1) falls below 2^-w of each entry.

function _series(a::Vector{S}, b::Vector{S}, z::S, w::Int; N::Int = -1, M::Int = 1) where {S}
    p, q = length(a), length(b)
    D = zeros(S, M)
    bin = ones(BigFloat, M)          # binomial(k, m), m = 0:M-1
    t = one(S)                       # term (α)_k/(β)_k z^k/k!
    maxabs = BigFloat(1)
    ε = ldexp(BigFloat(1), -w)
    A = map(_f64abs, a)
    B = map(_f64abs, b)
    Z = _f64abs(z)
    Bmax = isempty(B) ? 0.0 : maximum(B)
    kmax = N >= 0 ? N : 10^8
    k = 0
    while true
        for m in 0:M-1
            k >= m && (D[m+1] += bin[m+1] * t)
        end
        at = abs(t)
        at > maxabs && (maxabs = at)
        k == kmax && break
        if N < 0 && k > Bmax + M + 1
            # bound on |t_{j+1}/t_j| for all j ≥ k
            r = Z
            for i in 1:q
                r *= (k + (i <= p ? A[i] : 0.0)) / (k - B[i])
            end
            if p == q + 1
                r *= max(1.0, (k + A[p]) / (k + 1))
            else
                r /= (k + 1)
                for i in q+1:p                     # (not reached for p ≤ q)
                    r *= k + A[i]
                end
            end
            r *= (k + 1) / (k + 2 - M)             # the binomial factor, for derivatives
            if r < 1
                f = r / (1 - r)
                done = true
                for m in 0:M-1
                    tail = bin[M] * at * f         # bin[M] ≥ bin[m+1] for k ≥ 2M
                    if tail > ε * abs(D[m+1]) && !(iszero(t))
                        done = false
                        break
                    end
                end
                done && break
            end
        end
        # next term
        num = z
        for x in a
            num *= x + k
        end
        den = BigFloat(k + 1)
        for y in b
            den *= y + k                           # (complex y promotes)
        end
        t = t * num / den
        k += 1
        for m in 1:M-1
            k > m ? (bin[m+1] *= BigFloat(k) / (k - m)) : (k == m && (bin[m+1] = 1))
        end
        k % 1024 == 0 && _check_deadline()
        k > 10^8 && error("pFq: series did not converge in 10^8 terms")
    end
    for m in 1:M-1
        D[m+1] /= z^m
    end
    lost = iszero(D[1]) ? 0.0 : max(0.0, Float64(log2(maxabs / abs(D[1]))))
    return D, lost
end

# ---------------------------------------------------------------------------------------
# z = 1 for p = q + 1: the partial sums are S_n = F(1) - n^(-s) Σ_i c_i n^(-i) with
# s = Σβ - Σα (expanding the terms' ratio of gamma functions in powers of 1/n). The
# unknowns F(1), c_0, …, c_{M-1} are fitted to M + 1 partial sums.

function _at_one(a::Vector{S}, b::Vector{S}, w::Int) where {S}
    s = sum(b) - sum(a)
    M = ceil(Int, 0.35 * w) + 8
    pmax = maximum(_f64abs, vcat(a, b))
    N0 = 4M + ceil(Int, 4 * pmax) + 8
    wi = w + 4M + 32                             # the fit is ill-conditioned
    v = setprecision(BigFloat, wi) do
        A = S[_toS(S, x) for x in a]             # (already exact at w; widen)
        B = S[_toS(S, x) for x in b]
        ss = sum(B) - sum(A)
        # partial sums S_n = Σ_{k<n} t_k, n = N0 … N0 + M
        t = one(S)
        Ssum = zero(S)
        sums = S[]
        for k in 0:(N0 + M - 1)
            k % 1024 == 0 && _check_deadline()
            Ssum += t
            if k + 1 >= N0
                push!(sums, Ssum)
            end
            num = one(S)
            for x in A
                num *= x + k
            end
            den = BigFloat(k + 1)
            for y in B
                den *= y + k
            end
            t = t * num / den
        end
        # rows [1, n^-s, n^-s-1, …]
        Mat = zeros(S, M + 1, M + 1)
        for (r, n) in enumerate(N0:(N0 + M))
            nb = BigFloat(n)
            ns = exp(-ss * log(nb))
            Mat[r, 1] = 1
            for i in 0:M-1
                Mat[r, i+2] = ns
                ns /= nb
            end
        end
        x = Mat \ sums
        x[1]
    end
    return v, 0.0
end

# ---------------------------------------------------------------------------------------
# Analytic continuation for p = q + 1 by the ODE
#   [θ ∏_j (θ + b_j - 1) - z ∏_i (θ + a_i)] F = 0,   θ = z d/dz   (DLMF 16.8.3).
# With θ^k = Σ_m S(k, m) z^m D^m (Stirling numbers of the second kind) this is
# Σ_m (P_m z^m - Q_m z^{m+1}) D^m F = 0, with P_p = Q_p = 1, so the leading coefficient
# z^p (1 - z) vanishes only at the singular points 0 and 1.

function _polymul(u::Vector{S}, v::Vector{S}) where {S}
    r = zeros(S, length(u) + length(v) - 1)
    for i in eachindex(u), j in eachindex(v)
        r[i+j-1] += u[i] * v[j]
    end
    return r
end

function _ode_PQ(a::Vector{S}, b::Vector{S}) where {S}
    p = length(a)
    Apoly = S[zero(S), one(S)]                     # θ
    for y in b
        Apoly = _polymul(Apoly, S[y - 1, one(S)])
    end
    Bpoly = S[one(S)]
    for x in a
        Bpoly = _polymul(Bpoly, S[x, one(S)])
    end
    St = zeros(Int, p + 1, p + 1)                  # St[k+1, m+1] = S(k, m)
    St[1, 1] = 1
    for k in 1:p, m in 1:k
        St[k+1, m+1] = m * St[k, m+1] + St[k, m]
    end
    P = [sum(Apoly[k+1] * St[k+1, m+1] for k in m:p) for m in 0:p]
    Q = [sum(Bpoly[k+1] * St[k+1, m+1] for k in m:p) for m in 0:p]
    return P, Q
end

# One step: from g = [F(c), F'(c), …, F^(p-1)(c)/(p-1)!] to the same at c + h.
function _taylor_step(P::Vector{S}, Q::Vector{S}, c::S, g::Vector{S}, h::S, w::Int) where {S}
    p = length(g)
    # C[m+1][j+1]: coefficient of h^j in P_m (c+h)^m - Q_m (c+h)^{m+1}
    C = [zeros(S, m + 2) for m in 0:p]
    for m in 0:p, j in 0:m+1
        v = zero(S)
        j <= m && (v += P[m+1] * binomial(m, j) * c^(m - j))
        v -= Q[m+1] * binomial(m + 1, j) * c^(m + 1 - j)
        C[m+1][j+1] = v
    end
    lead = C[p+1][1]                                # c^p (1 - c)
    f = copy(g)                                     # Taylor coefficients f_n
    raw = zeros(S, p)                               # Σ_n binomial(n, m) f_n h^n
    bin = ones(BigFloat, p)
    ε = ldexp(BigFloat(1), -w)
    hn = one(S)
    maxabs = BigFloat(0)
    small = 0
    nmax = 40 * w + 2000
    n = 0
    while true
        if n >= p
            N = n - p
            acc = zero(S)
            for j in 0:p+1
                N - j < 0 && break
                poch = BigFloat(1)                  # (N - j + 1)_m
                for m in 0:p
                    if m > 0
                        poch *= (N - j + m)
                    end
                    j > m + 1 && continue
                    (m == p && j == 0) && continue
                    acc += C[m+1][j+1] * f[N-j+m+1] * poch
                end
            end
            pochp = BigFloat(1)
            for i in 1:p
                pochp *= (N + i)
            end
            push!(f, -acc / (lead * pochp))
        end
        term = f[n+1] * hn
        for m in 0:p-1
            n >= m && (raw[m+1] += bin[m+1] * term)
        end
        at = abs(term) * bin[p]
        at > maxabs && (maxabs = at)
        R = maximum(abs, raw)
        if n >= 2p + 4 && at <= ε * R
            small += 1
            small >= p + 2 && break
        else
            small = 0
        end
        n += 1
        n % 256 == 0 && _check_deadline()
        n > nmax && error("pFq: Taylor series did not converge (step $h from $c)")
        hn *= h
        for m in 1:p-1
            n > m ? (bin[m+1] *= BigFloat(n) / (n - m)) : (n == m && (bin[m+1] = 1))
        end
    end
    out = similar(raw)
    hm = one(S)
    for m in 0:p-1
        out[m+1] = raw[m+1] / hm
        hm *= h
    end
    R0 = abs(raw[1])
    lost = iszero(R0) ? 0.0 : max(0.0, Float64(log2(maxabs / R0)))
    return out, lost
end

_dist01(c) = min(_f64abs(c), _f64abs(1 - c))

function _continue_ode(a::Vector{S}, b::Vector{S}, z::S, w::Int) where {S}
    p = length(a)
    # path: 0 → (waypoint) → z, avoiding the singular point 1 and crossing the real axis
    # right of 1 only from the side given by the sign of imag(z)
    points = S[]
    if S <: Complex
        zc = ComplexF64(z)
        x = real(zc)
        t = clamp(x / abs2(zc), 0.0, 1.0)
        d = abs(1 - t * zc)
        if x > 0.5 && d < 0.5 && abs(zc - 1) > d + 1e-9
            σ = signbit(imag(z)) ? -1 : 1
            push!(points, S(BigFloat(1) / 2, σ * BigFloat(3) / 4))
        end
    end
    push!(points, z)
    first_target = points[1]
    c = first_target * (BigFloat(1) / 2 / abs(first_target))
    g, lost = _series(a, b, c, w; M = p)
    P, Q = _ode_PQ(a, b)
    for target in points
        while c != target
            ρ = _dist01(c)
            d = _f64abs(target - c)
            if d <= 0.5 * ρ
                h = target - c
            else
                h = (target - c) * (BigFloat(0.5 * ρ) / BigFloat(d))
            end
            g, l = _taylor_step(P, Q, c, g, h, w)
            lost = max(lost, l)
            c = d <= 0.5 * ρ ? target : c + h
        end
    end
    return g[1], lost
end

# ---------------------------------------------------------------------------------------
# p > q + 1: Weniger's δ transformation of the partial sums (t-variant, ζ = 1),
# order increased until successive values agree to `goal` bits (the transformation's
# own error estimate; its order does not depend on the working precision w, which only
# has to absorb the cancellation in the alternating weights).

function _weniger(a::Vector{S}, b::Vector{S}, z::S, w::Int, goal::Int) where {S}
    kmax = 2goal + 100
    wi = w + kmax + 64
    v = setprecision(BigFloat, wi) do
        A = S[_toS(S, x) for x in a]
        B = S[_toS(S, x) for x in b]
        Z = _toS(S, z)
        # terms t_0 … t_{kmax+1}
        ts = S[one(S)]
        for k in 0:kmax
            num = Z
            for x in A
                num *= x + k
            end
            den = BigFloat(k + 1)
            for y in B
                den *= y + k
            end
            push!(ts, ts[end] * num / den)
        end
        sums = cumsum(ts)
        ε = ldexp(BigFloat(1), -goal)
        prevδ = nothing
        best = sums[1]
        agreecount = 0
        for k in 2:kmax
            _check_deadline()
            num = zero(S)
            den = zero(S)
            # c_j = (-1)^j C(k,j) (1+j)_{k-1} / (1+k)_{k-1}, updated in j by
            # C(k,j+1)/C(k,j) = (k-j)/(j+1) and (2+j)_{k-1}/(1+j)_{k-1} = (j+k)/(j+1)
            cj = BigFloat(1)
            for i in 0:k-2
                cj *= (1 + i) / BigFloat(1 + k + i)
            end
            for j in 0:k
                ω = ts[j+2]                          # Δs_j = t_{j+1}
                iszero(ω) && return sums[j+1]        # terminates
                coef = cj / ω
                j < k && (cj *= -BigFloat((k - j) * (j + k)) / ((j + 1) * (j + 1)))
                num += coef * sums[j+1]
                den += coef
            end
            δ = num / den
            if prevδ !== nothing && abs(δ - prevδ) <= ε * abs(δ)
                agreecount += 1
                best = δ
                agreecount >= 2 && return δ
            else
                agreecount = 0
                best = δ
            end
            prevδ = δ
        end
        best
    end
    return v, 0.0
end

end # module AccuratePFQ

# On only where an answer is checked (see the top of this file): SymJ's numeric `_₁F₁`,
# `_₂F₁` and `_₃F₂` read it at each call, and use the careful pFq when it is set.
const _ACCURATE_HYPERGEOMETRIC = ScopedValue(false)

# Values remembered while an answer is checked (with_accurate_hypergeometric): a check
# evaluates the same few pFqs again and again (SymJOSR 7.5.1 #177: 9,447 ₂F₁ calls, 36
# distinct, each about 1.2 ms). Keyed by the arguments' values and types (1 and 1.0 are
# isequal, and give different result types), the options and BigFloat's precision.
# Errors are not kept.
struct _PFQCache
    values::Dict{Any,Any}
    lock::ReentrantLock
end
const _ACCURATE_PFQ_CACHE = ScopedValue{Union{Nothing,_PFQCache}}(nothing)

"""
    SymJ.with_accurate_hypergeometric(f)

Call `f()` with SymJ's `_₁F₁`, `_₂F₁` and `_₃F₂` evaluated at numbers by the slow, careful
[`SymJ.accurate_pFq`](@ref) instead of HypergeometricFunctions, which can be wrong near
special values; values are remembered until `f` returns. For code that checks answers
numerically. Outside it, evaluation is as fast as before. Not exported.

```julia
SymJ.with_accurate_hypergeometric() do
    N(ex)
end
```
"""
function with_accurate_hypergeometric(f)
    cache = something(_ACCURATE_PFQ_CACHE[], _PFQCache(Dict{Any,Any}(), ReentrantLock()))
    with(f, _ACCURATE_HYPERGEOMETRIC => true, _ACCURATE_PFQ_CACHE => cache)
end

"""
    SymJ.accurate_pFq(α, β, z; cut = :below, maxbits = nothing)

The generalized hypergeometric function `ₚF_q(α; β; z)` (tuples or vectors `α`, `β` of
numbers, a number `z`), computed in `BigFloat` at a precision raised until two
evaluations agree to the precision of the result type: slow, for checking values where
HypergeometricFunctions can be wrong (near `z = 1`, large parameters, cancellation).
The result has the floating-point type the arguments promote to. On the cut `[1, ∞)`
the value is the one from below; a real `z > 1` is a `DomainError` (pass `complex(z)`).
Inside [`SymJ.with_accurate_hypergeometric`](@ref) values are remembered. Not exported.
"""
function accurate_pFq(α, β, z; cut::Symbol = :below, maxbits::Union{Nothing,Integer} = nothing)
    cache = _ACCURATE_PFQ_CACHE[]
    cache === nothing && return AccuratePFQ.pFq(α, β, z; cut, maxbits)
    T = AccuratePFQ._result_type(α, β, z)
    a, b = Tuple(α), Tuple(β)
    key = (a, map(typeof, a), b, map(typeof, b), z, typeof(z), cut, maxbits, precision(BigFloat))
    v = @lock cache.lock get(cache.values, key, nothing)
    v === nothing || return v::T
    v = AccuratePFQ.pFq(a, b, z; cut, maxbits)
    @lock cache.lock cache.values[key] = v
    return v::T
end
