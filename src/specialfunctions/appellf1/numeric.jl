
# --- Type promotion & domain validation ---

_float_type(::Type{T}) where {T<:AbstractFloat} = T
_float_type(::Type{Complex{T}}) where {T<:AbstractFloat} = T
_float_type(::Type{<:Integer}) = Float64
_float_type(::Type{Rational{T}}) where {T} = Float64
_float_type(::Type{Complex{T}}) where {T<:Real} = _float_type(T)

#     appellf1(a, b1, b2, c, x, y)
#
# Compute Appell's first hypergeometric function ``F_1(a; b_1, b_2; c; x, y)``
# in the floating-point precision of the arguments (`Float64` or `BigFloat`).
#
# For real parameters, `x > 1` or `y > 1` lies on a branch cut and throws a `DomainError`.
function appellf1(a::Number, b1::Number, b2::Number, c::Number, x::Number, y::Number)
    T = promote_type(
        _float_type(typeof(a)), _float_type(typeof(b1)),
        _float_type(typeof(b2)), _float_type(typeof(c)),
        _float_type(typeof(x)), _float_type(typeof(y)),
    )
    is_complex = any(z -> z isa Complex, (a, b1, b2, c, x, y))

    if !is_complex && (x > 1 || y > 1)
        throw(DomainError((x, y), "Appell F1 has branch cuts for real x > 1 or y > 1"))
    end

    S = is_complex ? Complex{T} : T
    return _appellf1(S(a), S(b1), S(b2), S(c), S(x), S(y))
end

# --- Special cases, boundary reductions, and dispatch ---

_is_nonpos_int(z) = isreal(z) && real(z) <= 0 && isinteger(real(z))

function _appellf1(a::S, b1::S, b2::S, c::S, x::S, y::S) where {S<:Union{AbstractFloat,Complex{<:AbstractFloat}}}
    # Check pole at c = 0, -1, -2, ... (unless terminating earlier)
    if _is_nonpos_int(c)
        if !(_is_nonpos_int(a) && real(a) >= real(c)) &&
           !((_is_nonpos_int(b1) && real(b1) >= real(c)) && (_is_nonpos_int(b2) && real(b2) >= real(c)))
            throw(DomainError(c, "Appell F1 is undefined when c is a nonpositive integer"))
        end
    end

    # Trivial evaluation at origin or zero numerator parameter
    (iszero(x) && iszero(y)) && return one(S)
    iszero(a) && return one(S)
    (iszero(b1) && iszero(b2)) && return one(S)

    # Terminating polynomial cases (exact finite sum, valid for all x, y)
    if _is_nonpos_int(a)
        return _appellf1_poly_a(a, b1, b2, c, x, y, -Int(round(real(a))))
    end
    if _is_nonpos_int(b1) && _is_nonpos_int(b2)
        return _appellf1_poly_b(a, b1, b2, c, x, y, -Int(round(real(b1))), -Int(round(real(b2))))
    end

    # Parameter reduction: a == c => (1 - x)^(-b1) * (1 - y)^(-b2)
    if a == c
        return (one(S) - x)^(-b1) * (one(S) - y)^(-b2)
    end

    # Variable reductions to Gauss 2F1:
    # 1. x == y => 2F1(a, b1 + b2; c; x)
    if x == y
        return _gauss_2f1(a, b1 + b2, c, x)
    end
    # 2. x == 0 => 2F1(a, b2; c; y)
    if iszero(x)
        return _gauss_2f1(a, b2, c, y)
    end
    # 3. y == 0 => 2F1(a, b1; c; x)
    if iszero(y)
        return _gauss_2f1(a, b1, c, x)
    end

    # Boundary cases x == 1 or y == 1:
    # F1(a; b1, b2; c; 1, y) = Γ(c)Γ(c - a - b1) / (Γ(c - a)Γ(c - b1)) * 2F1(a, b2; c - b1; y)
    if x == one(S)
        return _appellf1_unit_x(a, b1, b2, c, y)
    end
    if y == one(S)
        return _appellf1_unit_x(a, b2, b1, c, x)
    end

    # General case: series inside unit polydisk, ray ODE continuation outside
    T = real(S)
    r = max(abs(x), abs(y))
    if r <= T(3) / 4
        return _appellf1_ray_series(a, b1, b2, c, x, y, one(T))[1]
    else
        return _appellf1_ray_ode(a, b1, b2, c, x, y)
    end
end

# --- Polynomial & boundary helpers ---

function _appellf1_poly_a(a::S, b1::S, b2::S, c::S, x::S, y::S, N::Int) where {S}
    # F1(-N; b1, b2; c; x, y) = Σ_{k=0}^N (-N)_k / (c)_k * Σ_{m=0}^k ((b1)_m / m! x^m) ((b2)_{k-m} / (k-m)! y^{k-m})
    bx = Vector{S}(undef, N + 1)
    by = Vector{S}(undef, N + 1)
    bx[1] = one(S)
    by[1] = one(S)
    for m in 1:N
        bx[m+1] = bx[m] * (b1 + m - 1) / m * x
        by[m+1] = by[m] * (b2 + m - 1) / m * y
    end
    total = one(S)
    ac_pref = one(S)
    for k in 1:N
        ac_pref *= (a + k - 1) / (c + k - 1)
        inner = zero(S)
        for m in 0:k
            inner += bx[m+1] * by[k-m+1]
        end
        total += ac_pref * inner
    end
    return total
end

function _appellf1_poly_b(a::S, b1::S, b2::S, c::S, x::S, y::S, M::Int, N::Int) where {S}
    total = zero(S)
    xm = one(S)
    for m in 0:M
        yn = one(S)
        sub = zero(S)
        for n in 0:N
            sub += yn
            yn *= (a + m + n) * (b2 + n) / ((c + m + n) * (n + 1)) * y
        end
        total += xm * sub
        xm *= (a + m) * (b1 + m) / ((c + m) * (m + 1)) * x
    end
    return total
end

_gamma_any(z::T) where {T<:AbstractFloat} = real(gamma_stirling(Complex{T}(z)))
_gamma_any(z::Complex{T}) where {T<:AbstractFloat} = gamma_stirling(z)

function _appellf1_unit_x(a::S, b1::S, b2::S, c::S, y::S) where {S}
    real(c - a - b1) <= 0 && throw(DomainError((a, b1, c), "F1 diverges at x = 1 when Re(c - a - b1) ≤ 0"))
    pref = (_gamma_any(c) * _gamma_any(c - a - b1)) / (_gamma_any(c - a) * _gamma_any(c - b1))
    return pref * _gauss_2f1(a, b2, c - b1, y)
end

# --- Gauss 2F1(a, b; c; z) via series + 2nd-order ODE continuation ---

function _gauss_2f1(a::S, b::S, c::S, z::S) where {S}
    iszero(z) && return one(S)
    iszero(a) && return one(S)
    iszero(b) && return one(S)
    if z == one(S)
        real(c - a - b) <= 0 && throw(DomainError((a, b, c), "2F1 diverges at z = 1 when Re(c - a - b) ≤ 0"))
        return (_gamma_any(c) * _gamma_any(c - a - b)) / (_gamma_any(c - a) * _gamma_any(c - b))
    end

    T = real(S)
    ϵ = eps(T)
    maxterms = 400 + 8 * precision(T)

    # Series evaluation at z0 (directly at z if |z| <= 3/4, else at z0 = 1/(2|z|) for continuation)
    use_ode = abs(z) > T(3) / 4
    z0 = use_ode ? inv(2 * abs(z)) : one(T)
    w = z0 * z

    f = one(S)
    df = zero(S)
    term = one(S)
    small = 0
    for k in 1:maxterms
        term *= (a + k - 1) * (b + k - 1) / ((c + k - 1) * k)
        zk = w^k
        df += k * term * (w^(k - 1)) * z
        dt = term * zk
        f += dt
        if abs(dt) <= ϵ * max(one(T), abs(f)) / 1000
            small += 1
            small >= 3 && break
        else
            small = 0
        end
    end
    !use_ode && return f

    # 2F1(a, b; c; t*z) satisfies t(1 - z*t) y'' + (c - (a + b + 1)*z*t) y' - a*b*z y = 0
    P = [
        S[-a * b * z],
        S[c, -(a + b + 1) * z],
        S[zero(S), one(S), -z],
    ]
    Y = _continue_ray(P, S[f, df], z0, (zero(T), inv(z)))
    return Y[1]
end

# --- Ray series for F(t) = F1(a; b1, b2; c; t*x, t*y) and its first two derivatives ---

function _appellf1_ray_series(a::S, b1::S, b2::S, c::S, x::S, y::S, z0::T) where {S,T<:AbstractFloat}
    ϵ = eps(T)
    maxterms = 400 + 8 * precision(T)

    # Maintain vectors of u_m = (b1)_m / m! * x^m and v_n = (b2)_n / n! * y^n
    u = S[one(S)]
    v = S[one(S)]

    f0 = one(S)
    f1 = zero(S)
    f2 = zero(S)

    ac_pref = one(S)
    zpow = one(T)     # z0^k
    zpow_m1 = zero(T) # z0^(k-1)
    zpow_m2 = zero(T) # z0^(k-2)

    small = 0
    for k in 1:maxterms
        push!(u, u[end] * (b1 + k - 1) / k * x)
        push!(v, v[end] * (b2 + k - 1) / k * y)
        ac_pref *= (a + k - 1) / (c + k - 1)

        # Cauchy product A_k = ac_pref * Σ_{m=0}^k u_m v_{k-m}
        ck = zero(S)
        for m in 0:k
            ck += u[m+1] * v[k-m+1]
        end
        Ak = ac_pref * ck

        if k == 1
            zpow_m1 = one(T)
            zpow = z0
        elseif k == 2
            zpow_m2 = one(T)
            zpow_m1 = z0
            zpow = z0 * z0
        else
            zpow_m2 = zpow_m1
            zpow_m1 = zpow
            zpow *= z0
        end

        t0 = Ak * zpow
        f0 += t0
        f1 += k * Ak * zpow_m1
        if k >= 2
            f2 += k * (k - 1) * Ak * zpow_m2
        end

        if k > 6 && abs(t0) <= ϵ * max(one(T), abs(f0)) / 1000
            small += 1
            small >= 3 && break
        else
            small = 0
        end
    end

    return S[f0, f1, f2]
end

# Along the ray, w(t) = F1(a; b1, b2; c; t*x, t*y) = Σ A_k t^k with
# A_k = (a)_k / (c)_k * C_k, where C_k are the Taylor coefficients of
# g(s) = (1 - x s)^(-b1) (1 - y s)^(-b2). Since
#     (1 - x s)(1 - y s) g'(s) = (b1 x + b2 y - (b1 + b2) x y s) g(s),
# the C_k satisfy
#     (k + 1) C_{k+1} = [(x + y) k + b1 x + b2 y] C_k - x y (k - 1 + b1 + b2) C_{k-1},
# and so, with θ = t d/dt,
#     θ(θ + c - 1)(θ + c - 2) w
#       - t [(x + y) θ + b1 x + b2 y](θ + c - 1)(θ + a) w
#       + x y t^2 (θ + b1 + b2)(θ + a)(θ + a + 1) w = 0.
# Using θ = tD, θ² = t²D² + tD, θ³ = t³D³ + 3t²D² + tD, this is a third-order ODE
# with polynomial coefficients; every term carries a factor t, which is divided out.
# Leading coefficient: t^2 (1 - x t)(1 - y t), so the singular points are 0, 1/x, 1/y.

# product of polynomials (coefficients, constant term first)
function _polymul(p::AbstractVector{S}, q::AbstractVector{S}) where {S}
    r = zeros(S, length(p) + length(q) - 1)
    for i in eachindex(p), j in eachindex(q)
        r[i+j-1] += p[i] * q[j]
    end
    r
end

function _appellf1_ode_polynomials(a::S, b1::S, b2::S, c::S, x::S, y::S) where {S}
    o = one(S)
    # each part: (scalar, power of t, cubic polynomial in θ)
    parts = (
        (o, 0, _polymul(_polymul(S[0, o], S[c - 1, o]), S[c - 2, o])),
        (-o, 1, _polymul(_polymul(S[b1 * x + b2 * y, x + y], S[c - 1, o]), S[a, o])),
        (x * y, 2, _polymul(_polymul(S[b1 + b2, o], S[a, o]), S[a + 1, o])),
    )
    P = [zeros(S, 6) for _ in 0:3]   # P[k+1] multiplies D^k; degree ≤ 5 before dividing by t
    for (s, j, p) in parts
        p0, p1, p2, p3 = p
        P[1][j+1] += s * p0
        P[2][j+2] += s * (p1 + p2 + p3)
        P[3][j+3] += s * (p2 + 3p3)
        P[4][j+4] += s * p3
    end
    # all constant terms vanish (θ annihilates constants); divide by t
    return [p[2:end] for p in P]
end

# Continue Y = [w, w', …] from t = z0 to t = 1. Real singular points on (z0, 1) — which
# arise only for complex x > 1 or y > 1 on the branch cut — are passed along a small
# triangle. The side follows IEEE signed zeros, as Julia's functions do: x + 0.0im is the
# limit from above, F(x + i0), and x - 0.0im the limit from below.
function _continue_ray(P::AbstractVector, Y::AbstractVector, z0::T, singular) where {T<:AbstractFloat}
    # singular points on the segment (z0, 1), or so near it that the straight path would
    # crawl past them in steps of their distance (an imaginary part of 1e-17 from rounding,
    # as in SymJOSR's checks): each is passed by a triangle on the side away from it. Points
    # farther off keep the straight path.
    onpath = Tuple{T,T,Int}[]                 # (σ, triangle size r, side)
    for s in singular
        σ = real(s)
        z0 < σ < 1 || continue
        r = min(σ - z0, one(T) - σ) / 3
        for s2 in singular
            s2 === s || (r = min(r, abs(s2 - s) / 3))
        end
        # (r: clear of the path's ends and of the other singular points)
        # (the side by the sign bit, as IEEE signed zeros say: x = X + 0.0im, approached from
        # above, has s = 1/x = 1/X - 0.0im, passed above)
        abs(imag(s)) < r / 4 && push!(onpath, (σ, r, signbit(imag(s)) ? 1 : -1))
    end
    sort!(onpath)
    if isempty(onpath)
        return taylor_continue(P, Y, z0, one(T); singular = singular)
    end
    # waypoints: z0, …, σ - r, σ ∓ i r, σ + r, …, 1
    pts = Complex{T}[z0]
    for (σ, r, side) in onpath
        append!(pts, (σ - r, complex(σ, side * r), σ + r))
    end
    push!(pts, one(T))
    Yc = collect(Y)
    for i in 1:length(pts)-1
        pts[i] == pts[i+1] && continue
        Yc = _continue_segment(P, Yc, pts[i], pts[i+1], singular)
    end
    return Yc
end
function _continue_segment(P::AbstractVector, Y::AbstractVector, tA::Complex{T}, tB::Complex{T}, singular) where {T<:AbstractFloat}
    Δ = tB - tA
    r = length(P) - 1
    S = promote_type(Complex{T}, eltype(Y), map(eltype, P)...)
    Pt = map(0:r) do k
        q = shift_poly(S.(P[k+1]), S(tA))
        S[q[j+1] * Δ^(j - k) for j in 0:length(q)-1]
    end
    U = S[Δ^k * Y[k+1] for k in 0:r-1]
    U = taylor_continue(Pt, U, zero(T), one(T); singular = Tuple((s - tA) / Δ for s in singular))
    return S[U[k+1] / Δ^k for k in 0:r-1]
end

function _appellf1_ray_ode(a::S, b1::S, b2::S, c::S, x::S, y::S) where {S}
    T = real(S)
    rmax = max(abs(x), abs(y))
    # Choose starting point z0 inside |t*x|, |t*y| <= 1/2 so the ray series converges rapidly
    z0 = min(T(1) / 2, inv(2 * rmax))

    Y0 = _appellf1_ray_series(a, b1, b2, c, x, y, z0)
    P = _appellf1_ode_polynomials(a, b1, b2, c, x, y)
    singular = (zero(T), inv(x), inv(y))

    Y1 = _continue_ray(P, Y0, z0, singular)
    return Y1[1]
end
