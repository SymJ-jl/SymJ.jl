# Analytic continuation of a solution of a linear ODE with polynomial coefficients,
#
#     P_r(z) y⁽ʳ⁾ + … + P_1(z) y' + P_0(z) y = 0,
#
# along a real segment, by Taylor series. Each step expands the solution about the
# current point z₀: with t = z - z₀ and y = Σ cₙ tⁿ, the coefficient of tⁿ in
# Σₖ Pₖ(z₀ + t) y⁽ᵏ⁾ gives cₙ₊ᵣ from c₀, …, cₙ₊ᵣ₋₁ (a recurrence, since the shifted
# Pₖ are polynomials). A step is a fraction of the distance to the nearest singular
# point (a zero of P_r), where the series converges geometrically, so the result is
# accurate to the precision of the number type, Float64 or BigFloat alike.

#     shift_poly(p, z0)
#
# Coefficients of `q(t) = p(z0 + t)`, given those of `p(z)` (constant term first).
function shift_poly(p::AbstractVector, z0)
    S = promote_type(eltype(p), typeof(z0))
    q = collect(S, p)
    n = length(q)
    # repeated synthetic division by (z - z0)
    for i in 1:n-1
        for j in n-1:-1:i
            q[j] += z0 * q[j+1]
        end
    end
    q
end

# (m+1)(m+2)⋯(m+k)
_rising(m::Integer, k::Integer) = prod((m + i for i in 1:k); init = 1)

#     taylor_step(P, Y, z0, h; maxterms)
#
# One step from `z0` to `z0 + h`. `P[k+1]` holds the coefficients of Pₖ in `z`
# (k = 0, …, r) and `Y = [y(z0), y'(z0), …, y⁽ʳ⁻¹⁾(z0)]`. Returns the same derivatives at
# `z0 + h`. `|h|` must be less than the distance from `z0` to the zeros of P_r.
function taylor_step(P::AbstractVector, Y::AbstractVector, z0::T, h::T;
                     maxterms::Integer = 200 + 4 * precision(T)) where {T<:AbstractFloat}
    r = length(P) - 1
    length(Y) == r || throw(ArgumentError("taylor_step: need $r initial values, got $(length(Y))"))
    S = promote_type(eltype(Y), map(eltype, P)...)
    Q = [shift_poly(S.(p), z0) for p in P]                    # Pₖ(z0 + t)
    qr0 = Q[r+1][1]
    iszero(qr0) && throw(ArgumentError("taylor_step: z0 = $z0 is a singular point"))
    c = S[Y[i+1] / factorial(i) for i in 0:r-1]               # Taylor coefficients
    ϵ = eps(real(float(one(S))))
    habs = abs(h)
    small = 0
    n = 0
    while true
        n >= maxterms && error("taylor_step: the series did not converge; take a smaller step")
        acc = zero(S)
        for k in 0:r, j in 0:min(n, length(Q[k+1]) - 1)       # m = n - j ≥ 0
            m = n - j
            (k == r && j == 0) && continue                     # the unknown cₙ₊ᵣ
            acc += Q[k+1][j+1] * _rising(m, k) * c[m+k+1]
        end
        push!(c, -acc / (qr0 * _rising(n, r)))
        n += 1
        # stop once the last r + 1 terms are negligible at |t| = |h|, three times running
        if n > 2r
            L = length(c)
            tail = maximum(abs(c[L-i]) * habs^(L - 1 - i) for i in 0:r)
            scale = max(one(ϵ), abs(c[1]))
            if tail <= ϵ * scale / 1000
                small += 1
                small >= 3 && break
            else
                small = 0
            end
        end
    end
    # y⁽ⁱ⁾(z0 + h) = Σₘ m!/(m-i)! cₘ h^(m-i), by Horner
    N = length(c) - 1
    out = Vector{S}(undef, r)
    for i in 0:r-1
        acc = zero(S)
        for m in N:-1:i
            acc = acc * h + _rising(m - i, i) * c[m+1]
        end
        out[i+1] = acc
    end
    out
end

#     taylor_continue(P, Y, za, zb; singular = (), fraction = 1/2, maxstep = Inf, maxsteps = 10^5)
#
# Continue the solution with derivatives `Y` at `za` along the real segment to `zb`,
# in steps of `fraction` times the distance to the nearest point of `singular` (the
# zeros of P_r, real or complex), and at most `maxstep`. Returns the derivatives at `zb`.
# The segment must not pass through a singular point; a path that nearly does, taking
# more than `maxsteps` steps, is an error. SymJ's time limit (with_time_limit) is checked
# at each step.
function taylor_continue(P::AbstractVector, Y::AbstractVector, za::T, zb::T;
                         singular = (), fraction = 1 // 2, maxstep = T(Inf), maxsteps::Integer = 10^5) where {T<:AbstractFloat}
    for s in singular
        if isreal(s) && min(za, zb) <= real(s) <= max(za, zb)
            throw(ArgumentError("taylor_continue: the path from $za to $zb meets the singular point $s"))
        end
    end
    z = za
    Yc = collect(Y)
    dir = sign(zb - za)
    nsteps = 0
    while z != zb
        _check_deadline()
        (nsteps += 1) > maxsteps &&
            throw(ArgumentError("taylor_continue: more than $maxsteps steps from $za to $zb (a singular point near the path)"))
        ρ = isempty(singular) ? T(Inf) : minimum(abs(z - s) for s in singular)
        iszero(ρ) && throw(ArgumentError("taylor_continue: the path meets a singular point"))
        step = min(T(fraction) * ρ, T(maxstep))
        if abs(zb - z) <= step
            Yc = taylor_step(P, Yc, z, zb - z)
            z = zb
        else
            Yc = taylor_step(P, Yc, z, dir * step)
            z += dir * step
        end
    end
    Yc
end
