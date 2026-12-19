# Γ(z) for complex z in any floating point precision.
#
# SpecialFunctions.jl covers Float64 (real and complex) and real BigFloat, but not
# complex BigFloat. This uses the reflection formula, an upward shift and Stirling's
# series with exact Bernoulli numbers.

const _BERNOULLI_EVEN = Rational{BigInt}[]

#     bernoulli_even(n)
#
# The Bernoulli numbers `[B₂, B₄, …, B₂ₙ]`, exactly (Akiyama–Tanigawa algorithm), cached.
function bernoulli_even(n::Integer)
    if length(_BERNOULLI_EVEN) < n
        N = 2n
        A = Vector{Rational{BigInt}}(undef, N + 1)
        B = Vector{Rational{BigInt}}(undef, N + 1)
        for m in 0:N
            A[m+1] = 1 // big(m + 1)
            for j in m:-1:1
                A[j] = j * (A[j] - A[j+1])
            end
            B[m+1] = A[1]                      # Bₘ (with B₁ = +1/2; only even ones kept)
        end
        empty!(_BERNOULLI_EVEN)
        append!(_BERNOULLI_EVEN, (B[2k+1] for k in 1:n))
    end
    view(_BERNOULLI_EVEN, 1:n)
end

#     gamma_stirling(z::Complex{T})
#
# Γ(z) to the precision of `T`. Poles (z = 0, -1, -2, …) give an infinite or NaN value;
# test for them first.
function gamma_stirling(z::Complex{T}) where {T<:AbstractFloat}
    if real(z) < 1 // 2                         # Γ(z) Γ(1 - z) = π / sin(πz)
        return T(pi) / (sinpi(z) * gamma_stirling(one(T) - z))
    end
    p = precision(T)
    R = T(max(10, p ÷ 2))                       # shift until Re(w) ≥ R: Γ(z) = Γ(w) / (z)ₖ
    w = z
    shift = one(Complex{T})
    while real(w) < R
        shift *= w
        w += 1
    end
    # log Γ(w) ≈ (w - 1/2) log w - w + log(2π)/2 + Σₖ B₂ₖ / (2k (2k-1) w^(2k-1))
    lg = (w - one(T) / 2) * log(w) - w + log(2 * T(pi)) / 2
    w2 = w * w
    wpow = w
    bern = bernoulli_even(max(30, p ÷ 3))
    for k in eachindex(bern)
        B = bern[k]
        term = (T(numerator(B)) / T(denominator(B))) / (2k * (2k - 1)) / wpow
        lg += term
        abs(term) <= eps(T) * abs(lg) && break
        wpow *= w2
    end
    exp(lg) / shift
end
