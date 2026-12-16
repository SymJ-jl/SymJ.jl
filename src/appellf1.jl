# Appell's first hypergeometric function F1, numerically and on expressions.
#
# The numeric code in appellf1/ is the MIT-licensed AppellF1 package (John Verzani,
# 2026). It was implemented from first principles, from the published mathematics only,
# without reference to any GPL or otherwise licensed implementation of F1:
#
#  1. DLMF, Chapter 16, §16.13–16.16: the series, the system of partial differential
#     equations, reductions in the parameters and variables, and transformations to
#     Gauss's ₂F₁.
#  2. F. D. Colavecchia, G. Gasaneo and J. E. Miraglia, "Numerical evaluation of Appell's
#     F1 hypergeometric function", Computer Physics Communications 138 (2001) 29–43: the
#     method of analytic continuation by the third-order linear ODE along a ray (zx, zy).
#  3. Standard numerical analysis: the reflection formula, upward recurrence and Stirling's
#     series with exact Bernoulli numbers (Akiyama–Tanigawa) for Γ of complex arguments in
#     any precision (appellf1/gamma.jl); Taylor series continuation of linear ODEs with
#     polynomial coefficients (appellf1/taylor_ode.jl).
#
# The tests' reference values were computed with mpmath's appellf1 (BSD-3) at 70 digits;
# no mpmath code is included.

module AppellF1Numeric
import ..SymJ: _check_deadline     # (taylor_continue: SymJ's time limit)
include("appellf1/gamma.jl")
include("appellf1/taylor_ode.jl")
include("appellf1/numeric.jl")
end

"""
    SymJ.appellf1(a, b1, b2, c, x, y)

Appell's first hypergeometric function
``F_1(a; b_1, b_2; c; x, y) = \\sum_{m,n} \\frac{(a)_{m+n} (b_1)_m (b_2)_n}{(c)_{m+n} m!\\, n!} x^m y^n``.

With numbers it is computed in the precision of the arguments (`Float64`, `BigFloat`,
real or complex), continued analytically outside `|x|, |y| < 1`; for real parameters
`x > 1` or `y > 1` is on a branch cut (a `DomainError`). With an expression among the
arguments it is an unevaluated function, which `N`, `diff` and `lambdify` know:
F1 is 1 at `x = y = 0`, and ₂F₁ when `x = 0`, `y = 0` or `x = y`. Not exported.

```julia
SymJ.appellf1(0.3, 1.2, -0.7, 2.5, -0.2, 0.1)     # 0.9655566246772705
@syms x y
diff(SymJ.appellf1(1, 2, 3, 4, x, y), x)           # (3/2)*appellf1(2, 3, 3, 5, x, y)
```
"""
appellf1(a::Number, b1::Number, b2::Number, c::Number, x::Number, y::Number) =
    AppellF1Numeric.appellf1(a, b1, b2, c, x, y)
for sig in _symbolic_signatures(6)
    args = [Symbol(:a, i) for i in 1:6]
    @eval appellf1($([:($a::$T) for (a, T) in zip(args, sig)]...)) = apply_function(:appellf1, Sym[$(args...)])
end

# exact reductions: F1(a; b1, b2; c; 0, 0) = 1, as at a = 0 or b1 = b2 = 0;
# F1(a; b1, b2; c; 0, y) = ₂F₁(a, b2; c; y), F1(…; x, 0) = ₂F₁(a, b1; c; x) and
# F1(a; b1, b2; c; x, x) = ₂F₁(a, b1 + b2; c; x) (DLMF 16.16.1)
function _appellf1_eval(args::Vector{Sym})
    a, b1, b2, c, x, y = args
    (iszero(a) || (iszero(b1) && iszero(b2)) || (iszero(x) && iszero(y))) && return ONE
    iszero(x) && return apply_function(:_₂F₁, Sym[a, b2, c, y])
    iszero(y) && return apply_function(:_₂F₁, Sym[a, b1, c, x])
    _eq(x, y) && return apply_function(:_₂F₁, Sym[a, b1 + b2, c, x])
    nothing
end

# ∂F1/∂x = a b1/c F1(a + 1; b1 + 1, b2; c + 1; x, y), and in y the same with b2
# (DLMF 16.13.1, term by term); no closed form in the parameters
function _appellf1_diff(args::Vector{Sym}, i::Int)
    a, b1, b2, c, x, y = args
    i == 5 && return a * b1 / c * appellf1(a + 1, b1 + 1, b2, c + 1, x, y)
    i == 6 && return a * b2 / c * appellf1(a + 1, b1, b2 + 1, c + 1, x, y)
    nothing
end

# The value of an expression. On the cuts, x > 1 or y > 1, it is the one from below, as for
# ₂F₁ (hypergeometric.jl): 1 - x has the argument π there, as in (1 - x)^(-b1). (Evaluation
# gives x + 0.0im, which is above by the signed zero that appellf1 of numbers follows.)
_appellf1_value(a, b1, b2, c, x, y) =
    AppellF1Numeric.appellf1(a, b1, b2, c, HypergeometricSupport._below_cut(x), HypergeometricSupport._below_cut(y))

register_function!(:appellf1; julia = _appellf1_value, eval = _appellf1_eval, diff = _appellf1_diff)
