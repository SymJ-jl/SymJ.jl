# The functions that are part of SymJ's interface but not exported: called qualified
# (`SymJ.dsolve`), or brought into scope by `using SymJ.All` (all of them) or `using
# SymJ.Commands` (the common ones, _COMMON). One list feeds both the `public`
# declarations and the submodules' exports. Parameters
# (`SymJ.parameter`, …) are left out while their shared-name question is open, as are
# internals that happen to have docstrings (`add`, `kind`, the node kinds, `ONE`).
const _COMMANDS = (
    # solving
    :solveset, :interval, :singularities, :fsolve, :rsolve, :dsolve, :infinitesimals, :linear_eq_to_matrix,
    :real_roots, :root_intervals, :roots, :lambertw,
    # calculus
    :summation, :harmonic, :residue, :Integral, :laplace_transform,
    :Integrator, :register_integrator!, :registered_integrator,
    :inverse_laplace_transform, :piecewise, :piecewise_fold, :heaviside, :dirac,
    :fresnels, :fresnelc, :gradient, :jacobian, :hessian, :divergence, :curl, :laplacian,
    # numbers, simplification and rewriting
    :N, :evalf, :nsimplify, :unwrap_const, :rewrite, :expand_trig, :expand_log, :expand_numer, :together,
    :horner, :gather, :cse, :decompose, :radsimp, :simplify_denominator, :simplify_trig, :simplify_hyperbolic, :factor_trig, :combine_trig,
    :simplify_log, :simplify_powers, :simplify_radicals, :simplify_rational, :simplify_gamma,
    # expressions and polynomials
    :isconstant, :coeff, :numer_denom, :lambdify_expr, :minimal_polynomial,
    :factor_squarefree, :squarefree_part, :nterms, :divexact, :estimate_expand_size,
    :with_time_limit, :TimeLimitExceeded, :time_remaining_before_limit, :appellf1, :repl_fast_completion,
    :Poly, :ispolynomial, :coefficients, :degree, :RootOf, :allvalues,
    :resultant, :discriminant, :groebner, :reduced, :gens, :exponent_vectors, :divides,
    # integers and primes (Primes.jl's functions, with methods for Sym)
    :factorint, :isprime, :nextprime, :prevprime, :prime, :totient, :divisors,
    # linear algebra
    :rref, :charpoly, :jordan_form, :permanent, :rotation_matrix, :hermite_normal_form,
    :hermite_normal_decomp, :smith_normal_form, :smith_normal_decomp,
    # patterns and rules
    Symbol("@rule"), Symbol("@pattern"), :rule, :pattern, :register_function!,
    # constants and the cases of an answer
    :PI, :E, :IM, :oo, :zoo, :Cases,
)

eval(Expr(:public, _COMMANDS...))

# the common ones, for SymJ.Commands: no types, timers, errors, rules or rarely used
# forms; all of them public (_COMMANDS)
const _COMMON = (
    :solveset, :singularities, :fsolve, :rsolve, :dsolve, :real_roots,
    :summation, :residue, :laplace_transform, :inverse_laplace_transform,
    :piecewise, :heaviside, :dirac,
    :gradient, :jacobian, :hessian, :divergence, :curl, :laplacian,
    :N, :evalf, :unwrap_const, :nsimplify, :rewrite, :expand_trig, :expand_log, :expand_numer, :together,
    :gather, :coeff, :numer_denom, :radsimp, :simplify_trig, :simplify_hyperbolic, :factor_trig, :combine_trig,
    :simplify_log, :simplify_powers, :simplify_radicals, :simplify_rational,
    :lambertw, :Poly, :coefficients, :degree, :resultant, :discriminant, :groebner, :factor_squarefree,
    :factorint, :isprime, :nextprime, :prevprime, :prime, :totient, :divisors,
    :rref, :charpoly, :jordan_form,
    :PI, :E, :IM, :oo,
)
let extra = setdiff(_COMMON, _COMMANDS)
    isempty(extra) || error("SymJ._COMMON: not public commands: $extra")
end

# a submodule that brings `names` of SymJ into scope and exports them
_using_exporting(names) = (Expr(:using, Expr(:(:), Expr(:., :., :., :SymJ), (Expr(:., n) for n in names)...)),
                           Expr(:export, names...))

"""
    SymJ.Commands

A module that exports the commonly used of SymJ's unexported functions: after `using
SymJ.Commands`, `dsolve`, `summation`, `N`, `rref`, `simplify_trig`, `groebner` and the
like are in scope, as are the constants `PI`, `E`, `IM` and `oo` (∞). Types, time limits,
rules and the rarer forms are left out; [`SymJ.All`](@ref) has every public name. Plain
`using SymJ` keeps the smaller set of names; the others are `public` and can always be
written `SymJ.dsolve` and so on.

A name exported by another package loaded the same way (`gradient` in ForwardDiff, say)
is an error only where it is used unqualified; qualify it there.

```julia
using SymJ, SymJ.Commands
@syms x y()
dsolve(y'(x) ~ y(x), y(x))
```
"""
module Commands
import ..SymJ
foreach(e -> eval(e), SymJ._using_exporting(SymJ._COMMON))
end

"""
    SymJ.All

A module that exports all of SymJ's public but unexported names: those of
[`SymJ.Commands`](@ref) and the rest, such as `Integral`, `Cases`, `gens`,
`with_time_limit`, `@rule` and `zoo` (complex ∞).

```julia
using SymJ, SymJ.All
```
"""
module All
import ..SymJ
foreach(e -> eval(e), SymJ._using_exporting(SymJ._COMMANDS))
end
