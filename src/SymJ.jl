"""
    SymJ

Symbolic manipulation with a single concrete, hash-carrying node type, eager
canonicalization of sums, products and powers, exact numbers, and support for the
TermInterface v2 contract. See `docs/src/design/` for the design.
"""
module SymJ

using TermInterface
using RuntimeGeneratedFunctions
using Base.ScopedValues: ScopedValue, with
import GruntzLimit
import LinearAlgebra
import OrderedCollections: OrderedDict
import Primes
import Primes: factor, isprime, nextprime, prevprime, prime, totient, divisors
using GruntzLimit: GruntzError
import CommonEq: Eq, Lt, Le, Gt, Ge, Ne, ⩵, ≪, ≦, ≫, ≧, ≶, ≷
RuntimeGeneratedFunctions.init(@__MODULE__)
import TermInterface: isexpr, iscall, head, children, operation, arguments, maketerm

# the everyday names; the rest of the interface is `public` (see commands.jl), brought
# into scope by `using SymJ.Commands` (the common ones) or `using SymJ.All` (all of them)
export Sym, @syms
export lambdify, free_symbols, subs, has
export expand, factor, simplify
export cancel, apart
export solve, limit, series, integrate
export OrderedDict     # (OrderedCollections'): the solutions of a system; exported so they print as OrderedDict(…)
export assuming, @assume, @assuming, refine, ℤ, ℚ, ℝ, ℂ, Integers, Rationals, Reals, Complexes, Smooth, Continuous
export Relation, lhs, rhs, Eq, Lt, Le, Gt, Ge, Ne, ⩵, ≪, ≦, ≫, ≧, ≶, ≷

include("core/numbers.jl")
include("core/types.jl")
include("core/deadline.jl")
include("core/arithmetic.jl")
include("core/functions.jl")
include("core/mathfunctions.jl")
include("specialfunctions/lambertw.jl")
include("specialfunctions/fresnel.jl")
include("calculus/calculus.jl")
include("expressions/manipulation.jl")
include("calculus/quadrature.jl")
include("polynomials/poly.jl")
include("polynomials/polydiv.jl")
include("polynomials/polygcd.jl")
include("polynomials/modgcd.jl")
include("polynomials/rational.jl")
include("polynomials/squarefree.jl")
include("polynomials/factor.jl")
include("core/primes.jl")
include("polynomials/vanhoeij.jl")
include("polynomials/eez.jl")
include("polynomials/factorext.jl")
include("polynomials/ratfun.jl")
include("polynomials/apart.jl")
include("polynomials/decompose.jl")
include("core/iteration.jl")
include("core/terminterface.jl")
include("core/relations.jl")
include("solve/solve.jl")
include("polynomials/quintic.jl")
include("core/intervals.jl")
include("solve/linsolve.jl")
include("solve/diophantine.jl")
include("solve/ineqsystems.jl")
include("core/assumptions.jl")
include("core/cases.jl")
include("solve/solveset.jl")
include("calculus/limit.jl")
include("expressions/simplify.jl")
include("expressions/factortrig.jl")
include("expressions/trigcombine.jl")
include("core/complexparts.jl")
include("matrices/linalg.jl")
include("expressions/radsimp.jl")
include("matrices/normalforms.jl")
include("expressions/piecewise.jl")
include("core/enclose.jl")
include("calculus/summation.jl")
include("solve/recurrence.jl")
include("expressions/gammasimp.jl")
include("calculus/ode.jl")
include("calculus/laplace.jl")
include("expressions/patterns.jl")
include("expressions/simprules.jl")
include("expressions/rewrite.jl")
include("expressions/identify.jl")
include("core/points.jl")
include("calculus/series.jl")
include("calculus/definite.jl")
include("calculus/integrate.jl")
include("polynomials/resultant.jl")
include("polynomials/minpoly.jl")
include("polynomials/groebner.jl")
include("solve/nlsolve.jl")
include("polynomials/realroots.jl")
include("polynomials/rootof.jl")
include("solve/chebzeros.jl")
include("core/lambdify.jl")
include("solve/fsolve.jl")
# SpecialFunctions, HypergeometricFunctions and PolyLog on expressions
include("specialfunctions/specialfunctions.jl")
include("specialfunctions/hypergeometric_accurate.jl")
include("specialfunctions/hypergeometric.jl")
include("specialfunctions/polylog.jl")
include("core/show.jl")
_more_asin_values!()
include("precompile.jl")
# (after the precompile workload: on Julia 1.12 any submodule defined before it, even an
# empty one, brought back #230 — with Test or JSON loaded first, the first show of an
# expression re-inferred SymJ's printing code for minutes, `@syms x` at the REPL too)
include("specialfunctions/appellf1.jl")
include("repl.jl")
include("commands.jl")

end
