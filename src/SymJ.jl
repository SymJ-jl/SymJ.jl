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
export assuming, @assume, @assuming, refine, ℤ, ℚ, ℝ, ℂ, Integers, Rationals, Reals, Complexes
export Relation, lhs, rhs, Eq, Lt, Le, Gt, Ge, Ne, ⩵, ≪, ≦, ≫, ≧, ≶, ≷

include("numbers.jl")
include("types.jl")
include("deadline.jl")
include("arithmetic.jl")
include("functions.jl")
include("mathfunctions.jl")
include("lambertw.jl")
include("fresnel.jl")
include("calculus.jl")
include("manipulation.jl")
include("quadrature.jl")
include("poly.jl")
include("polydiv.jl")
include("polygcd.jl")
include("modgcd.jl")
include("rational.jl")
include("squarefree.jl")
include("factor.jl")
include("primes.jl")
include("vanhoeij.jl")
include("eez.jl")
include("factorext.jl")
include("ratfun.jl")
include("apart.jl")
include("decompose.jl")
include("iteration.jl")
include("terminterface.jl")
include("relations.jl")
include("solve.jl")
include("quintic.jl")
include("intervals.jl")
include("linsolve.jl")
include("diophantine.jl")
include("ineqsystems.jl")
include("assumptions.jl")
include("cases.jl")
include("solveset.jl")
include("limit.jl")
include("simplify.jl")
include("factortrig.jl")
include("trigcombine.jl")
include("complexparts.jl")
include("linalg.jl")
include("radsimp.jl")
include("normalforms.jl")
include("piecewise.jl")
include("enclose.jl")
include("summation.jl")
include("recurrence.jl")
include("gammasimp.jl")
include("ode.jl")
include("laplace.jl")
include("patterns.jl")
include("simprules.jl")
include("rewrite.jl")
include("identify.jl")
include("points.jl")
include("series.jl")
include("definite.jl")
include("integrate.jl")
include("resultant.jl")
include("minpoly.jl")
include("groebner.jl")
include("nlsolve.jl")
include("realroots.jl")
include("rootof.jl")
include("chebzeros.jl")
include("lambdify.jl")
include("fsolve.jl")
# SpecialFunctions, HypergeometricFunctions and PolyLog on expressions
include("specialfunctions.jl")
include("hypergeometric_accurate.jl")
include("hypergeometric.jl")
include("polylog.jl")
include("show.jl")
_more_asin_values!()
include("precompile.jl")
# (after the precompile workload: on Julia 1.12 any submodule defined before it, even an
# empty one, brought back #230 — with Test or JSON loaded first, the first show of an
# expression re-inferred SymJ's printing code for minutes, `@syms x` at the REPL too)
include("appellf1.jl")
include("repl.jl")
include("commands.jl")

end
