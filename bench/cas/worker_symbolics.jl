# Symbolics (SymbolicUtils terms), with SymbolicLimits for limits (Symbolics.limit) and
# SymbolicIntegration for integrals; Nemo and Groebner load its factoring and polynomial
# solving
const T_START = time()
using Symbolics, Nemo, Groebner
import SymbolicLimits, SymbolicIntegration, TermInterface
import SpecialFunctions, PolyLog, HypergeometricFunctions
using Symbolics: unwrap
using TermInterface: iscall, operation, arguments
const NAMES = (:x, :y, :z, :w, :t, :a, :b, :c, :d, :n,
               :v1, :v2, :v3, :v4, :v5, :v6, :v7, :v8, :v9, :v10, :v11, :v12)
const VAR = Dict{Symbol,Any}(v => Symbolics.variable(v) for v in NAMES)
# exact π and ℯ: identity(π) and exp of a constant 1
const ONE = SymbolicUtils.Const{SymbolicUtils.SymReal}(1)
VAR[:π] = Num(SymbolicUtils.maketerm(typeof(unwrap(VAR[:x])), identity, Any[π], nothing))
VAR[:ℯ] = Num(exp(ONE))
EXACT(k) = Num(k)
num(e) = e isa Num ? e : Num(e)

const UNAVAILABLE = (:gcd,)                       # no polynomial gcd for Symbolics expressions
EXPAND(f) = Symbolics.expand(f)
# factor_use_nemo gives a repeated factor as a power
function FACTOR(f)
    u, fs = Symbolics.factor_use_nemo(f)
    out = map(fs) do g
        e = unwrap(g)
        k = iscall(e) && operation(e) === (^) ? SymbolicUtils.unwrap_const(arguments(e)[2]) : nothing
        k isa Integer ?
            (Num(arguments(e)[1]), Int(k)) : (g, 1)
    end
    (u, out)
end
CANCEL(f) = simplify_fractions(f)
APART(f, x) = partial_frac_decomposition(f, x)
DIFF(f, x, k) = expand_derivatives((Differential(x)^k)(f))
SOLVE(l, r, x) = symbolic_solve(num(l) ~ num(r), x)
LINSOLVE(eqs, vars) = symbolic_linear_solve([num(l) ~ num(r) for (l, r) in eqs], vars)
# SymbolicLimits takes exp, log and the rational operations only, and asks for other powers
# to be given through them: u^v (v not an integer) as exp(v log u), sqrt(u) as exp(log(u)/2)
function explog(e)
    iscall(e) || return e
    op, as = operation(e), map(explog, arguments(e))
    if op === (^)
        k = SymbolicUtils.unwrap_const(as[2])
        k isa Integer && return as[1]^k
        return exp(as[2] * log(as[1]))
    elseif op === sqrt
        return exp(log(as[1]) / 2)
    elseif op === cbrt
        return exp(log(as[1]) / 3)
    end
    # (unchanged calls kept: rebuilding identity(π) would make it a float)
    all(isequal(a, b) for (a, b) in zip(as, arguments(e))) ? e : op(as...)
end
function LIMIT(f, x, x0, dir)
    f = explog(unwrap(num(f)))
    h = x0 isa Num ? SymbolicUtils.unwrap_const(unwrap(x0)) : x0
    (h isa Number && isinf(h)) && return Symbolics.limit(f, unwrap(x), h)
    Symbolics.limit(f, unwrap(x), h, dir === :+ ? :right : dir === :- ? :left : :both)
end
# ℯ is exp(1) here (see VAR[:ℯ]); SymbolicIntegration's rules and Risch method know exp(u),
# not exp(1)^u, so ℯ^u is given to it as exp(u)
function exppow(e)
    iscall(e) || return e
    op, as = operation(e), map(exppow, arguments(e))
    if op === (^) && iscall(as[1]) && operation(as[1]) === exp &&
       isequal(SymbolicUtils.unwrap_const(arguments(as[1])[1]), 1)
        return exp(as[2])
    end
    all(isequal(a, b) for (a, b) in zip(as, arguments(e))) ? e : op(as...)
end
INTEGRATE(f, x) = SymbolicIntegration.integrate(Num(exppow(unwrap(num(f)))), x)
# no answer: nothing (solve, partial fractions), roots_of placeholders, or an integral
# returned unevaluated
UNSOLVED(op, out) = out === nothing || occursin("roots_of", string(out)) || occursin("∫", string(out))

function EVAL(ex, vals)
    # a complex answer with symbolic parts (SymbolicIntegration's complex logs)
    if ex isa Complex{Num}
        re, im_ = EVAL(real(ex), vals), EVAL(imag(ex), vals)
        return re === nothing || im_ === nothing ? nothing : re + im * im_
    end
    ex isa Num || ex isa SymbolicUtils.BasicSymbolic || return ex isa Number ? ex : nothing
    # real values first; if that fails (log of a negative, say), complex ones, as the
    # other systems' evaluation does
    for cplx in (false, true)
        u = try
            d = Dict{Any,Any}(unwrap(VAR[v]) => (cplx ? complex(p) : p) for (v, p) in vals)
            SymbolicUtils.unwrap_const(SymbolicUtils.substitute(unwrap(ex), d; fold = Val(true)))
        catch
            nothing
        end
        u isa Number && return u
    end
    nothing
end
function NTERMS(ex)
    e = unwrap(ex)
    iscall(e) && operation(e) === (+) ? length(arguments(e)) : 1
end
DENDEG(ex, x) = Symbolics.degree(Symbolics.denominator(num(ex)), x)
CLEARCACHE() = nothing
VERSIONS() = [("Symbolics", string(pkgversion(Symbolics))), ("SymbolicUtils", string(pkgversion(SymbolicUtils))),
              ("SymbolicLimits", string(pkgversion(SymbolicLimits))), ("SymbolicIntegration", string(pkgversion(SymbolicIntegration)))]
include("core.jl")
