# SymJ

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://symj-jl.github.io/SymJ.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://symj-jl.github.io/SymJ.jl/dev/)
[![Build Status](https://github.com/SymJ-jl/SymJ.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/SymJ-jl/SymJ.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/SymJ-jl/SymJ.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/SymJ-jl/SymJ.jl)
[![CAS comparison, verified of 311: SymJ 310, RSSN 308, Giac 305, Symbolics 297, SymPy 296](https://img.shields.io/badge/CAS%20comparison%2C%20verified%20of%20311-SymJ%20310%20%C2%B7%20RSSN%20308%20%C2%B7%20Giac%20305%20%C2%B7%20Symbolics%20297%20%C2%B7%20SymPy%20296-2f8a4c)](https://rawcdn.githack.com/SymJ-jl/SymJ.jl/b2bda73adb2124578b5409b49e3a9393cc5d24fc/bench/cas/results/cas_comparison.html)

SymJ is a Claude-programmed computer algebra system for Julia, along the lines of [SymPy](https://www.sympy.org/en/index.html) and [Giac](https://www-fourier.univ-grenoble-alpes.fr/~parisse/giac.html), both of which have Julia interfaces. Unlike SymPy and Giac, which Julia reaches through wrappers, SymJ is written entirely in Julia.

A few ideas run through the package:

* Variables are made with the `@syms` macro or related functions, and generic Julia code (arithmetic operations and mathematical functions) builds symbolic expressions from them.

* Expressions are kept in a canonical form as they are built, so like terms are combined.

* Numbers stay exact unless a floating point number is involved.

* Expressions are callable: an expression in one variable evaluates at a number to a Julia number (`u(3)`); pairs substitute (`(x^2 + y)(x => 2)` is `y + 4`).

SymPy was an inspiration for SymJ. The development of SymJ was greatly aided by a review of the large issue tracker of the SymPy project.

```julia
using SymJ
@syms x y f()

(x + y)^2 - (x + y)^2             # 0
sqrt(Sym(8))                      # 2*sqrt(2)
sin(Sym(π)/3)                     # sqrt(3)/2
expand((x + 1)^3)                 # x^3 + 3*x^2 + 3*x + 1
diff(sin(x)^2, x)                 # 2*cos(x)*sin(x)
(x^2 + y)(x => 2)                 # y + 4
u = x^2 - 2
u(3), u(1.5), u(big(2.0))         # (7, 0.25, 2.0) -- callable like a function
f = lambdify(sin(x) * y, x, y)    # compiled: as fast as hand-written Julia
f(1.0, 2.0)
f(x, log(Sym(2), x))              # f(x, log(2, x))
cancel((x^2 - 1)/(x^2 + 2x + 1))  # (x - 1)/(x + 1)
solve(x^2 - 2 ~ 0, x)             # [-sqrt(2), sqrt(2)]
```

## Benchmarks

The CAS badge compares SymJ (with
SymJIntegrate for integrals), Symbolics (with GruntzLimit and
RischIntegrate), SymPy, Giac and RSSN on 311 problems: expansion, factoring, gcds, rational
functions, partial fractions, derivatives, equations, limits and
integrals. It counts the answers that check out numerically. The
[comparison](https://rawcdn.githack.com/SymJ-jl/SymJ.jl/b2bda73adb2124578b5409b49e3a9393cc5d24fc/bench/cas/results/cas_comparison.html)
has the numbers by area, the times, and each system's answer to each
problem; see `bench/cas`.

For more thorough benchmarking, [casbench.github.io](https://casbench.github.io/)
has "reproducible, verified and dated benchmarks" of computer algebra systems, Julia
packages (including [SymJ](https://casbench.github.io/results/systems/symj-jl/)) and
other systems.

## Notes on Julia versions

SymJ works on Julia 1.12 and later, but the experience differs by version. Times are rough, from one machine:

| Julia version           | Load time | Precompile time | REPL Ctrl-R freeze | `exit()` waits on hints | TAB after a call waits |
|:------------------------|----------:|----------------:|:-------------------|:------------------------|:-----------------------|
| 1.12                    | ~1 s      | ~10 min         | no                 | no                      | yes, see below         |
| 1.13.0 – 1.13.4         | 3–5 s     | ~4 min          | yes, see below     | yes, see below          | yes, see below         |
| 1.13.5 and later        | 1–2 s     | ~1.5 min        | fixed              | yes, see below          | yes, see below         |
| 1.14.0-beta1 and before | ~0.5 s    | ~3 min          | yes, see below     | yes, see below          | yes, see below         |
| 1.14.0-beta2 and later  | ~0.5 s    | ~3 min          | fixed              | yes, see below          | yes, see below         |

Precompilation is slow because of the volume of code, and because SymJ's methods call one another in one large cycle. While precompiling, Julia may print a notice that inference is "exceeding 2501 frames (may be slow)". It is harmless.

The first calls in a session are slow when Plots is loaded too, before or after SymJ: about 1 s for a first `sin(x)`, 3 s for a first `diff`, and 17–28 s for the first of `simplify`, `solve` and `integrate` (more for `limit`) on Julia 1.13.5, where they are immediate with SymJ alone. Packages that Plots loads add methods to basic Base functions, which makes Julia discard much of SymJ's compiled code and compile it again when it is needed. This happens once per session.

> [!WARNING]
> **The REPL can stall for minutes while it infers SymJ calls.**
>
> For TAB completion and for the hints shown as you type, the REPL type-infers the function calls in the line. For SymJ expressions this inference can take minutes, and Ctrl-C does not stop it. While it runs:
>
> * TAB after a call, as in `simplify(ex).` or `diff(x + 1, `, does not respond, with hints on or off, on every Julia version ([JuliaLang/julia#65676](https://github.com/JuliaLang/julia/issues/65676));
> * the history search (Ctrl-R) added in Julia 1.13 waits for a hint, so the REPL stops responding ([JuliaLang/julia#65220](https://github.com/JuliaLang/julia/issues/65220), fixed in 1.13.5 and 1.14.0-beta2);
> * `exit()` and Ctrl-D wait for a hint too, so Julia can take minutes to quit (on Julia 1.13 and 1.14; [JuliaLang/julia#65667](https://github.com/JuliaLang/julia/issues/65667));
> * the first call you run may look slow under `@time`, which counts the hint's compilation as well.
>
> To avoid all of these, call `SymJ.repl_fast_completion()` after `using SymJ`:
>
> ```julia
> using SymJ
> SymJ.repl_fast_completion()
> ```
>
> It tells the REPL not to infer function calls when completing, for the rest of the session. TAB still completes names, the fields of variables, module members and method lists, but offers nothing after a call such as `simplify(ex).`. Hints can stay on. `SymJ.repl_fast_completion(false)` undoes it.
>
> To have this in every session without calling anything, add the same change to `~/.julia/config/startup.jl`. It does not need SymJ to be loaded:
>
> ```julia
> # TAB completion and hints: do not type-infer function calls in the line
> atreplinit() do repl
>     C = Base.REPL_MODULE_REF[].REPLCompletions
>     hascall(ex) = ex isa Expr && (ex.head in (:call, :macrocall, :do) ||
>         (ex.head === :. && length(ex.args) == 2 && ex.args[2] isa Expr && ex.args[2].head === :tuple) ||
>         any(hascall, ex.args))
>     Core.eval(C, :(function repl_eval_ex(ex::Expr, m::Module; kws...)
>         $hascall(ex) && return nothing
>         return invoke(repl_eval_ex, Tuple{Any,Module}, ex, m; kws...)
>     end))
> end
> ```
>
> Both add a method to an internal function of the REPL. They are tested on Julia 1.12, 1.13 and 1.14 and may need changes for later versions (`SymJ.repl_fast_completion` raises an error if that function is missing). If they stop working, turn hints off instead (`atreplinit(repl -> repl.options.hint_tab_completes = false)`), which avoids the Ctrl-R and `exit()` waits, and before pressing TAB assign a call's result to a variable (`r = simplify(ex)`, then `r.` and TAB).
