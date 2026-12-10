# SymJ

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://jverzani.github.io/SymJ.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://jverzani.github.io/SymJ.jl/dev/)
[![Build Status](https://github.com/jverzani/SymJ.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/jverzani/SymJ.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/jverzani/SymJ.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/jverzani/SymJ.jl)
[![CAS comparison, verified of 311: SymJ 310, Giac 305, Symbolics 297, SymPy 296, RSSN 241](https://img.shields.io/badge/CAS%20comparison%2C%20verified%20of%20311-SymJ%20310%20%C2%B7%20Giac%20305%20%C2%B7%20Symbolics%20297%20%C2%B7%20SymPy%20296%20%C2%B7%20RSSN%20241-2f8a4c)](https://rawcdn.githack.com/jverzani/SymJ.jl/eb6012287ba102d2e5c6bb85f1a1acae74efde6a/bench/cas/results/cas_comparison.html)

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
[comparison](https://rawcdn.githack.com/jverzani/SymJ.jl/eb6012287ba102d2e5c6bb85f1a1acae74efde6a/bench/cas/results/cas_comparison.html)
has the numbers by area, the times, and each system's answer to each
problem; see `bench/cas`.

For more thorough benchmarking, [casbench.github.io](https://casbench.github.io/)
has "reproducible, verified and dated benchmarks" of computer algebra systems, Julia
packages (including [SymJ](https://casbench.github.io/results/systems/symj-jl/)) and
other systems.

## Notes on Julia versions

SymJ works on Julia 1.12 and later, but the experience differs by version. Times are rough, from one machine:

| Julia version           | Load time | Precompile time | REPL Ctrl-R freeze |
|:------------------------|----------:|----------------:|:-------------------|
| 1.12                    | ~1 s      | ~10 min         | no                 |
| 1.13.0 – 1.13.4         | 3–5 s     | ~4 min          | yes, see below     |
| 1.13.5 (expected)       | 3–5 s     | ~4 min          | fixed              |
| 1.14.0-beta1 and before | ~0.5 s    | ~3 min          | yes, see below     |
| 1.14.0-beta2 and later  | ~0.5 s    | ~3 min          | fixed              |

Precompilation is slow because of the volume of code, and because SymJ's methods call one another in one large cycle. While precompiling, Julia may print a notice that inference is "exceeding 2501 frames (may be slow)". It is harmless.

> [!WARNING]
> **Ctrl-R can freeze the REPL on the versions marked above.**
>
> As you type a function call, the REPL works out a hint by type-inferring the arguments typed so far, on a background thread. For SymJ expressions this inference can run for many minutes. The history search (Ctrl-R) added in Julia 1.13 waits for that same thread, so the REPL stops responding. See [JuliaLang/julia#65220](https://github.com/JuliaLang/julia/issues/65220).
>
> Either workaround avoids the freeze; set it before starting Julia:
>
> * Start Julia with at least two threads, so the history search has a free one: `julia -t 2`, or set `JULIA_NUM_THREADS=2`.
> * Turn off REPL hints by adding this line to `~/.julia/config/startup.jl`:
>
>   ```julia
>   atreplinit(repl -> repl.options.hint_tab_completes = false)
>   ```
