# SymJ

!!! warning "Work in progress"
    SymJ is under active development. Its interface may change, including in ways that break existing code, before a stable release.

SymJ is a symbolic manipulation kernel written in pure Julia. It is
influenced by the SymPy library for Python and implements many of the
features of a traditional computer algebra system. SymJ builds
expressions in a canonical form as you go, keeps numbers exact, and is
reasonably fast.

- This page introduces the general usage.

- The tutorial works through the symbolic side of calculus with SymJ, in four pages: [Expressions](tutorial/expressions.md), [Solving](tutorial/solving.md), [Calculus](tutorial/calculus.md) and [Matrices](tutorial/matrices.md).

- [Implementation](@ref) discusses the design choices: one node type, exact numbers, packed polynomials, and the gcd and factoring algorithms.

- The [Design notes](@ref) record each decision in detail, with measurements.

- The [Reference](@ref) lists the functions. Most functions are not exported and need qualifying (`SymJ.name`); `using SymJ.Commands` brings the common ones into scope, and `using SymJ.All` all of them (see [`SymJ.Commands`](@ref) and [`SymJ.All`](@ref)).

## General usage

```@example usage
using SymJ
```

(The package loads relatively quickly, though it can take a while to precompile.)

!!! note "With Symbolics and other symbolic packages"
    SymJ can be loaded together with other packages, but some of its exported names are
    exported by them too: `@syms`, `expand`, `simplify`, `limit` and `series` by
    Symbolics.jl (and ModelingToolkit); `Sym`, `@syms`, `expand` and `simplify` by
    SymbolicUtils.jl; `subs`, `free_symbols`, `lambdify`, `expand` and `series` by
    SymEngine.jl; `factor` and `solve` by Nemo and AbstractAlgebra; and most of them by
    SymPy.jl. Julia reports such a name as ambiguous only where it is used unqualified:
    there, write `SymJ.simplify(ex)`, or choose SymJ's with `using SymJ: simplify`.

### Symbolic variables and symbolic expressions

Symbolic variables are made with `@syms`, or with `Sym` from a symbol or name.

```@example usage
@syms x y z
p = (x + 1)^2 / 3
```

```@example usage
θ = Sym(:θ)
```

Variables have type `Sym`, as do symbolic expressions. Symbolic expressions are built by using symbolic variables in arithmetic operations or by calling methods for `Sym` objects:

```@example usage
2 + x + y^2 + sin(z)
```

#### Expressions are built in canonical form

Sums collect like terms and products collect like bases as they are
built, with no separate simplification step:

```@example usage
x + 2x - y + x * y * x, exp(x) * exp(y), (x * y)^2
```

#### Expressions implement TermInterface

SymJ implements the TermInterface contract. Expressions have a tree-like structure, with the leaves being symbolic variables or symbolic numbers and otherwise, a node has an "operation" and accompanying "arguments".


### Symbolic numbers

When used in symbolic expressions numbers are promoted to be `Sym` objects. Integers and rationals stay exact and their symbolic values are widened as needed. Symbolic numbers can be produced directly using the `Sym` constructor.



```@example usage
sqrt(Sym(8)), sin(Sym(π) / 3), Sym(2)^100
```

A floating point number in an operation makes the result a float, so, for example,
use `1//2`, not `1/2`, for an exact half:

```@example usage
x / 2 == x * (1 // 2), x * (1 / 2)
```


### Calling an expression

`Sym` values are callable, though with some idiosyncratic conventions.

* A constant expression called with no arguments gives its value as a Julia number.

* An expression of just one variable may be called using the first positional argument and returns a Julia number. It is evaluated with Julia's own arithmetic, so it works in numeric code (with dual numbers, `BigFloat`, intervals, …). (Cf. [`lambdify`](@ref) for more performant evaluation.)

* For expressions with multiple variables, keyword arguments can be used to specify the values. If all the symbolic variables are substituted, a Julia number is returned. If some variables are left unspecified, a symbolic value is returned with the specified variables substituted through [`subs`](@ref).

* Use pairs to substitute in values, always leaving a symbolic value.

```@example usage
constant_ex = Sym(2)^10
constant_ex()
```

```@example usage
u = x^2 - 2x
u(3), u(3.0), u(1 // 2)
```

```@example usage
ex = x^2 * y + sin(x)
ex(; x = 2, y = 3), ex(; x = 2)
```

```@example usage
ex(x => 2), subs(ex, x => y + 1)
```

When performance is important, `lambdify` compiles an expression into a Julia function:

```@example usage
ex = sin(x)^2 + 3x^5 - exp(-x / 2)
f = lambdify(ex, x)
ex(0.5), f(0.5)      # the ex call is much costlier; compiling f is costly
```

For symbolic constants, a call without a value will return a Julia number (as will `SymJ.unwrap_const`) with a matching type; use `float` for a floating point value; the unexported `SymJ.N` function fits the value into a `Float64` or `Complex{Float64}`:

```@example usage
ex = one(x)/2
ex(), float(ex), SymJ.N(ex)
```

```@example usage
ex = Sym(10)^309
SymJ.N(ex), ex() |> log10
```

The unexported `nsimplify` function is a partial inverse to `SymJ.N`; it will identify some numeric values as symbolic constants.

```@example usage
SymJ.nsimplify(1.4142135623730951)
```

## Methods

As much as reasonable, SymJ adds specialized methods to many generic methods in Base, LinearAlgebra, and a few other packages, like Primes (for `factor`) and CommonSolve (for `solve`). This makes working with symbolic objects not so different from non-symbolic objects. SymJ also exports a handful of new methods that are typical of a computer algebra system including: `simplify`, `expand`, `cancel`, `apart`, `limit`, `series`, `subs`, and `lambdify`.

To use other public methods they must be qualified (e.g. `SymJ.dsolve`) or imported. To make this last task easy there are internal modules that when called import commands: `SymJ.Commands` imports more than 50 CAS-specific functions, `SymJ.All` imports all public symbols (over 100).
