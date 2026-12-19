# The expression node.
#
# Every expression is a `Sym`: one concrete, immutable-by-convention node type with a
# `kind` tag (in the spirit of SymEngine's TypeID). A single concrete type keeps child
# vectors concretely typed (`Vector{Sym}`) and lets the hot paths branch on a byte
# instead of dispatching dynamically. The structural hash is computed once at
# construction, so equality and dictionary lookups are cheap.

@enum Kind::UInt8 NUMBER SYMBOL PARAMETER CONSTANT ADD MUL POW FN

"""
    SymJ.AbstractSymbolic

Supertype of SymJ's symbolic objects. Symbolic objects are callable (though not subtypes
of `Function`; broadcasting takes them as scalars), and calling a
[`SymFunction`](@ref) builds an unevaluated function application. An expression `ex` can
be called in these ways:

- `ex(a)` with a number `a`: evaluates `ex`, which may have one free variable, with
  Julia's arithmetic on `a` (see [`evaluate`](@ref)), so `(x^2)(3) === 9`. With a
  symbolic `a`, it substitutes instead.
- `ex(x => a, y => b)`: substitutes (see [`subs`](@ref)) and returns an expression.
- `ex(; x = a, y = b)`: gives values to the variables named `x` and `y`.
  If every one of `ex`'s variables gets a non-symbolic value, `ex` is
  evaluated with Julia arithmetic and the result is a Julia number:
  `(x^2 + y)(; x = 2, y = 3) === 7`. Otherwise this substitutes and returns an expression:
  `(x^2 + y)(; x = 2) == y + 4`. Names that are not in `ex` are ignored, so one set of
  keywords can be used for several expressions. Keywords can't be combined with the
  other forms.
- `ex()`: the value of a constant expression as a Julia number, or `ex` itself if it has
  a free variable.
"""
abstract type AbstractSymbolic end
# a symbolic object is a scalar in broadcasting (as a Function is)
Base.broadcastable(x::AbstractSymbolic) = Ref(x)
# what SymJ's own code takes as a function: a Julia function or a callable symbolic object
const _Callable = Union{Function,AbstractSymbolic}

"""
    Sym

A symbolic expression. Construct leaves with `Sym(:x)`, `Sym(2)`, `Sym(1//3)`,
`Sym(π)`, or the [`@syms`](@ref) macro; build compound expressions with the usual
arithmetic operators and functions. Expressions are kept in a canonical form as they are
built: like terms are collected in sums, like bases are collected in products, and
numeric powers such as `sqrt(Sym(8))` are reduced exactly (to `2*sqrt(2)`).

Layout by `kind`:

| kind       | `num`              | `args`               | `exps`         | `coefs`                |
|:-----------|:-------------------|:---------------------|:---------------|:-----------------------|
| `NUMBER`   | the value          |                      |                |                        |
| `SYMBOL`   |                    |                      |                |                        |
| `CONSTANT` |                    |                      |                |                        |
| `ADD`      | constant term      | terms (sorted)       |                | coefficient of each    |
| `MUL`      | coefficient        | bases (sorted)       | exponent of each |                      |
| `POW`      |                    | `[base, exponent]`   |                |                        |
| `FN`       |                    | arguments            |                |                        |

`name` holds the symbol, constant, or function name. The vectors must never be mutated
once a node is built; nodes share them freely.
"""
mutable struct Sym <: AbstractSymbolic
    const kind::Kind
    const hash::UInt
    const name::Symbol
    const num::SymNumber
    const args::Vector{Sym}
    const exps::Vector{Sym}
    const coefs::Vector{SymNumber}
end

const NOSYMS = Sym[]
const NONUMS = SymNumber[]
const NONAME = Symbol("")

const H_NUM   = 0x6a09e667f3bcc908 % UInt
const H_SYM   = 0xbb67ae8584caa73b % UInt
const H_CONST = 0x3c6ef372fe94f82b % UInt
const H_PARAM = 0x5be0cd19137e2179 % UInt
const H_ADD   = 0xa54ff53a5f1d36f1 % UInt
const H_MUL   = 0x510e527fade682d1 % UInt
const H_POW   = 0x9b05688c2b3e6c1f % UInt
const H_FN    = 0x1f83d9abfb41bd6b % UInt

## Raw node constructors: no simplification, inputs must already be canonical.

_mknum(n::SymNumber) = Sym(NUMBER, hash(n, H_NUM + n.tag), NONAME, n, NOSYMS, NOSYMS, NONUMS)
_mksym(s::Symbol) = Sym(SYMBOL, hash(String(s), H_SYM), s, N0, NOSYMS, NOSYMS, NONUMS)
_mkparam(s::Symbol) = Sym(PARAMETER, hash(String(s), H_PARAM), s, N0, NOSYMS, NOSYMS, NONUMS)
_mkconst(s::Symbol) = Sym(CONSTANT, hash(String(s), H_CONST), s, N0, NOSYMS, NOSYMS, NONUMS)

function _mkadd_node(c::SymNumber, terms::Vector{Sym}, coefs::Vector{SymNumber})
    h = hash(c, H_ADD)
    @inbounds for i in eachindex(terms)
        h = hash(coefs[i], h ⊻ terms[i].hash)
    end
    Sym(ADD, h, NONAME, c, terms, NOSYMS, coefs)
end

function _mkmul_node(c::SymNumber, bases::Vector{Sym}, exps::Vector{Sym})
    h = hash(c, H_MUL)
    @inbounds for i in eachindex(bases)
        h = hash(exps[i].hash, h ⊻ bases[i].hash)
    end
    Sym(MUL, h, NONAME, c, bases, exps, NONUMS)
end

_mkpow_node(b::Sym, e::Sym) = Sym(POW, hash(e.hash, b.hash ⊻ H_POW), NONAME, N0, Sym[b, e], NOSYMS, NONUMS)

function _mkfn_node(name::Symbol, args::Vector{Sym})
    h = hash(String(name), H_FN)
    for a in args
        h = hash(a.hash, h)
    end
    Sym(FN, h, name, N0, args, NOSYMS, NONUMS)
end

## Leaves

const _INTCACHE = [_mknum(SymNumber(i)) for i in -64:64]

function Sym(n::SymNumber)
    if n.tag == T_SMALL && n.d == 1 && -64 <= n.n <= 64
        return @inbounds _INTCACHE[n.n + 65]
    end
    _mknum(n)
end

Sym(x::Sym) = x
Sym(x::Union{Integer,Rational,AbstractFloat}) = Sym(SymNumber(x))
# (a name is required: Sym(Symbol("")) printed as nothing and had no free symbols; SymPy #4101)
Sym(s::Symbol) = (isempty(String(s)) && throw(ArgumentError("Sym: a symbol needs a nonempty name")); _mksym(s))
Sym(s::AbstractString) = Sym(Symbol(s))

const ZERO = Sym(N0)
const ONE = Sym(N1)
const MINUS_ONE = Sym(NM1)
const HALF = Sym(SymNumber(1 // 2))
const PI = _mkconst(:pi)
const E = _mkconst(:E)
const IM = _mkpow_node(MINUS_ONE, HALF)   # sqrt(-1)

"""
    SymJ.oo

Infinity: the float `Inf` as a symbolic number, `Sym(Inf)`, which is what `limit`,
`summation` and `integrate` take and return for ±∞. Arithmetic treats it as an infinity:
`oo + 1`, `2oo`, `oo + π` and `oo*π` are `oo`, `1/oo` is `0`, and the indeterminate forms
`oo - oo` and `0*oo` are `NaN`. A sum or product with a variable stays (`x + oo`,
`oo*x`). It prints as `Inf`.
"""
const oo = Sym(Inf)

"""
    SymJ.zoo

Complex infinity, the point at infinity of the complex plane: a quantity of infinite
modulus and no direction. It absorbs finite constants: `zoo + 1`, `-zoo`, `2zoo`,
`zoo*im` and `zoo^2` are `zoo`, and `1/zoo` is `0`; the indeterminate forms `zoo + zoo`,
`zoo - zoo`, `zoo + oo` and `0*zoo` are `NaN`. `abs(zoo)` is `oo`. It has no numeric
value (`N(zoo)` is an error).

Unlike SymPy, SymJ does not produce `zoo` on its own: `1/Sym(0)` and a pole such as
`tan(π/2)` raise a `SymJ.DivisionByZero` error.
"""
const zoo = _mkconst(:zoo)

Sym(::Irrational{:π}) = PI
Sym(::Irrational{:ℯ}) = E
# Euler's constant γ = -ψ(1), as limits and series give it (SymJ has no γ constant)
Sym(::Irrational{:γ}) = -apply_function(:digamma, Sym[ONE])
Sym(z::Complex) = Sym(real(z)) + Sym(imag(z)) * IM

## Structural order, equality, hashing

# the Julia number a SymNumber stands for (as _jlnum, defined later), and its hash
_julia_value(n::SymNumber) = n.tag == T_FLOAT ? n.f : n.tag == T_SMALL ? (n.d == 1 ? n.n : n.n // n.d) :
    n.tag == T_BIGFLOAT ? n.big::BigFloat : n.big::Rational{BigInt}
# (each branch on its own: _julia_value infers as Union{Float64, Int, Rational}, and a hash
# of an abstract Rational let loading ForwardDiff invalidate every hash of a Sym)
_hash_as_julia(n::SymNumber, h::UInt) =
    n.tag == T_FLOAT ? hash(n.f, h) :
    n.tag == T_SMALL ? (n.d == 1 ? hash(n.n, h) : hash(n.n // n.d, h)) :
    n.tag == T_BIGFLOAT ? hash(n.big::BigFloat, h) :
    hash(n.big::Rational{BigInt}, h)

# A Sym equal (==, isequal) to a Julia number hashes as that number, so Sets and Dicts
# mix them (1 in Set([Sym(1)]); SymPy #5720, #5072): numbers, a + b i, i, π and ℯ
function Base.hash(x::Sym, h::UInt)
    k = x.kind
    k == NUMBER && return _hash_as_julia(x.num, h)
    if k == CONSTANT
        x.name === :pi && return hash(π, h)
        x.name === :E && return hash(ℯ, h)
    end
    if !isempty(x.args) && _eq(x, IM)
        return hash(im, h)
    elseif k == ADD && length(x.args) == 1 && _eq(x.args[1], IM)
        return hash(Complex(_julia_value(x.num), _julia_value(x.coefs[1])), h)
    end
    hash(x.hash, h)
end

function _cmpvec(a::Vector{Sym}, b::Vector{Sym})
    la, lb = length(a), length(b)
    la != lb && return la < lb ? -1 : 1
    @inbounds for i in 1:la
        c = _cmp(a[i], b[i])
        c != 0 && return c
    end
    0
end

"""
    _cmp(a, b)

Total order on expressions used for canonical storage (hash first, structure on ties).
It is deterministic across sessions but has no mathematical meaning; display order is
computed separately by the printer.
"""
function _cmp(a::Sym, b::Sym)
    a === b && return 0
    a.hash != b.hash && return a.hash < b.hash ? -1 : 1
    a.kind != b.kind && return a.kind < b.kind ? -1 : 1
    k = a.kind
    if k == NUMBER
        return _numcmp(a.num, b.num)
    elseif k == SYMBOL || k == PARAMETER || k == CONSTANT
        return a.name === b.name ? 0 : (isless(a.name, b.name) ? -1 : 1)
    elseif k == ADD
        c = _numcmp(a.num, b.num)
        c != 0 && return c
        c = _cmpvec(a.args, b.args)
        c != 0 && return c
        for i in eachindex(a.coefs)
            c = _numcmp(a.coefs[i], b.coefs[i])
            c != 0 && return c
        end
        return 0
    elseif k == MUL
        c = _numcmp(a.num, b.num)
        c != 0 && return c
        c = _cmpvec(a.args, b.args)
        return c != 0 ? c : _cmpvec(a.exps, b.exps)
    elseif k == POW
        return _cmpvec(a.args, b.args)
    else
        a.name !== b.name && return isless(a.name, b.name) ? -1 : 1
        return _cmpvec(a.args, b.args)
    end
end

@inline _lt(a::Sym, b::Sym) = _cmp(a, b) < 0

# The permutation putting xs in canonical (`_cmp`) order: `_cmp` compares the stored
# hashes first, so sort the hashes as plain integers (fast), then order any run of
# equal hashes structurally (such runs practically never occur).
function _canonical_perm(xs::Vector{Sym})
    h = UInt[x.hash for x in xs]
    p = sortperm(h)
    i = 1
    while i < length(p)
        j = i
        while j < length(p) && h[p[j+1]] == h[p[i]]
            j += 1
        end
        j > i && sort!(view(p, i:j); lt = (a, b) -> _lt(xs[a], xs[b]))
        i = j + 1
    end
    p
end
@inline _eq(a::Sym, b::Sym) = a === b || (a.hash == b.hash && _cmp(a, b) == 0)

"""
    a == b

Are `a` and `b` the same expression? `==` returns a `Bool` and compares the expressions as
stored, after SymJ's automatic simplifications. That is not mathematical equivalence:
`(x + 1)^2 == x^2 + 2x + 1` is `false`, and `iszero(expand((x + 1)^2 - (x^2 + 2x + 1)))`
decides the equivalence. A symbolic equation is [`Eq`](@ref) (or `⩵`).

When both sides are numbers:

- Exact numbers compare by value: `Sym(1//2) == 1//2` and `Sym(2) == 2`.
- Floats compare as Julia's do (IEEE 754): `Sym(0.0) == -0.0` is `true` and
  `Sym(NaN) == NaN` is `false`.
- An exact number never equals a float: `Sym(2) == 2.0` and `Sym(1//2) == 0.5` are
  `false`, as in SymPy. The exact `2` is the value; the float `2.0` approximates it, and
  floats are contagious in arithmetic, so the two are kept apart.

So `==` is not transitive across Julia's numbers and `Sym`: `Sym(2) == 2` and `2 == 2.0`,
yet `Sym(2) != 2.0`. The same goes for `isequal`, so `Set(Any[2, 2.0, Sym(2)])` has two
elements.

Numbers inside an expression compare structurally, as `isequal` does. With `@syms f()`,
`f(0.0) == f(-0.0)` is `false` and `f(NaN) == f(NaN)` is `true`.

`isequal` and `hash` are structural throughout. They are what `Dict`, `Set` and `in` use:
`isequal(Sym(0.0), -0.0)` is `false` and `isequal(Sym(NaN), NaN)` is `true`, as for Julia's
floats, and a `Sym` number hashes as the Julia number it holds.

```julia
julia> Sym(0.0) == -0.0, Sym(NaN) == NaN, Sym(2) == 2, Sym(2) == 2.0
(true, false, true, false)
```
"""
Base.:(==)(a::Sym, b::Sym) = _symeq(a, b)
Base.:(==)(a::Sym, b::Number) = _symeq(a, Sym(b))
Base.:(==)(a::Number, b::Sym) = _symeq(Sym(a), b)
Base.isequal(a::Sym, b::Sym) = _eq(a, b)
Base.isequal(a::Sym, b::Number) = _eq(a, Sym(b))
Base.isequal(a::Number, b::Sym) = _eq(Sym(a), b)

# `==`: structural (`_eq`), except that two floats compare as IEEE numbers
# (0.0 == -0.0, NaN != NaN)
@inline _symeq(a::Sym, b::Sym) =
    a.kind == NUMBER && b.kind == NUMBER && isfloat(a.num) && isfloat(b.num) ?
    _floatval(a.num) == _floatval(b.num) : _eq(a, b)

## Introspection

"""
    kind(x::Sym)

The node kind: one of `NUMBER`, `SYMBOL`, `CONSTANT`, `ADD`, `MUL`, `POW`, `FN` (accessible
as `SymJ.ADD`, etc.).
"""
kind(x::Sym) = x.kind

isnumber(x::Sym) = x.kind == NUMBER
issymbol(x::Sym) = x.kind == SYMBOL

# (internal, not exported: parameters are hidden until the name question is settled)
#     isparameter(x)
#
# Is `x` a symbolic parameter (made with [`parameter`](@ref) or [`@parameters`](@ref))?
isparameter(x::Sym) = x.kind == PARAMETER
isparameter(x) = false

# a variable or a parameter: the leaves with a name
@inline _isnamed(x::Sym) = x.kind == SYMBOL || x.kind == PARAMETER

# (internal, not exported: parameters are hidden until the name question is settled)
#     parameter(name)
#
# A symbolic parameter: a named constant of unknown value, as opposed to a variable.
# Parameters take part in expressions like variables, but `free_symbols` lists only the
# variables, calling an expression with a value substitutes into its variable and keeps
# the parameters (`(a*x^2)(3) == 9a`), and `lambdify` takes them after the variable.
#
# A parameter and a variable may currently have the same name, and are then different
# symbols that print alike: `parameter(:a) + Sym(:a)` prints as `a + a` but is not `2a`.
# This will almost certainly change in a future version (most likely to an error), so do
# not rely on it: avoid reusing a name in both roles.
parameter(s::Symbol) = _mkparam(s)
parameter(s::AbstractString) = parameter(Symbol(s))

@inline _isone(x::Sym) = x.kind == NUMBER && _isN1(x.num)

Base.iszero(x::Sym) = x.kind == NUMBER && iszero(x.num)
Base.isone(x::Sym) = x.kind == NUMBER && isone(x.num)
# true for numbers only: a symbol such as n is not known to be an integer (assumptions
# and refine say what is); so a pattern's ~n::isinteger takes integer values. iseven and
# isodd likewise: false for a symbol, as its parity is not known
Base.isinteger(x::Sym) = x.kind == NUMBER && (isfloat(x.num) ? isinteger(_floatval(x.num)) : _isint(x.num))
Base.iseven(x::Sym) = isinteger(x) && iseven(isfloat(x.num) ? Integer(_floatval(x.num)) : _numerator(x.num))
Base.isodd(x::Sym) = isinteger(x) && !iseven(x)
Base.zero(::Type{Sym}) = ZERO
Base.zero(::Sym) = ZERO
Base.one(::Type{Sym}) = ONE
Base.one(::Sym) = ONE

# convert(::Type{Sym}, ::Sym) is Base's convert(::Type{T}, ::T); no SymJ method for it
Base.convert(::Type{Sym}, x::Number) = Sym(x)
Base.promote_rule(::Type{Sym}, ::Type{<:Number}) = Sym
