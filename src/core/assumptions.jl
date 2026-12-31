# Assumptions: facts about symbols, given for a call (`assume = …`) or a block
# (`assuming(…) do … end`), never stored on the symbols (see docs/src/design/algebra.md).
#
# An `Assumptions` value holds the facts normalized:
#   - equalities solved for a symbol and substituted (`subst`), into the other facts
#     and into every query;
#   - for each symbol, the smallest number set known to contain it (`dom`), the
#     largest known not to (`notin`), and, for a real symbol, the set of its values
#     (`sets`, a SymSet) or values it does not take (`excluded`, for a complex one);
#   - relations among several symbols as linear constraints over atoms, a nonlinear
#     monomial counting as an atom (`a*b > 0` is linear in `a*b`).
# Queries are three-valued. The possible signs of a real expression are found by
# propagation through its structure (`_smask`), then, when that leaves more than one,
# by Fourier–Motzkin elimination over the linear constraints and the bounds the atoms
# get from their symbols' sets (`_fm_feasible`).

## number sets

"""
    NumberSet

One of the number sets `ℤ ⊂ ℚ ⊂ ℝ ⊂ ℂ`, also named `Integers`, `Rationals`, `Reals` and
`Complexes`, for facts such as `n ∈ ℤ` (or `n in Integers`) in [`Assumptions`](@ref). On
a number, `∈` is a `Bool` (`2 ∈ ℤ`); on a symbol it is a fact.
"""
struct NumberSet
    rank::Int8                        # 1 ℤ, 2 ℚ, 3 ℝ, 4 ℂ
end
const ℤ = NumberSet(1)
const ℚ = NumberSet(2)
const ℝ = NumberSet(3)
const ℂ = NumberSet(4)
# ASCII names (Mathematica's)
const Integers, Rationals, Reals, Complexes = ℤ, ℚ, ℝ, ℂ
const _SETNAMES = ("ℤ", "ℚ", "ℝ", "ℂ")
const _ZR, _QR, _RR, _CR = Int8(1), Int8(2), Int8(3), Int8(4)
Base.show(io::IO, S::NumberSet) = print(io, _SETNAMES[S.rank])

Base.in(x::Number, S::NumberSet) =
    S.rank == _CR || (isreal(x) && (S.rank == _RR || (isfinite(real(x)) &&
        !(x isa AbstractIrrational) && (S.rank == _QR || isinteger(real(x))))))

"""
    Membership

The fact `x ∈ S` (or `x ∉ S`) for a symbol `x` and a [`NumberSet`](@ref) `S`.
"""
struct Membership
    x::Sym
    set::NumberSet
    negated::Bool
end
# ℤ ⊆ ℚ ⊆ ℝ ⊆ ℂ (ℤ ⊆ ℝ was a MethodError; SymPy #16268)
Base.issubset(a::NumberSet, b::NumberSet) = a.rank <= b.rank
Base.:!(m::Membership) = Membership(m.x, m.set, !m.negated)
Base.:(==)(a::Membership, b::Membership) = a.set == b.set && a.negated == b.negated && _eq(a.x, b.x)
Base.hash(m::Membership, h::UInt) = hash(m.x, hash(m.set.rank, hash(m.negated, h)))
Base.show(io::IO, m::Membership) = print(io, m.x, m.negated ? " ∉ " : " ∈ ", m.set)

function Base.in(x::Sym, S::NumberSet)
    # (±∞ and NaN are in no number set: Inf ∈ ℚ was true; SymPy #8203)
    x.kind == NUMBER && isfloat(x.num) && !isfinite(Float64(x.num)) && return false
    x.kind == NUMBER && return S.rank >= _QR || isone(_denominator(x.num)) ||
        (isfloat(x.num) && isinteger(Float64(x.num)))
    _hassymbol(x) && return Membership(x, S, false)
    S.rank == _CR && return true
    r = _isreal_const(x)
    r === nothing && throw(ArgumentError("cannot decide whether $x ∈ $S"))
    S.rank == _RR && return r
    r || return false
    q = _const_rational(x)
    q === false && return false
    S.rank == _QR && q === true && return true
    v = _evalc(x)
    S.rank == _ZR && !isinteger(round(real(v); digits = 9)) && return false
    S.rank == _ZR && q === true && return true          # a rational at an integer
    throw(ArgumentError("cannot decide whether $x ∈ $S"))
end

"""
    FunctionClass

A class of functions, such as [`Smooth`](@ref) or [`Continuous`](@ref), for facts `u ∈ C`
about unknown functions. A class lies in the one above it (`super`): `Smooth ⊆ Continuous`.
"""
struct FunctionClass
    name::Symbol
    super::Union{Nothing,FunctionClass}
end
Base.show(io::IO, C::FunctionClass) = print(io, C.name)
Base.issubset(C::FunctionClass, D::FunctionClass) = C == D || (C.super !== nothing && C.super ⊆ D)

"""
    Continuous

The class of continuous functions, for facts about unknown functions (`@syms u()`) in
[`Assumptions`](@ref): `u ∈ Continuous` or `u ∉ Continuous`. It contains
[`Smooth`](@ref), so `u ∉ Continuous` implies `u ∉ Smooth`. With `u ∉ Continuous` nothing
is assumed of `u`, and a [`limit`](@ref) that depends on its values near a point is an
error. With `u ∉ Smooth` alone, `u` is still continuous: `u(x)` tends to `u(c)` as `x`
tends to `c`, but a difference quotient of `u` has no known limit.
"""
const Continuous = FunctionClass(:Continuous, nothing)

"""
    Smooth

The class of smooth (infinitely differentiable) functions, for facts about unknown
functions (`@syms u()`) in [`Assumptions`](@ref): `u ∈ Smooth` or `u ∉ Smooth`. It lies in
[`Continuous`](@ref). An unknown function is taken to be smooth unless a fact says
otherwise; [`limit`](@ref) then expands it by Taylor's formula near the point its argument
tends to, so that limits of difference quotients are derivatives. With `u ∉ Smooth`, `u` is
only taken to be continuous, and with `u ∉ Continuous` nothing is assumed of it.
"""
const Smooth = FunctionClass(:Smooth, Continuous)

"""
    FunctionMembership

The fact `u ∈ C` (or `u ∉ C`) for an unknown function `u` and a function class `C`
([`Smooth`](@ref), [`Continuous`](@ref)).
"""
struct FunctionMembership
    f::SymFunction
    class::FunctionClass
    negated::Bool
end
Base.in(f::SymFunction, C::FunctionClass) = FunctionMembership(f, C, false)
Base.:!(m::FunctionMembership) = FunctionMembership(m.f, m.class, !m.negated)
Base.:(==)(a::FunctionMembership, b::FunctionMembership) =
    a.f.name === b.f.name && a.class == b.class && a.negated == b.negated
Base.hash(m::FunctionMembership, h::UInt) = hash(m.f.name, hash(m.class.name, hash(m.negated, h)))
Base.show(io::IO, m::FunctionMembership) = print(io, m.f, m.negated ? " ∉ " : " ∈ ", m.class)

# is the unknown function named `name` in the class C under A? (it is, unless a fact
# u ∉ D for a class D containing C says not: u ∉ Continuous makes u not smooth)
_inclass(A, name::Symbol, C::FunctionClass) = A === nothing ||
    !any(f -> f isa FunctionMembership && f.negated && C ⊆ f.class && f.f.name === name, A.facts)
_issmooth(A, name::Symbol) = _inclass(A, name, Smooth)
_iscontinuous(A, name::Symbol) = _inclass(A, name, Continuous)

# Is a constant rational? true or false where that is provable, else nothing:
#   - a product of powers of rationals: rational exactly when, over a coprime basis of
#     the bases (gcds, no factoring), each base's power is (√2·√3·√6 = 6, √2·√3 is not);
#   - not real: not rational;
#   - a sum: rational terms and one irrational term is irrational (1 + √2, (1 + √5)/2);
#     with several irrational terms, unknown;
#   - π or ℯ to a rational power times an algebraic number is transcendental (one
#     of them; π·ℯ is unknown). Functions such as log(2): unknown.
function _const_rational(e::Sym)::Union{Nothing,Bool}
    e = expand(e)
    e.kind == NUMBER && return isexact(e.num)
    _isreal_const(e) === false && return false             # not even real
    irrational = 0
    for t in (e.kind == ADD ? e.args : (e,))
        r = _monomial_rational(t)
        r === nothing && return nothing
        r || (irrational += 1)
    end
    irrational == 0 && return true
    irrational == 1 && return false
    # algebraic multiples of rational powers of one of π, ℯ (and algebraic terms): a
    # nonconstant polynomial in π^(1/m) with algebraic coefficients, so transcendental
    # (π + π² ∈ ℚ is false; SymPy #27993)
    cs = Set{Symbol}()
    for t in (e.kind == ADD ? e.args : (e,))
        c = _monomial_transc(t)
        c === nothing && return nothing
        c === :none || push!(cs, c)
    end
    length(cs) == 1 ? false : nothing
end

# the transcendental constant (:pi or :E) in an algebraic monomial c^q·(algebraic), :none
# for an algebraic one, nothing for another kind of term (two constants, a function)
function _monomial_transc(t::Sym)
    fs = t.kind == MUL ? collect(zip(t.args, t.exps)) : t.kind == POW ? [(t.args[1], t.args[2])] :
         t.kind == CONSTANT ? [(t, ONE)] : return nothing
    found = :none
    for (b, x) in fs
        (x.kind == NUMBER && isexact(x.num)) || return nothing
        if b.kind == CONSTANT && b.name in (:pi, :E)
            found === :none || found === b.name || return nothing
            found = b.name
        elseif !(b.kind == NUMBER && isexact(b.num) && b.num > N0)
            return nothing
        end
    end
    found
end

function _monomial_rational(t::Sym)::Union{Nothing,Bool}
    fs = t.kind == MUL ? collect(zip(t.args, t.exps)) : t.kind == POW ? [(t.args[1], t.args[2])] :
         t.kind in (CONSTANT, FN) ? [(t, ONE)] : return nothing
    exps = Dict{BigInt,Rational{BigInt}}()               # integer base => exponent
    transc = Symbol[]
    for (b, x) in fs
        (x.kind == NUMBER && isexact(x.num)) || return nothing
        q = Rational{BigInt}(_numerator(x.num), _denominator(x.num))
        if b.kind == CONSTANT && b.name in (:pi, :E)
            iszero(q) || push!(transc, b.name)
        elseif b.kind == FN && length(b.args) == 1 && b.args[1].kind == NUMBER && isexact(b.args[1].num) &&
               !iszero(b.args[1].num) && b.name in (:sin, :cos, :tan, :sinh, :cosh, :tanh, :asin, :atan, :log) &&
               !(b.name === :log && (b.args[1].num <= N0 || isone(b.args[1].num)))
            # f(r) at a nonzero rational r: transcendental by Lindemann–Weierstrass (log r
            # for a rational r > 0, r ≠ 1, too), so irrational (SymPy #6314)
            iszero(q) || push!(transc, Symbol(b.name, "(", string(b.args[1]), ")"))
        elseif b.kind == NUMBER && isexact(b.num) && b.num > N0
            for (n, s) in ((_numerator(b.num), q), (_denominator(b.num), -q))
                isone(n) || (exps[BigInt(n)] = get(exps, BigInt(n), 0) + s)
            end
        else
            return nothing
        end
    end
    length(unique(transc)) > 1 && return nothing
    isempty(transc) || return false                     # π^q or ℯ^q times an algebraic number
    _coprime_basis!(exps)
    all(((n, q),) -> isinteger(q) || _perfect_root(n, Int(denominator(q))) !== nothing, exps)
end

# bases made pairwise coprime, exponents carried along (a^s b^t with g = gcd(a, b) is
# g^(s+t) (a/g)^s (b/g)^t)
function _coprime_basis!(exps::Dict{BigInt,Rational{BigInt}})
    while true
        ks = collect(keys(exps))
        pair = nothing
        for i in eachindex(ks), j in (i+1):length(ks)
            g = gcd(ks[i], ks[j])
            g > 1 && (pair = (ks[i], ks[j], g); break)
        end
        pair === nothing && break
        a, b, g = pair
        s, t = pop!(exps, a), pop!(exps, b)
        for (n, q) in ((g, s + t), (a ÷ g, s), (b ÷ g, t))
            isone(n) && continue
            exps[n] = get(exps, n, 0) + q
        end
        filter!(p -> !iszero(p.second), exps)
    end
    exps
end

## compound facts: & and | (Or only about one symbol), ! on any fact

const _NOTOP = Dict(:lt => :ge, :le => :gt, :gt => :le, :ge => :lt, :eq => :ne, :ne => :eq)
Base.:!(r::Relation) = Relation(_NOTOP[r.op], r.lhs, r.rhs)

# (typed constructors: the default FactAnd(facts) converted an Any to Vector{Any}, which
# loading ForwardDiff invalidated with much of SymJ behind it)
struct FactAnd
    facts::Vector{Any}
    FactAnd(facts::Vector{Any}) = new(facts)
end
struct FactOr
    facts::Vector{Any}
    FactOr(facts::Vector{Any}) = new(facts)
end
const _Fact = Union{Relation,Membership,FunctionMembership,FactAnd,FactOr}
_parts(f, T) = f isa T ? f.facts : Any[f]
Base.:&(a::_Fact, b::_Fact) = FactAnd(vcat(_parts(a, FactAnd), _parts(b, FactAnd)))
Base.:|(a::_Fact, b::_Fact) = FactOr(vcat(_parts(a, FactOr), _parts(b, FactOr)))
Base.:!(f::FactAnd) = FactOr(Any[!g for g in f.facts])
Base.:!(f::FactOr) = FactAnd(Any[!g for g in f.facts])
_showfact(io, f, sep) = join(io, (g isa Union{FactAnd,FactOr} ? "($g)" : string(g) for g in f.facts), sep)
Base.show(io::IO, f::FactAnd) = _showfact(io, f, " & ")
Base.show(io::IO, f::FactOr) = _showfact(io, f, " | ")

## the normalized facts

# Σ a[t] t + k > 0 (strict) or ≥ 0, t atoms, k a real constant
struct _ACon
    a::Dict{Sym,SymNumber}
    k::Sym
    strict::Bool
end

struct _Fields end      # (see the inner constructor of Assumptions)

"""
    SymJ.Assumptions(facts...)

Facts about symbols, normalized once so that operations taking them (`assume = A`, or
[`assuming`](@ref)) can reuse the work. A fact is:

- a relation: `x ≫ 0`, `a ≦ b + 1`, `x ~ 2`, `a ≶ 0` (≠). An order relation makes the
  symbols in it real.
- membership in a number set: `n ∈ ℤ`, `x ∈ ℝ`, `x ∉ ℤ` (`ℤ ⊂ ℚ ⊂ ℝ ⊂ ℂ`). Symbols are
  complex unless a fact says otherwise.
- a fact about an unknown function: `u ∉ Smooth`, `u ∉ Continuous` (see [`Smooth`](@ref),
  [`Continuous`](@ref)).
- a combination: `f & g`; `f | g` and `!f` for facts about one symbol
  (`!(0 ≦ x) | (x ≫ 1)`); `!` on a single relation or membership.

Several facts (or a vector of them) are all assumed. Relations among several symbols
are used as linear relations, a nonlinear monomial such as `a*b` taken as a quantity
of its own. Contradictory facts throw an `ArgumentError`. `Assumptions(A, facts...)`
adds facts to `A`.

```julia
A = Assumptions(x ≫ 0, n ∈ ℤ, a ≦ b)
```
"""
struct Assumptions
    facts::Vector{Any}                      # as given, flattened
    subst::Dict{Sym,Sym}                    # symbol => value, from equalities
    dom::Dict{Sym,Int8}                     # smallest set known to contain the symbol
    notin::Dict{Sym,Int8}                   # largest set known not to
    sets::Dict{Sym,SymSet}                  # a real symbol's values, when restricted
    excluded::Dict{Sym,Vector{Sym}}         # values a symbol does not take, when not real
    nonzero::Vector{Sym}                    # expressions in several symbols known ≠ 0
    lin::Vector{_ACon}                      # relations among several symbols
    cache::Dict{Sym,Union{Nothing,UInt8}}   # sign masks found
    # (the fields are set behind a marker: with Julia's default constructor, a call with
    # nine facts, one for each field, would not reach Assumptions(facts...); typed, as
    # new(fields...) from a Vararg{Any} converted each field from Any, which loading
    # ForwardDiff invalidated with much of SymJ behind it)
    Assumptions(::_Fields, facts::Vector{Any}, subst::Dict{Sym,Sym}, dom::Dict{Sym,Int8},
                notin::Dict{Sym,Int8}, sets::Dict{Sym,SymSet}, excluded::Dict{Sym,Vector{Sym}},
                nonzero::Vector{Sym}, lin::Vector{_ACon}, cache::Dict{Sym,Union{Nothing,UInt8}}) =
        new(facts, subst, dom, notin, sets, excluded, nonzero, lin, cache)
end

# with Julia's operators, as the facts are written in @assume
Base.show(io::IO, A::Assumptions) = (print(io, "Assumptions("); join(io, map(_condstring, A.facts), ", "); print(io, ")"))

Assumptions(A::Assumptions, facts...) = Assumptions(A.facts..., facts...)

function Assumptions(facts...)
    flat = _flatten!(Any[], facts)
    A = _build(flat)
    if A === nothing
        # a fact that was the Bool false: often a Julia predicate on a symbol (isodd(n),
        # isinteger(n)), which is false because it is not known
        any(f -> f isa Relation && f.op === :eq && _eq(f.lhs, ONE) && _eq(f.rhs, ZERO), flat) &&
            throw(ArgumentError("the assumptions are contradictory: one of them is the Bool `false`. " *
                "A predicate on a symbol, such as isodd(n) or isinteger(n), is false because it is not known; " *
                "write facts as relations or memberships (n ≫ 0, n ∈ ℤ)"))
        throw(ArgumentError("the assumptions are contradictory: " * join(string.(flat), ", ")))
    end
    A
end

# the normalized facts, or nothing when they are contradictory
function _build(flat::Vector{Any})
    A = Assumptions(_Fields(), flat, Dict{Sym,Sym}(), Dict{Sym,Int8}(), Dict{Sym,Int8}(), Dict{Sym,SymSet}(),
                    Dict{Sym,Vector{Sym}}(), Sym[], _ACon[], Dict{Sym,Union{Nothing,UInt8}}())
    # membership facts first: equalities then avoid solving for those symbols
    mems = Membership[_symbol_membership(f) for f in flat if f isa Membership]
    # facts about functions are kept in A.facts only (see `_inclass`); u ∈ C with u ∉ D,
    # C ⊆ D, contradicts (u ∈ Smooth, u ∉ Continuous)
    fms = [f for f in flat if f isa FunctionMembership]
    any(m -> !m.negated && any(n -> n.negated && n.f.name === m.f.name && m.class ⊆ n.class, fms), fms) &&
        return nothing
    # equalities: solved for a symbol where they can be, and substituted
    rels = Any[]
    for f in flat
        f isa Union{Membership,FunctionMembership} && continue
        if f isa Relation && f.op === :eq
            _add_equality!(A, f, Set(m.x for m in mems)) || push!(rels, f)
        else
            push!(rels, f)
        end
    end
    sub(e) = isempty(A.subst) ? e : expand(subs(e, A.subst...))
    for m in mems
        x = get(A.subst, m.x, nothing)
        if x !== nothing
            v = x in m.set
            v isa Bool || throw(ArgumentError("$(m.x) ∈ $(m.set) together with $(m.x) ~ $x is not supported"))
            v == m.negated && return nothing
            continue
        end
        if m.negated
            A.notin[m.x] = max(get(A.notin, m.x, Int8(0)), m.set.rank)
        else
            A.dom[m.x] = min(get(A.dom, m.x, _CR), m.set.rank)
        end
    end
    # the others, substituted; ≠ last, once it is known which symbols are real
    nes = Any[]
    for f in rels
        # a fact undefined at the values given (L0 < F3/w with w = 0: a definite integral's
        # case on a singular point that is no point there) says nothing: dropped
        # (DivisionByZero; SymPy #11992, #12568, #12249)
        g = try
            _subsfact(f, sub)
        catch err
            _isdivzero(err) || rethrow()
            continue
        end
        if g isa Relation && g.op === :ne
            push!(nes, g)
        else
            _add_fact!(A, g) || return nothing
        end
    end
    for g in nes
        _add_ne!(A, g) || return nothing
    end
    _check!(A) || return nothing
    A
end

# a membership fact about c x + d (c ≠ 0, d rational) as the same fact about x, when they
# are equivalent: for ℚ, ℝ, ℂ with c rational; for ℤ with c = ±1 and d an integer
# (-n ∈ ℤ, n + 1 ∈ ℤ; not 2n ∈ ℤ, which says less than n ∈ ℤ, or n/2 ∈ ℤ, which says more)
function _symbol_membership(m::Membership)
    _isnamed(m.x) && return m
    err() = throw(ArgumentError("membership facts are about a symbol x, or ±x + k (k an integer) " *
                                "for ℤ, c x + d (c, d rational) for ℚ, ℝ, ℂ; not $(m.x)"))
    vs = free_symbols(m.x)
    length(vs) == 1 || err()
    x = only(vs)
    P = try
        Poly{SymNumber}(m.x, [x])
    catch e
        e isa ArgumentError || rethrow()
        err()
    end
    degree(P) == 1 || err()
    c, d = expand(m.x - subs(m.x, x => 0)) / x, subs(m.x, x => 0)
    (c.kind == NUMBER && d.kind == NUMBER) || err()
    if m.set.rank == _ZR
        (abs(c.num) == 1 && isone(_denominator(d.num))) || err()
    end
    Membership(x, m.set, m.negated)
end

function _flatten!(out, fs)
    for f in fs
        if f isa Union{Tuple,AbstractVector}
            _flatten!(out, f)
        elseif f isa FactAnd
            _flatten!(out, f.facts)
        elseif f isa Bool
            f || push!(out, Relation(:eq, ONE, ZERO))     # false: contradicts
        elseif f isa Assumptions
            _flatten!(out, f.facts)
        elseif f isa FactOr && any(g -> g isa FunctionMembership, f.facts)
            throw(ArgumentError("`|` with a fact about a function is not supported: $f"))
        elseif f isa _Fact
            push!(out, f)
        else
            throw(ArgumentError("not a fact: $f (use relations such as x ≫ 0, or x ∈ ℝ)"))
        end
    end
    out
end

_subsfact(f::Relation, sub) = Relation(f.op, sub(f.lhs), sub(f.rhs))
_subsfact(f::Membership, sub) = f
_subsfact(f::FunctionMembership, sub) = f
_subsfact(f::FactAnd, sub) = FactAnd(Any[_subsfact(g, sub) for g in f.facts])
_subsfact(f::FactOr, sub) = FactOr(Any[_subsfact(g, sub) for g in f.facts])

_named(e::Sym)::Vector{Sym} = sort!(collect(Sym, free_symbols(e) ∪ free_parameters(e)); lt = _lt)
# the symbols of e that occur outside function calls
_bare_symbols_visit!(out, t) = t.kind == FN ? nothing : (_isnamed(t) ? push!(out, t) : (foreach(a -> _bare_symbols_visit!(out, a), t.args); t.kind == MUL && foreach(a -> _bare_symbols_visit!(out, a), t.exps)))
function _bare_symbols(e::Sym)
    out = Set{Sym}()
    _bare_symbols_visit!(out, e)
    out
end
_ismarkedreal(A, x) = get(A.dom, x, _CR) <= _RR || haskey(A.sets, x)
_markreal!(A, x) = (A.dom[x] = min(get(A.dom, x, _CR), _RR))
_restrict!(A, x, S::SymSet) = (A.sets[x] = haskey(A.sets, x) ? A.sets[x] ∩ S : S; _markreal!(A, x))

# an equality solved for a symbol, added to subst (for a symbol with a membership fact,
# only a constant value, which the membership is checked against); false when it cannot
# be (nonlinear in several symbols: kept as a relation)
function _add_equality!(A::Assumptions, f::Relation, avoid)
    d = expand(isempty(A.subst) ? f.lhs - f.rhs : subs(f.lhs - f.rhs, A.subst...))
    vs = _named(d)
    isempty(vs) && return false                      # a constant: decided with the others
    # x ~ rhs is taken as giving x
    x = isempty(A.subst) ? f.lhs : expand(subs(f.lhs, A.subst...))
    if _isnamed(x) && !has(f.rhs, x)
        v = expand(isempty(A.subst) ? f.rhs : subs(f.rhs, A.subst...))
        if !(x in avoid) || !_hassymbol(v)
            _setsubst!(A, x, v)
            return true
        end
    end
    if length(vs) == 1
        x = only(vs)
        rs = try _solve_eq(d ~ 0, x) catch; return false end
        length(rs) == 1 || return false              # several values: a set
        _setsubst!(A, x, only(rs))
        return true
    end
    lf = _linform(d)
    lf === nothing && return false
    a, k = lf
    for x in vs
        c = get(a, x, nothing)
        c === nothing && continue
        rest = d - Sym(c) * x
        (has(rest, x) || (x in avoid && _hassymbol(rest))) && continue
        _setsubst!(A, x, expand(-rest / Sym(c)))
        return true
    end
    false
end
function _setsubst!(A::Assumptions, x::Sym, v::Sym)
    for (y, w) in A.subst
        A.subst[y] = expand(subs(w, x => v))
    end
    A.subst[x] = v
end

# add a fact (substituted); false if it is false
# a condition larger than this (in _nodes) is neither solved as a fact nor split on as
# a case (cases.jl): one built of a cubic's roots by Cardano ran without end (SymPy #6818)
const _MAX_FACT_NODES = 2000
function _add_fact!(A::Assumptions, f)
    if f isa FactOr || f isa FactAnd
        vs = _factsyms(f)
        isempty(vs) && return _constfact(f) !== false        # (a substituted by a value)
        if length(vs) != 1
            f isa FactAnd && return all(g -> _add_fact!(A, g), f.facts)
            throw(ArgumentError("`|` of facts about different symbols is not supported: $f"))
        end
        x = only(vs)
        _restrict!(A, x, _factset(f, x))
        return true
    end
    f isa Membership && throw(ArgumentError("membership in a combination of facts is not supported: $f"))
    r = f::Relation
    d = expand(r.lhs - r.rhs)
    vs = _named(d)
    if isempty(vs)
        v = _decide(Relation(r.op, d, ZERO))
        return v isa Bool ? v : true
    end
    if r.op === :eq && length(vs) == 1              # several values: real roots as points
        x = only(vs)
        rs = _solve_eq(d ~ 0, x)
        isempty(_real_roots(rs)) && isempty(rs) && return false
        length(_real_roots(rs)) == length(rs) ||
            throw(ArgumentError("$r: values that are not all real are not supported"))
        _restrict!(A, x, _set_from(rs, (v, atpoint) -> atpoint))
        return true
    end
    # an equation does not make its symbols real: a^2 + b^2 = 0 holds for b = i a. One
    # nonlinear in symbols not known to be real is not used (only decided)
    r.op === :eq && !all(x -> _ismarkedreal(A, x), vs) && any(t -> !_isnamed(t), keys(_linform(d)[1])) &&
        throw(ArgumentError("$r: a nonlinear equation in symbols that may be complex is not supported as an assumption"))
    # an order fact makes real the symbols it holds outside function calls (x² + y > 0);
    # one inside real, imag, abs, exp, … only (real(c) > 0) is not made real by it: the
    # fact is about that atom (SymPy #14978)
    bare = _bare_symbols(d)
    for x in vs
        (r.op === :eq || x in bare) && _markreal!(A, x)
    end
    # (one too large is not solved for its symbol: cancel ran without end; SymPy #6818)
    if length(vs) == 1 && r.op !== :eq && only(vs) in bare && _nodes(d) <= _MAX_FACT_NODES
        x = only(vs)
        S = try _solve_inequality(Relation(r.op, d, ZERO), x) catch; nothing end
        if S !== nothing
            _restrict!(A, x, S)
            return true
        end
    end
    lf = _linform(d)
    lf === nothing && throw(ArgumentError("$r is not supported as an assumption"))
    a, k = lf
    s = r.op in (:lt, :le) ? NM1 : N1
    sa = Dict{Sym,SymNumber}(t => c * s for (t, c) in a)
    if r.op === :eq
        push!(A.lin, _ACon(sa, k, false), _ACon(Dict(t => -c for (t, c) in sa), -k, false))
    else
        push!(A.lin, _ACon(sa, k * Sym(s), r.op in (:lt, :gt)))
    end
    true
end

# a combination of facts with no symbols: true, false, or nothing when undecided
function _constfact(f)
    if f isa Relation
        v = _decide(Relation(f.op, expand(f.lhs - f.rhs), ZERO))
        return v isa Bool ? v : nothing
    end
    f isa Membership && return nothing
    vs = map(_constfact, f.facts)
    f isa FactAnd ? (any(==(false), vs) ? false : all(==(true), vs) ? true : nothing) :
                    (any(==(true), vs) ? true : all(==(false), vs) ? false : nothing)
end

# (a Vector{Sym} built in a loop: unique! on reduce(vcat, …) of a recursive generator was
# an abstract call to lastindex, and a package adding a lastindex method (JSON's lazy
# types) invalidated thousands of methods above it; SymJOSR)
function _factsyms(f)::Vector{Sym}
    f isa Relation && return _named(f.lhs - f.rhs)
    f isa Membership && return Sym[f.x]
    out = Sym[]
    for g in f.facts
        append!(out, _factsyms(g))
    end
    unique!(out)
end
function _factset(f, x::Sym)::SymSet
    f isa FactAnd && return reduce(∩, (_factset(g, x) for g in f.facts))
    f isa FactOr && return reduce(∪, (_factset(g, x) for g in f.facts))
    f isa Membership && throw(ArgumentError("membership in a combination of facts is not supported: $f"))
    r = f::Relation
    r.op === :eq && return _set_from(_real_roots(_solve_eq(r.lhs - r.rhs ~ 0, x)), (v, atpoint) -> atpoint)
    r.op === :ne && return setdiff(_REALS, _factset(!r, x))
    _solve_inequality(Relation(r.op, expand(r.lhs - r.rhs), ZERO), x)
end
const _REALS = SymSet([SymInterval(nothing, nothing, false, false)])

function _add_ne!(A::Assumptions, r::Relation)
    d = expand(r.lhs - r.rhs)
    vs = _named(d)
    if isempty(vs)
        v = _decide(Relation(:ne, d, ZERO))
        return v isa Bool ? v : true
    end
    if length(vs) == 1
        x = only(vs)
        if _ismarkedreal(A, x)
            _restrict!(A, x, _factset(Relation(:ne, d, ZERO), x))
        else
            for v in _solve_eq(d ~ 0, x)
                push!(get!(A.excluded, x, Sym[]), v)
            end
        end
        return true
    end
    push!(A.nonzero, d)
    true
end

# integers in their sets, empty sets, membership against non-membership, the linear
# relations feasible
function _check!(A::Assumptions)
    for (x, r) in A.notin
        get(A.dom, x, _CR) <= r && return false
    end
    for (x, S) in A.sets
        get(A.notin, x, Int8(0)) >= _RR && return false
        if get(A.dom, x, _CR) == _ZR
            S = _integer_hull(S)
            A.sets[x] = S
        end
        isempty(S) && return false
        for v in get(A.excluded, x, Sym[])
            v in S && (A.sets[x] = setdiff(S, _set_from([v], (u, atpoint) -> atpoint)))
        end
        isempty(A.sets[x]) && return false
    end
    for (x, vs) in A.excluded
        haskey(A.subst, x) && any(v -> _eq(v, A.subst[x]), vs) && return false
    end
    isempty(A.lin) || _fm_feasible(_with_bounds(A, copy(A.lin))) || return false
    # a linear expression known ≠ 0 that the linear relations make 0 (l ≠ k with l = -k,
    # k, l ≥ 0; SymPy #22066)
    if !isempty(A.lin)
        for d in A.nonzero
            lf = _linform(d)
            lf === nothing && continue
            a, k = lf
            pos = _ACon(a, k, true)
            neg = _ACon(Dict{Sym,SymNumber}(t => -c for (t, c) in a), -k, true)
            !_fm_feasible(_with_bounds(A, push!(copy(A.lin), pos))) &&
                !_fm_feasible(_with_bounds(A, push!(copy(A.lin), neg))) && return false
        end
    end
    true
end

# each interval narrowed to the integers in it ([ceil, floor]); empty ones dropped
function _integer_hull(S::SymSet)
    out = SymInterval[]
    for I in S.intervals
        lo = I.lo === nothing ? nothing : _intbound(I.lo, I.lclosed, true)
        hi = I.hi === nothing ? nothing : _intbound(I.hi, I.rclosed, false)
        lo !== nothing && hi !== nothing && lo > hi && continue
        push!(out, SymInterval(lo === nothing ? nothing : Sym(lo), hi === nothing ? nothing : Sym(hi),
                               lo !== nothing, hi !== nothing))
    end
    SymSet(out)
end
function _intbound(e::Sym, closed::Bool, lower::Bool)::BigInt
    v = e.kind == NUMBER && isexact(e.num) ? Rational{BigInt}(_numerator(e.num), _denominator(e.num)) :
        _rv(e)
    n = lower ? ceil(BigInt, v) : floor(BigInt, v)
    n == v && !closed && (n += lower ? 1 : -1)
    n
end

## linear forms: Σ a[t] t + k, t atoms (named-containing terms without their numeric
## coefficient), k a constant; nothing when an atom's coefficient is not a number

function _linform(e::Sym)
    a = Dict{Sym,SymNumber}()
    k = ZERO
    terms = e.kind == ADD ? zip(e.coefs, e.args) : ((N1, e),)
    e.kind == ADD && (k = Sym(e.num))
    for (c, t) in terms
        if !_hassymbol(t)
            k += Sym(c) * t
            continue
        end
        if t.kind == MUL && !isone(t.num)
            c, t = c * t.num, t / Sym(t.num)
        end
        a[t] = get(a, t, N0) + c
    end
    filter!(p -> !iszero(p.second), a)
    a, k
end

## signs: masks of the possible signs of a real expression

const _NEG, _ZER, _POS = 0x01, 0x02, 0x04
const _ALLS = 0x07
const _SIGNBITS = ((_NEG, -1), (_ZER, 0), (_POS, 1))
_maskof(s::Int) = s < 0 ? _NEG : s == 0 ? _ZER : _POS

function _madd(m1::UInt8, m2::UInt8)
    out = 0x00
    for (b1, s1) in _SIGNBITS, (b2, s2) in _SIGNBITS
        (m1 & b1 == 0 || m2 & b2 == 0) && continue
        out |= s1 == 0 ? b2 : s2 == 0 ? b1 : s1 == s2 ? b1 : _ALLS
    end
    out
end
function _mmul(m1::UInt8, m2::UInt8)
    out = 0x00
    for (b1, s1) in _SIGNBITS, (b2, s2) in _SIGNBITS
        (m1 & b1 == 0 || m2 & b2 == 0) && continue
        out |= _maskof(s1 * s2)
    end
    out
end
_mneg(m::UInt8) = (m & _NEG == 0 ? 0x00 : _POS) | (m & _ZER) | (m & _POS == 0 ? 0x00 : _NEG)

# the sign of a constant: exact for numbers, numeric otherwise; nothing when it is not
# real or is too close to zero to tell (and not exactly zero)
function _csign(k::Sym)::Union{Nothing,Int}
    k.kind == NUMBER && return isfloat(k.num) && isnan(Float64(k.num)) ? nothing : Int(sign(k.num))
    v = try _evalc(k) catch; return nothing end
    # past Float64's range (5 - exp(1000)): its sign at 256 bits (SymPy #10268)
    if !isfinite(v)
        w = _bigvalue(k, 256)
        (w === nothing || !isfinite(w) || abs(imag(w)) > abs(w) * big(2.0)^-200) && return nothing
        return Int(sign(real(w)))
    end
    scale = max(1.0, abs(v))
    abs(imag(v)) > 1e-12 * scale && return nothing
    _isreal_const(k) === true || return nothing        # (a tiny imaginary part is not 0)
    abs(real(v)) > 1e-12 * scale && return Int(sign(real(v)))
    iszero(expand(k)) ? 0 : nothing
end
# real when it evaluates over the reals, or when its imaginary part stays at rounding
# level as the precision grows: a relatively tiny imaginary part is not zero
# (imag((1 - e^(-40))^i) ≈ -4e-18; SymPy #17450)
function _isreal_const(k::Sym)
    v = try _evalc(k) catch; return nothing end
    abs(imag(v)) <= 1e-12 * max(1.0, abs(v)) || return false
    _real_evaluation(k) && return true
    for p in (512, 2048)
        w = _bigvalue(k, p)
        w === nothing && return nothing
        abs(imag(w)) > max(abs(w), big(2.0)^(-p)) * big(2.0)^(64 - p) && return false
    end
    true
end
_real_evaluation(k::Sym) = try
    setprecision(BigFloat, 128) do
        _ev(k, _Named(NamedTuple()), BigFloat, Ref{Union{Nothing,Sym}}(nothing)) isa Real
    end
catch err
    err isa InterruptException && rethrow()
    false
end

# the possible signs of e (a mask), or nothing when e is not known to be real
function _signs(e::Sym, A::Assumptions)::Union{Nothing,UInt8}
    isempty(A.subst) || (e = expand(subs(e, A.subst...)))
    haskey(A.cache, e) && return A.cache[e]
    m = _smask(e, A)
    # the structural answer is cached first: refining may ask about e again (a's sign
    # through the bounds of the atom a*b), and gets this sound, weaker answer
    A.cache[e] = m
    if m !== nothing && count_ones(m) > 1 && _hassymbol(e)
        m = _fm_refine(e, m, A)
    end
    if m !== nothing && count_ones(m) > 1 && e.kind == ADD     # a product of factors?
        f = try factor(e) catch; e end
        if f.kind == MUL
            mf = _smask(f, A)
            mf === nothing || (m &= mf)
        end
    end
    if m !== nothing && m & _ZER != 0 && count_ones(m) > 1 && _known_nonzero(e, A)
        m &= ~_ZER
    end
    if (m === nothing || count_ones(m) > 1) && e.kind == ADD
        mg = _sign_by_grouping(e, A)
        mg === nothing || (m = m === nothing ? mg : (m & mg == 0 ? m : m & mg))
    end
    ee = e                          # (a new binding: a reassigned capture is boxed)
    if (m === nothing || count_ones(m) > 1) && _SPLIT_DEPTH[] < 3
        ms = with(() -> _sign_by_split(ee, A), _SPLIT_DEPTH => _SPLIT_DEPTH[] + 1)
        ms === nothing || (m = m === nothing ? ms : (m & ms == 0 ? m : m & ms))
    end
    if (m === nothing || count_ones(m) > 1) && !_IN_EXTREMA[]
        me = with(() -> _sign_by_extrema(ee, A), _IN_EXTREMA => true)
        me === nothing || (m = m === nothing ? me : (m & me == 0 ? m : m & me))
    end
    A.cache[e] = m
    m
end

# The sign of a sum v Q + R, with v a symbol of known sign that is a factor of two or
# more of its terms, from the signs of Q and R (h cos A + h + p sin A = h(cos A + 1) +
# p sin A > 0 for h, p, sin A > 0; SymPy #21811). nothing when no grouping decides more.
function _sign_by_grouping(e::Sym, A::Assumptions)
    length(e.args) <= 12 || return nothing
    best = nothing
    for v in _sort_by_name!(collect(free_symbols(e)))
        mv = _signs(v, A)
        (mv == _POS || mv == _NEG) || continue
        q, r = Sym[], Sym[Sym(e.num)]
        for (c, t) in zip(e.coefs, e.args)
            hasv = _eq(t, v) || (t.kind == MUL && any(i -> _eq(t.args[i], v) && t.exps[i].kind == NUMBER && t.exps[i].num > N0, eachindex(t.args)))
            push!(hasv ? q : r, Sym(c) * t)
        end
        length(q) >= 2 || continue
        mq = _signs(expand(_add_many(q) / v), A)
        mq === nothing && continue
        R = _add_many(r)
        mr = iszero(R) ? _ZER : _signs(R, A)
        mr === nothing && continue
        m = _madd(_mmul(mv, mq), mr)
        (best === nothing || count_ones(m) < count_ones(best)) && (best = m)
        count_ones(best) == 1 && break
    end
    best
end

# The sign of e through a function of a real argument it contains, by cases: floor(u) as
# u - w and ceil(u) as u + w with w ∈ [0, 1); |u| as u where u ≥ 0 and -u where u ≤ 0;
# max(a, b) (min) by a ≥ b or not. The union of the cases' signs (x - floor(x) ≥ 0,
# a ≤ |a|, max(a, 1) ≥ a; SymPy #27564, #27364). nothing when there is no such function
# or a case is undecided.
const _SPLIT_DEPTH = ScopedValue(0)
function _sign_by_split(e::Sym, A::Assumptions)
    tr = Ref{Union{Nothing,Sym}}(nothing)
    _replace_walk(e) do s
        tr[] === nothing || return nothing
        s.kind == FN || return nothing
        if s.name in (:floor, :ceil, :abs) && length(s.args) == 1 && _isreal(s.args[1], A) === true
            tr[] = s
        elseif s.name in (:max, :min) && length(s.args) == 2 && all(a -> _isreal(a, A) === true, s.args)
            tr[] = s
        elseif s.name in (:sin, :cos) && length(s.args) == 1 && _isreal(s.args[1], A) === true &&
               (ms = _smask(s, A); ms === nothing || count_ones(ms) > 1)
            # sin u, cos u ∈ [-1, 1] (|cos x + 1| = cos x + 1; SymPy #21359, #21351, #21811)
            tr[] = s
        elseif s.name === :mod && length(s.args) == 2 && _isreal(s.args[1], A) === true &&
               _signs(s.args[2], A) == _POS
            # mod(u, b) ∈ [0, b) for b > 0 (mod(k, 3) < 3; SymPy #8486)
            tr[] = s
        elseif s.name === :factorial && length(s.args) == 1 && _isinteger(s.args[1], A) === true &&
               _holds(Relation(:ge, s.args[1], ZERO), A) === true
            # n! ≥ 1 for an integer n ≥ 0 (SymPy #9115)
            tr[] = s
        end
        nothing
    end
    t = tr[]
    t === nothing && return nothing
    branches = if t.name in (:sin, :cos)
        w = Sym(Symbol("_trig", _SPLIT_DEPTH[]))
        B = _with_fact(A, FactAnd(Any[Relation(:ge, w, MINUS_ONE), Relation(:le, w, ONE)]))
        [(B, subs(e, t => w))]
    elseif t.name === :mod
        w = Sym(Symbol("_mod", _SPLIT_DEPTH[]))
        B = _with_fact(A, FactAnd(Any[Relation(:ge, w, ZERO), Relation(:lt, w, t.args[2])]))
        [(B, subs(e, t => w))]
    elseif t.name === :factorial
        w = Sym(Symbol("_fact", _SPLIT_DEPTH[]))
        B = _with_fact(A, Relation(:ge, w, ZERO))
        [(B, subs(e, t => 1 + w))]
    elseif t.name in (:floor, :ceil)
        w = Sym(Symbol("_frac", _SPLIT_DEPTH[]))
        B = _with_fact(A, FactAnd(Any[Relation(:ge, w, ZERO), Relation(:lt, w, ONE)]))
        [(B, subs(e, t => (t.name === :floor ? t.args[1] - w : t.args[1] + w)))]
    elseif t.name === :abs
        u = t.args[1]
        [(_with_fact(A, Relation(:ge, u, ZERO)), subs(e, t => u)), (_with_fact(A, Relation(:le, u, ZERO)), subs(e, t => -u))]
    else
        a, b = t.args
        big, small = t.name === :max ? (a, b) : (b, a)
        [(_with_fact(A, Relation(:ge, a, b)), subs(e, t => (t.name === :max ? a : b))),
         (_with_fact(A, Relation(:le, a, b)), subs(e, t => (t.name === :max ? b : a)))]
    end
    m = 0x00
    for (B, g) in branches
        B === nothing && continue                       # a case that cannot hold
        mb = _signs(expand(g), B)
        mb === nothing && return nothing
        m |= mb
    end
    m == 0x00 ? nothing : m
end

# the sign of a real expression in one symbol x on x's interval, from its range: the
# values at the critical points inside and at the closed ends, the limits at the open
# ones (2^y - y > 0 for y > 0; SymPy #29342). Only when that is sound: e continuous
# there (no denominator vanishes inside), not periodic (solve gives the critical points
# of one period only), and the critical points found exactly.
const _IN_EXTREMA = ScopedValue(false)
const _PERIODIC_FNS = (:sin, :cos, :tan, :cot, :sec, :csc)
# not differentiable everywhere: an extremum may sit where the derivative does not exist
# (or not continuous: acot x = atan(1/x) jumps from -π/2 to π/2 at 0, with no critical
# point and the limit 0 at ±∞, so it was taken to be positive; SymPy #20755)
const _NONSMOOTH_FNS = (:abs, :sign, :floor, :ceil, :round, :trunc, :piecewise, :heaviside, :dirac,
                        :max, :min, :mod, :rem, :real, :imag, :conj, :angle,
                        :acot, :acoth, :asec, :acsc, :asech, :acsch)

function _sign_by_extrema(e::Sym, A::Assumptions)
    vs = _named(e)
    length(vs) == 1 || return nothing
    x = only(vs)
    (_has_fn(e, _PERIODIC_FNS) || _has_fn(e, _NONSMOOTH_FNS)) && return nothing
    # (a real function only: i phi is not positive for 0 < phi < 1, though its real part
    # 0 is never negative; SymPy #20453)
    has(e, IM) && return nothing
    S = get(A.sets, x, nothing)
    if S === nothing
        get(A.dom, x, _CR) == _RR || return nothing          # real: the whole line
        I = SymInterval(nothing, nothing, false, false)
    else
        length(S.intervals) == 1 || return nothing
        I = only(S.intervals)
    end
    (I.lo === nothing || !_hassymbol(I.lo)) && (I.hi === nothing || !_hassymbol(I.hi)) || return nothing
    lo = I.lo === nothing ? -Inf : Float64(N(I.lo))
    hi = I.hi === nothing ? Inf : Float64(N(I.hi))
    inside(v) = lo < v < hi
    real_roots(eq) = (rs = _solve_generic(eq, x); rs isa AbstractVector || error("cases");
                      [Float64(real(w)) for w in (N(r) for r in rs) if abs(imag(w)) <= 1e-12 * max(1, abs(w))])
    try
        for z in unique(_zero_sets!(Sym[], e, x))           # continuous on the interval
            any(inside, real_roots(z ~ 0)) && return nothing
        end
        d = diff(e, x)
        rs = _solve_generic(d ~ 0, x)
        rs isa AbstractVector || return nothing
        # and where f' does not exist but f does ((x^2)^(1/3) at 0)
        for z in unique(_zero_sets!(Sym[], d, x))
            zr = _solve_generic(z ~ 0, x)
            zr isa AbstractVector || return nothing
            append!(rs, zr)
        end
        pts = Sym[r for r in rs if (w = N(r); abs(imag(w)) <= 1e-12 * max(1, abs(w)) && inside(Float64(real(w))))]
        exact = Sym[subs(e, x => r) for r in pts]          # values at the critical points
        attained = Float64[_real_value(v) for v in exact]
        bounds = Float64[]
        for (p, closed, dir, inf) in ((I.lo, I.lclosed, :+, -Inf), (I.hi, I.rclosed, :-, Inf))
            if p === nothing
                v = limit(e, x => inf)
                push!(bounds, _real_value(v))
            elseif closed
                push!(exact, subs(e, x => p))
                push!(attained, _real_value(exact[end]))
            else
                push!(bounds, _real_value(limit(e, x => p; dir)))
            end
        end
        all(isfinite, attained) || return nothing
        all(v -> v > 0, attained) && all(v -> v >= 0, bounds) && return _POS
        all(v -> v < 0, attained) && all(v -> v <= 0, bounds) && return _NEG
        # a minimum (maximum) of exactly 0: e ≥ 0 (≤ 0), zero there
        zero_at = [iszero(simplify(v)) for v in exact]
        any(zero_at) || return nothing
        others = [attained[i] for i in eachindex(attained) if !zero_at[i]]
        all(v -> v > 0, others) && all(v -> v >= 0, bounds) && return _POS | _ZER
        all(v -> v < 0, others) && all(v -> v <= 0, bounds) && return _NEG | _ZER
    catch err
        err isa InterruptException && rethrow()
    end
    nothing
end

# the value of a real constant as a float; an error (so no sign) when it is not real
function _real_value(v)
    w = ComplexF64(N(v))
    abs(imag(w)) <= 1e-12 * max(1, abs(w)) || throw(ArgumentError("not real: $v"))
    real(w)
end

function _known_nonzero(e::Sym, A::Assumptions)
    any(d -> _eq(d, e) || _eq(d, -e), A.nonzero) && return true
    _isnamed(e) && return any(v -> iszero(v), get(A.excluded, e, Sym[]))
    false
end

function _setmask(S::SymSet)
    m = 0x00
    for I in S.intervals
        lo = I.lo === nothing ? -Inf : _rv(I.lo)
        hi = I.hi === nothing ? Inf : _rv(I.hi)
        (lo < 0) && (m |= _NEG)
        (hi > 0) && (m |= _POS)
        (lo < 0 < hi || (lo == 0 && I.lclosed) || (hi == 0 && I.rclosed)) && (m |= _ZER)
    end
    m
end

# structural: from the signs of the parts
function _smask(e::Sym, A::Assumptions)::Union{Nothing,UInt8}
    k = e.kind
    if k == NUMBER
        isfloat(e.num) && isnan(Float64(e.num)) && return nothing     # NaN has no sign
        return _maskof(Int(sign(e.num)))
    end
    if _isnamed(e)
        S = get(A.sets, e, nothing)
        S === nothing || return _setmask(S)
        _ismarkedreal(A, e) || return nothing
        return any(iszero, get(A.excluded, e, Sym[])) ? (_NEG | _POS) : _ALLS
    end
    if !_hassymbol(e)
        s = _csign(e)
        s === nothing && return _isreal_const(e) === true ? _ALLS : nothing
        return _maskof(s)
    end
    if k == ADD
        # c e^u + d, c > 0 > d (numbers): the sign of u - log(-d/c), exp increasing (e^(-a - b)
        # < 1 for a, b > 0; SymPy #6173)
        if length(e.args) == 1 && e.args[1].kind == POW && e.args[1].args[1] === E && isexact(e.num) &&
           isexact(e.coefs[1]) && e.coefs[1] > N0 && e.num < N0 && _isreal(e.args[1].args[2], A) === true
            return _signs(e.args[1].args[2] - log(Sym(-e.num / e.coefs[1])), A)
        end
        m = _maskof(Int(sign(e.num)))
        for (c, t) in zip(e.coefs, e.args)
            mt = _signs(t, A)
            mt === nothing && return nothing
            m = _madd(m, c < N0 ? _mneg(mt) : mt)
        end
        return m
    elseif k == MUL
        m = _maskof(Int(sign(e.num)))
        for (b, x) in zip(e.args, e.exps)
            mb = _powmask(b, x, A)
            mb === nothing && return nothing
            m = _mmul(m, mb)
        end
        return m
    elseif k == POW
        return _powmask(e.args[1], e.args[2], A)
    elseif k == FN
        return _fnmask(e, A)
    end
    nothing
end

function _powmask(b::Sym, x::Sym, A::Assumptions)
    if x.kind == NUMBER && isexact(x.num)
        mb = _signs(b, A)
        mb === nothing && return nothing
        q = x.num
        if isone(_denominator(q))
            n = _numerator(q)
            m = iseven(n) ? (_POS | (mb & _ZER)) : mb
            return n < 0 ? (m & ~_ZER == 0 ? nothing : m & ~_ZER) : m
        end
        mb & _NEG == 0 || return nothing             # a fractional power of a negative
        return q < N0 ? _POS : mb
    end
    if b.kind == CONSTANT && b.name === :E
        mx = _signs(x, A)
        return mx === nothing ? nothing : _POS
    end
    mb = _signs(b, A)
    (mb === nothing || mb != _POS) && return nothing
    _signs(x, A) === nothing ? nothing : _POS
end

function _fnmask(e::Sym, A::Assumptions)
    f = e.name
    # binomial(n, k) ≥ 0 for integers n, k ≥ 0, > 0 when k ≤ n as well (SymPy #13617)
    if f === :binomial && length(e.args) == 2
        n, k = e.args
        ints = _isinteger(n, A) === true && _isinteger(k, A) === true
        (ints && _holds(Relation(:ge, n, ZERO), A) === true && _holds(Relation(:ge, k, ZERO), A) === true) || return nothing
        return _holds(Relation(:ge, n - k, ZERO), A) === true ? _POS : (_ZER | _POS)
    end
    length(e.args) == 1 || return nothing
    # n! > 0 for an integer n ≥ 0, Γ(u) > 0 for u > 0 (SymPy #13616)
    # mod(a, b) has b's sign (Julia's convention): mod(n, 3) ≥ 0 (SymPy #8581)
    if f === :mod && length(e.args) == 2 && _isreal(e.args[1], A) === true
        mb = _signs(e.args[2], A)
        mb == _POS && return _ZER | _POS
        mb == _NEG && return _NEG | _ZER
        return nothing
    end
    if f === :factorial
        _isinteger(e.args[1], A) === true && _holds(Relation(:ge, e.args[1], ZERO), A) === true && return _POS
        return nothing
    elseif f === :gamma
        _holds(Relation(:gt, e.args[1], ZERO), A) === true && return _POS
        return nothing
    end
    u = e.args[1]
    if f === :abs
        return _isnonzero(u, A) === true ? _POS : (_ZER | _POS)
    end
    # real, imag, angle are real-valued; conj of a real is itself
    if f === :real
        m = _signs(u, A)
        return m === nothing ? _ALLS : m
    elseif f === :imag
        return _signs(u, A) === nothing ? _ALLS : _ZER
    elseif f === :angle
        m = _signs(u, A)
        return m === nothing ? _ALLS : (m & _NEG != 0 ? _POS : 0x00) | (m & (_ZER | _POS) != 0 ? _ZER : 0x00)
    elseif f === :conj
        return _signs(u, A)
    end
    mu = _signs(u, A)
    mu === nothing && return nothing
    f in (:sign, :atan, :asinh, :sinh, :tanh, :erf, :cbrt) && return mu
    f === :cosh && return _POS
    # (coth and csch take u's sign, sech is positive, on the reals; SymPy #5998)
    f === :sech && return _POS
    if f in (:coth, :csch)
        m = mu & (_NEG | _POS)
        return m == 0 ? nothing : m
    end
    if f in (:sin, :cos)
        m = _trig_interval_mask(f, u, A)
        m === nothing || return m
    end
    f in (:sin, :cos, :tan, :cot, :sec, :csc) && return _ALLS
    f === :floor && return (mu & _NEG) | (mu & (_ZER | _POS) == 0 ? 0x00 : _ZER) | (mu & _POS)
    f === :ceil && return (mu & _POS) | (mu & (_ZER | _NEG) == 0 ? 0x00 : _ZER) | (mu & _NEG)
    if f === :log
        mu == _POS || return nothing
        return _signs(u - 1, A)
    end
    nothing
end

# the signs of cos(u) or sin(u) for u = c x + d (c, d constants) with x in one bounded
# interval, when u's range lies within one half-period; nothing otherwise
function _trig_interval_mask(f::Symbol, u::Sym, A::Assumptions)
    vs = _named(u)
    length(vs) == 1 || return nothing
    x = only(vs)
    S = get(A.sets, x, nothing)
    (S === nothing || length(S.intervals) != 1) && return nothing
    I = only(S.intervals)
    (I.lo === nothing || I.hi === nothing) && return nothing
    d = subs(u, x => ZERO)
    c = expand(u - d) / x
    (_hassymbol(c) || _hassymbol(d)) && return nothing
    cv, dv = try (Float64(N(c)), Float64(N(d))) catch; return nothing end
    lo, hi = try (Float64(N(I.lo)), Float64(N(I.hi))) catch; return nothing end
    a, b, ac, bc = cv > 0 ? (cv * lo + dv, cv * hi + dv, I.lclosed, I.rclosed) :
                            (cv * hi + dv, cv * lo + dv, I.rclosed, I.lclosed)
    f === :sin && (a -= pi / 2; b -= pi / 2)            # sin(t) = cos(t - π/2)
    # cos is positive on (-π/2, π/2) + 2kπ and negative on (π/2, 3π/2) + 2kπ
    k = floor((a + pi / 2) / pi)                        # the half-period a falls in
    z0, z1 = -pi / 2 + k * pi, pi / 2 + k * pi          # its zeros
    tol = 1e-12 * max(1.0, abs(a), abs(b))
    (a >= z0 - tol && b <= z1 + tol) || return nothing
    s = iseven(Int(k)) ? _POS : _NEG
    zero_end = (abs(a - z0) <= tol && ac) || (abs(b - z1) <= tol && bc)
    zero_end ? s | _ZER : s
end

## three-valued queries

# is e real? true, false, or nothing (unknown)
function _isreal(e::Sym, A::Assumptions)::Union{Nothing,Bool}
    _signs(e, A) === nothing || return true
    isempty(A.subst) || (e = expand(subs(e, A.subst...)))
    _isnamed(e) && return get(A.notin, e, Int8(0)) >= _RR ? false : nothing
    _hassymbol(e) || return _isreal_const(e)
    if e.kind == POW
        # b^q, q not an integer, |q| < 1: real exactly when b ≥ 0 (principal branch)
        b, q = e.args
        if q.kind == NUMBER && isexact(q.num) && !isone(_denominator(q.num)) && abs(q.num) < N1
            mb = _signs(b, A)
            mb !== nothing && mb & _NEG != 0 && mb & (_ZER | _POS) == 0 && return false
            _isreal(b, A) === false && return false
        end
        # b < 0, q real and not an integer: b^q = |b|^q e^(iπq) is not real
        if q.kind != NUMBER && _signs(b, A) == _NEG && _isreal(q, A) === true && _isinteger(q, A) === false
            return false
        end
    elseif e.kind == FN && e.name in _REALFNS && length(e.args) == 1
        return true
    elseif e.kind == FN && e.name in (:asin, :acos) && length(e.args) == 1
        # asin u, acos u for u = sin v or cos v, v real: u in [-1, 1], real (asin(sin y) for
        # real y; SymPy #10598)
        u = e.args[1]
        u.kind == FN && u.name in (:sin, :cos) && length(u.args) == 1 && _isreal(u.args[1], A) === true && return true
    elseif e.kind == MUL || e.kind == ADD
        parts = e.kind == MUL ? _unpair_conj([b^x for (b, x) in zip(e.args, e.exps)]) : e.args
        rs = [_isreal(p, A) for p in parts]
        # real parts (in a product, conj(w)^k w^k = |w|^2k is real)
        all(==(true), rs) && return true
        # real parts and one that is not real
        if count(==(false), rs) == 1 && all(!=(nothing), rs)
            e.kind == ADD && return false
            return all(i -> rs[i] == false || _isnonzero(parts[i], A) === true, eachindex(parts)) ? false : nothing
        end
    end
    nothing
end

# the factors of a product less the pairs conj(w)^k, w^k (k an integer), whose product
# |w|^2k is real and nonnegative for every w
function _unpair_conj(ts::Vector{Sym})
    out = copy(ts)
    i = 1
    while i <= length(out)
        t = out[i]
        b, k = t.kind == POW ? (t.args[1], t.args[2]) : (t, ONE)
        # (b's conjugate by the rules: cot(conj(x)) pairs with cot(x); SymPy #16500)
        cb = b.kind == FN && b.name === :conj && length(b.args) == 1 ? b.args[1] :
             b.kind == FN && length(b.args) == 1 && b.name in _CONJ_COMMUTES && _hasfn(b.args[1], :conj) ? _conj(b) : nothing
        if cb !== nothing && k.kind == NUMBER && isexact(k.num) && isone(_denominator(k.num))
            j = findfirst(s -> _eq(s, cb^k), out)
            if j !== nothing
                deleteat!(out, sort([i, j]))
                i = 1
                continue
            end
        end
        i += 1
    end
    out
end

# is e an integer?
function _isinteger(e0::Sym, A::Assumptions)::Union{Nothing,Bool}
    e = isempty(A.subst) ? e0 : expand(subs(e0, A.subst...))
    r = _isinteger_form(e, A)
    r === nothing || return r
    # a real e between consecutive integers, n < e < n + 1 with n = floor(e) decided:
    # not an integer (1/(1 + d) for d > 0; SymPy #19145)
    if !_IN_ISINTEGER[] && _hassymbol(e) && _isreal(e, A) === true
        n = with(() -> _refine(floor(e), A), _IN_ISINTEGER => true)
        if n.kind == NUMBER && isexact(n.num)
            m = _signs(expand(e - n), A)
            m !== nothing && m & _ZER == 0 && return false
        end
    end
    nothing
end
const _IN_ISINTEGER = ScopedValue(false)
# from e's form: integer parts and integer powers of integers
# a constant built from integers by +, × and positive integer powers
_intnum(c::SymNumber) = isexact(c) && isone(_denominator(c))
function _const_int_power(e::Sym)
    k = e.kind
    k == NUMBER && return _intnum(e.num)
    k == POW && return _const_int_power(e.args[1]) && _const_int_power(e.args[2]) &&
                       !(e.args[2].kind == NUMBER && e.args[2].num < N0) && e.args[2].kind in (NUMBER, POW)
    k == ADD && return _intnum(e.num) && all(_intnum, e.coefs) && all(_const_int_power, e.args)
    k == MUL && return _intnum(e.num) && all(i -> e.exps[i].kind == NUMBER && _intnum(e.exps[i].num) && e.exps[i].num > N0 &&
                                               _const_int_power(e.args[i]), eachindex(e.args))
    false
end

function _isinteger_form(e::Sym, A::Assumptions)::Union{Nothing,Bool}
    k = e.kind
    # (a float with an integer value is one: solve(x ~ 1.0, x; assume = (x ∈ ℤ,)) is
    # [1.0]; SymPy #23731)
    k == NUMBER && return isexact(e.num) ? isone(_denominator(e.num)) : (v = Float64(e.num); isfinite(v) && isinteger(v))
    # an integer to a positive integer power, kept as a power for its size (1342^(87236487262873^5)
    # is an integer; tan(π(that + 4)) is 0; SymPy #10607)
    !_hassymbol(e) && _const_int_power(e) && return true
    _hassymbol(e) || return _const_rational(e) === false ? false : nothing
    if _isnamed(e)
        get(A.dom, e, _CR) == _ZR && return true
        get(A.notin, e, Int8(0)) >= _ZR && return false
        return nothing
    end
    if k == ADD
        isone(_denominator(e.num)) || return nothing
        all(c -> isexact(c) && isone(_denominator(c)), e.coefs) || return nothing
        return all(t -> _isinteger(t, A) === true, e.args) ? true : nothing
    elseif k == MUL
        isexact(e.num) && isone(_denominator(e.num)) || return nothing
        for (b, x) in zip(e.args, e.exps)
            (x.kind == NUMBER && isexact(x.num) && isone(_denominator(x.num)) && x.num > N0) || return nothing
            _isinteger(b, A) === true || return nothing
        end
        return true
    elseif k == POW
        x = e.args[2]
        (x.kind == NUMBER && isexact(x.num) && isone(_denominator(x.num)) && x.num > N0) || return nothing
        return _isinteger(e.args[1], A) === true ? true : nothing
    elseif k == FN && e.name in (:floor, :ceil) && length(e.args) == 1
        return _isreal(e.args[1], A) === true ? true : nothing
    elseif k == FN && e.name in (:mod, :rem) && length(e.args) == 2
        # of integers (floor(mod(k, 3)) is mod(k, 3); SymPy #8486)
        return all(a -> _isinteger(a, A) === true, e.args) ? true : nothing
    elseif k == FN && e.name === :factorial && length(e.args) == 1
        u = e.args[1]
        return _isinteger(u, A) === true && Base.inferencebarrier(_holds)(Relation(:ge, u, ZERO), A) === true ? true : nothing
    end
    nothing
end

# is e nonzero?
const _IN_IMNZ = ScopedValue(false)
function _isnonzero(e0::Sym, A::Assumptions)::Union{Nothing,Bool}
    m = _signs(e0, A)
    m === nothing || return m & _ZER == 0 ? true : m == _ZER ? false : nothing
    e = isempty(A.subst) ? e0 : expand(subs(e0, A.subst...))
    _known_nonzero(e, A) && return true
    # a fact u ≠ v with u - v = ±e (x ≠ 1 decides x - 1 ≠ 0; SymPy #25522)
    any(f -> f isa Relation && f.op === :ne && (d = expand(f.lhs - f.rhs); _eq(d, e) || _eq(d, -e)), A.facts) &&
        return true
    if !_hassymbol(e)
        v = try _evalc(e) catch; return nothing end
        return abs(v) > 1e-12 ? true : iszero(expand(e)) ? false : nothing
    end
    # a + i b with a, b real and b ≠ 0 (y ≠ √(-h²) = i h for real y, h > 0: the inner
    # integral's impossible cases; SymPy #10211)
    if !_IN_IMNZ[]
        r = with(_IN_IMNZ => true) do
            ee = try expand(_refine(e, A)) catch err; err isa ArgumentError || rethrow(); e end
            has(ee, IM) || return nothing
            re = expand(subs(ee, IM => ZERO))
            im_ = expand((ee - re) / IM)
            (has(im_, IM) || _isreal(re, A) !== true || _isreal(im_, A) !== true) && return nothing
            _isnonzero(im_, A) === true ? true : nothing
        end
        r === nothing || return r
    end
    if e.kind == MUL
        return all(b -> _isnonzero(b, A) === true, e.args) ? true : nothing
    elseif e.kind == POW
        b, x = e.args
        b.kind == CONSTANT && b.name === :E && return true
        return _isnonzero(b, A) === true ? true : nothing
    end
    nothing
end

## Fourier–Motzkin: is a set of constraints feasible? false only when certainly not

const _FM_MAX = 400

# the constraints with bounds on their atoms: from the atoms' signs, and from the sets
# of the symbols they are monotone functions of
function _with_bounds(A::Assumptions, cons::Vector{_ACon})
    atoms = Set{Sym}()
    for c in cons
        union!(atoms, keys(c.a))
    end
    for t in atoms
        m = _smask(t, A)
        if m !== nothing
            m & _NEG == 0 && push!(cons, _ACon(Dict(t => N1), ZERO, m & _ZER == 0))
            m & _POS == 0 && push!(cons, _ACon(Dict(t => NM1), ZERO, m & _ZER == 0))
        end
        _monotone_bounds!(cons, t, A)
    end
    cons
end

# t = f(x), f monotone, x a symbol in a set with hull (lo, hi): f(lo) ≤ t ≤ f(hi)
function _monotone_bounds!(cons, t::Sym, A::Assumptions)
    x, inc = _monotone_of(t, A)
    x === nothing && return
    S = A.sets[x]
    isempty(S.intervals) && return
    I1, I2 = first(S.intervals), last(S.intervals)
    for (e, closed, lower) in ((I1.lo, I1.lclosed, true), (I2.hi, I2.rclosed, false))
        e === nothing && continue
        v = try subs(t, x => e) catch; continue end
        _hassymbol(v) && continue
        _csign(v) === nothing && continue        # not a real value (log at 0, …)
        # t ≥ f(lo) for increasing f, t ≤ f(lo) for decreasing
        above = lower == inc
        push!(cons, above ? _ACon(Dict(t => N1), -v, !closed) : _ACon(Dict(t => NM1), v, !closed))
    end
end

# (x, increasing) when t is a monotone function of the symbol x on x's set
function _monotone_of(t::Sym, A::Assumptions)
    none = (nothing, false)
    if t.kind == POW
        b, q = t.args
        if b.kind == CONSTANT && b.name === :E
            return _isnamed(q) && haskey(A.sets, q) ? (q, true) : none
        end
        (_isnamed(b) && haskey(A.sets, b) && q.kind == NUMBER && isexact(q.num)) || return none
        m = _setmask(A.sets[b])
        n = q.num
        if isone(_denominator(n)) && isodd(_numerator(n)) && n > N0
            return (b, true)
        end
        m & _NEG == 0 || return none
        n < N0 && m & _ZER != 0 && return none
        return (b, n > N0)
    elseif t.kind == FN && length(t.args) == 1
        u = t.args[1]
        (_isnamed(u) && haskey(A.sets, u)) || return none
        t.name in (:atan, :asinh, :sinh, :tanh, :erf, :cbrt) && return (u, true)
        t.name === :log && _setmask(A.sets[u]) == _POS && return (u, true)
    elseif _isnamed(t) && haskey(A.sets, t)
        return (t, true)
    end
    none
end

# the possible signs of e narrowed by the linear relations
function _fm_refine(e::Sym, m::UInt8, A::Assumptions)
    lf = _linform(e)
    a, k = lf
    out = 0x00
    for (b, s) in _SIGNBITS
        m & b == 0 && continue
        cons = copy(A.lin)
        if s == 0
            push!(cons, _ACon(copy(a), k, false), _ACon(Dict(t => -c for (t, c) in a), -k, false))
        else
            sa = Dict(t => c * SymNumber(s) for (t, c) in a)
            push!(cons, _ACon(sa, k * s, true))
        end
        _fm_feasible(_with_bounds(A, cons)) && (out |= b)
    end
    out == 0x00 ? m : out             # all infeasible: the facts are contradictory; keep m
end

function _fm_feasible(cons::Vector{_ACon})
    cs = _fm_prune(cons)
    cs === nothing && return false
    while true
        atoms = Dict{Sym,Tuple{Int,Int}}()
        for c in cs, (t, v) in c.a
            p, n = get(atoms, t, (0, 0))
            atoms[t] = v > N0 ? (p + 1, n) : (p, n + 1)
        end
        isempty(atoms) && return true
        # the atom whose elimination makes the fewest new constraints
        t = argmin(t -> atoms[t][1] * atoms[t][2] - atoms[t][1] - atoms[t][2], collect(keys(atoms)))
        pos = [c for c in cs if get(c.a, t, N0) > N0]
        neg = [c for c in cs if get(c.a, t, N0) < N0]
        rest = [c for c in cs if !haskey(c.a, t)]
        length(rest) + length(pos) * length(neg) > _FM_MAX && return true    # give up
        for p in pos, n in neg
            sp, sn = inv(p.a[t]), inv(-n.a[t])
            a = Dict{Sym,SymNumber}()
            for (u, v) in p.a
                _eq(u, t) || (a[u] = get(a, u, N0) + v * sp)
            end
            for (u, v) in n.a
                _eq(u, t) || (a[u] = get(a, u, N0) + v * sn)
            end
            filter!(q -> !_eq(q.first, t) && !iszero(q.second), a)
            push!(rest, _ACon(a, p.k * Sym(sp) + n.k * Sym(sn), p.strict || n.strict))
        end
        cs = _fm_prune(rest)
        cs === nothing && return false
    end
end

# constants decided (nothing if one is false), duplicates in one direction reduced to
# the tighter
function _fm_prune(cons::Vector{_ACon})
    best = Dict{Vector{Pair{Sym,SymNumber}},_ACon}()
    out = _ACon[]
    for c in cons
        if isempty(c.a)
            s = _csign(c.k)
            s === nothing && continue
            (c.strict ? s > 0 : s >= 0) || return nothing
            continue
        end
        ks = sort!(collect(c.a); by = p -> p.first, lt = _lt)
        sc = inv(abs(ks[1].second))
        key = [t => v * sc for (t, v) in ks]
        cn = _ACon(Dict(key), c.k * Sym(sc), c.strict)
        d = get(best, key, nothing)
        if d === nothing
            best[key] = cn
            continue
        end
        s = _csign(expand(cn.k - d.k))
        if s === nothing
            push!(out, cn)
        elseif s < 0 || (s == 0 && cn.strict && !d.strict)
            best[key] = cn
        end
    end
    append!(out, values(best))
end

## the macro: facts written with Julia's comparison and Boolean operators

"""
    @assume(facts...)

[`Assumptions`](@ref) from facts written with Julia's own operators: `<`, `<=`, `>`,
`>=`, `==`, `!=` (and `≤`, `≥`, `≠`) make relations, chained comparisons such as
`1 < y <= 2` are split into their parts, and `&&`, `||` and `!` combine facts. Anything
else is used as it is, such as `n in Integers` or a fact made earlier.

```julia
A = @assume(x > 0 && 1 < y <= 2, n in Integers, a != 0)
solve(x^2 ~ 4, x; assume = @assume(x > 0))
assuming(@assume(x >= 1)) do … end
```
"""
macro assume(facts...)
    esc(Expr(:call, GlobalRef(SymJ, :Assumptions), map(_assume_fact, facts)...))
end

const _ASSUME_OPS = Dict(:< => :lt, :<= => :le, :≤ => :le, :> => :gt, :>= => :ge, :≥ => :ge,
                         :(==) => :eq, :!= => :ne, :≠ => :ne)
_assume_rel(op::Symbol, a, b) = Expr(:call, GlobalRef(SymJ, :_mkrel), QuoteNode(op), a, b)
_mkrel(op::Symbol, a, b) = Relation(op, Sym(a), Sym(b))

function _assume_fact(ex)
    ex isa Expr || return ex
    h, as = ex.head, ex.args
    h === :&& && return Expr(:call, GlobalRef(Base, :&), map(_assume_fact, as)...)
    h === :|| && return Expr(:call, GlobalRef(Base, :|), map(_assume_fact, as)...)
    if h === :comparison                         # a < b <= c: (a < b) & (b <= c)
        parts = [_assume_rel(_ASSUME_OPS[as[i]], as[i-1], as[i+1]) for i in 2:2:length(as)]
        return length(parts) == 1 ? parts[1] : Expr(:call, GlobalRef(Base, :&), parts...)
    end
    if h === :call
        f = as[1]
        f === :! && length(as) == 2 && return Expr(:call, GlobalRef(Base, :!), _assume_fact(as[2]))
        haskey(_ASSUME_OPS, f) && length(as) == 3 && return _assume_rel(_ASSUME_OPS[f], as[2], as[3])
    end
    ex
end

## scope: a block of assumptions, and the `assume` keyword

const _ASSUMING = ScopedValue{Union{Nothing,Assumptions}}(nothing)

"""
    assuming(f, facts...; refine = false)
    assuming(facts...; refine = false) do … end

Run `f` with the facts assumed by the operations that take assumptions, as if each
were given `assume = …`. Blocks nest: an inner block adds its facts to the outer
ones, and so does an `assume` keyword inside a block. The facts are normalized once,
when the block starts ([`Assumptions`](@ref)).

Arithmetic and construction do not read the facts (an expression is the same inside
and outside a block, as nodes are shared): `(a^4)^(3/4)` stays as it is with `a > 0`
assumed, and `simplify` or `refine` in the block gives `a^3`. With `refine = true`, the
block's value is refined with the facts ([`refine`](@ref)): an expression or relation,
or each entry of a vector, tuple or `Dict` of them; other values are returned as they
are.

```julia
assuming(x ≫ 0) do
    solve(x^2 ~ 4, x)       # [2]
end
assuming(a ≫ 0; refine = true) do
    (a^4)^(3//4)            # a^3
end
```
"""
function assuming(f, facts...; refine::Bool = false)
    cur = _ASSUMING[]
    A = cur === nothing ? Assumptions(facts...) : Assumptions(cur, facts...)
    v = with(f, _ASSUMING => A)
    refine ? _refine_value(v, A) : v
end

# a block's value refined with its facts
_refine_value(v::Sym, A::Assumptions) = _refine(v, A)
_refine_value(v::Relation, A::Assumptions) = refine(v; assume = A)
_refine_value(v::AbstractArray, A::Assumptions) = map(u -> _refine_value(u, A), v)
_refine_value(v::Tuple, A::Assumptions) = map(u -> _refine_value(u, A), v)
_refine_value(v::AbstractDict, A::Assumptions) = Dict(k => _refine_value(u, A) for (k, u) in v)
_refine_value(v, A::Assumptions) = v

"""
    @assuming facts... begin … end
    @assuming refine = true facts... begin … end
    @assuming(facts..., begin … end)

Run the block with the facts assumed, the facts written as in [`@assume`](@ref);
`assuming(@assume(facts...)) do … end` in one step. The block's value is returned; as
with `do`, the block is a function body, so variables assigned in it are local to it.
With `refine = true` the value is refined with the facts, as for [`assuming`](@ref).

```julia
@assuming x > 0 begin
    solve(x^2 ~ 4, x)       # [2]
end
@assuming refine = true a > 0 begin
    16(a^4)^(3//4) / (9a^2) # 16a/9
end
```
"""
macro assuming(args...)
    (length(args) >= 1 && args[end] isa Expr && args[end].head === :block) ||
        throw(ArgumentError("@assuming facts... begin … end: the last argument must be a begin … end block"))
    kws, facts = Expr[], Any[]
    for a in args[1:end-1]
        if a isa Expr && a.head === :(=)
            a.args[1] === :refine ||
                throw(ArgumentError("@assuming: the keyword is refine = true (or false), not $(a.args[1])"))
            push!(kws, Expr(:kw, :refine, a.args[2]))
        else
            push!(facts, a)
        end
    end
    esc(Expr(:call, GlobalRef(SymJ, :assuming), Expr(:parameters, kws...), Expr(:->, Expr(:tuple), args[end]),
             Expr(:call, GlobalRef(SymJ, :Assumptions), map(_assume_fact, facts)...)))
end

# the assumptions for a call: the block's, with the keyword's added; nothing if none
function _assumptions(assume)
    cur = _ASSUMING[]
    (assume === nothing || (assume isa Union{Tuple,AbstractVector} && isempty(assume))) && return cur
    # a fact that is the Bool true says nothing, and is most often x ≠ 0 or x != 0, which
    # in Julia compares the expressions (SymPy #24183)
    if (assume === true || (assume isa Union{Tuple,AbstractVector} && any(f -> f === true, assume)))
        throw(ArgumentError("one of the assumptions is the Bool `true`: `x ≠ 0` (or `!=`) compares the " *
            "expressions and is true; write `x ≶ 0` (\\lessgtr), or `x ≠ 0` inside @assume(…)"))
    end
    cur === nothing && return assume isa Assumptions ? assume : Assumptions(assume)
    Assumptions(cur, assume)
end

# a set of real numbers and ℝ: equal when it is the whole line (solve(x^2 + 1 > 0, x) == ℝ
# was false; SymPy #8553); ℤ, ℚ, ℂ are no unions of intervals
function Base.:(==)(S::SymSet, N::NumberSet)
    N.rank == _RR || return false
    length(S.intervals) == 1 && (I = only(S.intervals); I.lo === nothing && I.hi === nothing)
end
Base.:(==)(N::NumberSet, S::SymSet) = S == N
