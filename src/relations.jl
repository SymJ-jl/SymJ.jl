# Symbolic equations and inequalities.
#
# `==`, `<`, `≤` keep returning Bool (structural equality is what Dicts, `in` and generic
# code need). Relations are written with `~` (equations; the convention of Symbolics.jl,
# ModelingToolkit and SimpleExpressions) and with the operators and function names of
# CommonEq.jl, whose functions are extended here (so SymJ and SymPy share them):
#
#   =  : lhs ~ rhs,  lhs ⩵ rhs (\Equal),   Eq(lhs, rhs)
#   <  : a ≪ b (\ll),                      Lt(a, b)
#   ≤  : a ≦ b (\leqq),                    Le(a, b)
#   >  : a ≫ b (\gg),                      Gt(a, b)
#   ≥  : a ≧ b (\geqq),                    Ge(a, b)
#   ≠  : a ≶ b (\lessgtr), a ≷ b,          Ne(a, b)
#
# A relation is not an algebraic quantity (two inequalities are not added), so it is its
# own small type rather than a Sym node.

"""
    Relation

A symbolic equation or inequality between two expressions: `x^2 + 1 ~ 3`, `x ≪ 1`
(`Lt(x, 1)`), `x ≦ 1`, `x ≫ 1`, `x ≧ 1`, `x ≶ 1` (`Ne`). See [`lhs`](@ref),
[`rhs`](@ref).

Calling a relation substitutes into both sides, as calling an expression does
(`(x^2 ~ 4)(x => 2)`, `(x^2 ~ 4)(2)`); when no symbols remain the result is a `Bool`.
`r()` evaluates a relation between constants.
"""
struct Relation <: AbstractSymbolic
    op::Symbol            # :eq, :lt, :le, :gt, :ge, :ne
    lhs::Sym
    rhs::Sym
end
free_symbols(r::Relation) = free_symbols([r.lhs, r.rhs])

"""
    lhs(r::Relation), rhs(r::Relation)

The two sides of a relation.
"""
lhs(r::Relation) = r.lhs

"""
    rhs(r::Relation)

The right side of a relation (see [`lhs`](@ref)).
"""
rhs(r::Relation) = r.rhs

# an equation differentiated side by side (diff's docstring); an inequality is an error
function Base.diff(r::Relation, x::Sym, args...)
    r.op === :eq || throw(ArgumentError("diff: an equation (~) is differentiated side by side, an inequality is not (the derivatives of its sides need not keep its order): $r"))
    Relation(:eq, diff(r.lhs, x, args...), diff(r.rhs, x, args...))
end

# a relation's comparison of two values, called directly (a Dict of the functions left the
# result of every comparison unknown to inference)
function _rel_cmp(op::Symbol, a, b)
    op === :eq && return a == b
    op === :lt && return a < b
    op === :le && return a <= b
    op === :gt && return a > b
    op === :ge && return a >= b
    op === :ne && return a != b
    throw(ArgumentError("unknown relation $op"))
end
_rel_symbol(op::Symbol) = op === :eq ? "~" : op === :lt ? "≪" : op === :le ? "≦" :
    op === :gt ? "≫" : op === :ge ? "≧" : op === :ne ? "≶" : throw(ArgumentError("unknown relation $op"))

"""
    Eq(a, b), Lt(a, b), Le(a, b), Gt(a, b), Ge(a, b), Ne(a, b)

The relations `a = b`, `a < b`, `a ≤ b`, `a > b`, `a ≥ b`, `a ≠ b` between expressions
(the functions of CommonEq.jl, extended). Infix forms: `~` or `⩵`, `≪`, `≦`, `≫`, `≧`,
`≶` or `≷`.
"""
Eq

for (f, op) in ((:Eq, :eq), (:Lt, :lt), (:Le, :le), (:Gt, :gt), (:Ge, :ge), (:Ne, :ne))
    for (S, T) in ((Sym, Sym), (Sym, Number), (Number, Sym))
        @eval $f(a::$S, b::$T) = Relation($(QuoteNode(op)), Sym(a), Sym(b))
    end
end
for (S, T) in ((Sym, Sym), (Sym, Number), (Number, Sym))
    @eval Base.:~(a::$S, b::$T) = Eq(a, b)
end
# a Poly in a relation stands for its expression (solve(Poly(x^2 - 1, x) ~ 0, x) was a
# MethodError)
for f in (:Eq, :Lt, :Le, :Gt, :Ge, :Ne, :~)
    F = f === :~ ? :(Base.:~) : f
    @eval $F(a::Poly, b::Union{Sym,Number}) = $F(Sym(a), b)
    @eval $F(a::Union{Sym,Number}, b::Poly) = $F(a, Sym(b))
    @eval $F(a::Poly, b::Poly) = $F(Sym(a), Sym(b))
end

# the golden ratio and Catalan's constant exactly (ψ₁(1/4) = π² + 8G); Euler's γ is -ψ(1)
# (types.jl); other irrationals have no exact form here (Sym(golden) was a MethodError)
Sym(::Irrational{:φ}) = (1 + sqrt(Sym(5))) / 2
Sym(::Irrational{:catalan}) = (apply_function(:polygamma, Sym[ONE, Sym(1 // 4)]) - PI^2) / 8
Sym(x::Irrational) = throw(ArgumentError("Sym: no exact form of $x; use Sym(Float64($x)) for its value"))

# `<`, `≤`, `>`, `≥` compare expressions as numbers (a Bool), so they work for
# constants; for anything with a symbol, an error pointing to the symbolic operator.
# From Julia 1.13 on `x > 0` arrives here as `0 < x` (see below), so the error gives
# both directions.
const _SYMBOLIC_OP = Dict(:< => ("<", ">", "≪", "≫", "\\ll", "\\gg", "Lt"),
                          :<= => ("<=", ">=", "≦", "≧", "\\leqq", "\\geqq", "Le"),
                          :> => (">", "<", "≫", "≪", "\\gg", "\\ll", "Gt"),
                          :>= => (">=", "<=", "≧", "≦", "\\geqq", "\\leqq", "Ge"))
function _compare(op::Symbol, a::Sym, b::Sym)::Bool
    if _hassymbol(a) || _hassymbol(b)
        lt, gt, infix, xfni, tab, bat, f = _SYMBOLIC_OP[op]
        throw(ArgumentError("`$a $lt $b` (or `$b $gt $a`): `$lt` and `$gt` compare numbers " *
                            "and return a Bool; for a symbolic inequality use `$a $infix $b` " *
                            "or `$b $xfni $a` (typed $tab, $bat), or `$f(a, b)`"))
    end
    va, vb = N(a), N(b)
    (va isa Real && vb isa Real) || throw(ArgumentError("`$a $op $b`: not real numbers"))
    # decided by the sign of a - b, evaluated (checked in higher precision) as one
    # expression: 20 + log(1 + 10^-20) > 20 although both sides are 20.0 as Float64s
    s = _sign_of_difference(a, b, va, vb)
    op === :< ? s < 0 : op === :<= ? s <= 0 : op === :> ? s > 0 : s >= 0
end

function _sign_of_difference(a::Sym, b::Sym, va, vb)
    # two numbers: compared exactly (a rational 1e-16 from a float was neither <, > nor ==
    # it, their difference 0.0 in Float64; SymPy #8245)
    if a.kind == NUMBER && b.kind == NUMBER && !(isnan(va) || isnan(vb))
        return a.num < b.num ? -1 : b.num < a.num ? 1 : 0
    end
    isinf(va) || isinf(vb) || isnan(va) || isnan(vb) || (abs(va - vb) > 1e-6 * max(abs(va), abs(vb))) &&
        return sign(va - vb)
    d = a - b
    iszero(d) && return 0
    v = N(d)
    v isa Real || return sign(va - vb)
    iszero(v) || return sign(v)
    iszero(simplify(d)) && return 0
    throw(ArgumentError("cannot decide the sign of $d numerically"))
end

# From Julia 1.13 on, no methods for `>` and `>=`: Base's `>(x, y) = y < x` and
# `>=(x, y) = y <= x` reach these. Base has that one method for each, so a SymJ method
# would be followed by inference of `x > 0` on an `x` of unknown type anywhere (Base,
# Pkg's TOML printer, the compiler itself): `using SymJ` invalidated ~400 compiled
# methods, a few seconds to re-infer on first use (notes/inference_leaks.md). On 1.12,
# without them, inference of SymJ's own precompile runs away (> 20 min, against 5), so
# there they stay.
for (S, T) in ((Sym, Sym), (Sym, Real), (Real, Sym))
    @eval Base.:<(a::$S, b::$T) = _compare(:<, Sym(a), Sym(b))
    @eval Base.:<=(a::$S, b::$T) = _compare(:<=, Sym(a), Sym(b))
    @eval Base.isless(a::$S, b::$T) = _compare(:<, Sym(a), Sym(b))
    @static if VERSION < v"1.13-"
        @eval Base.:>(a::$S, b::$T) = _compare(:>, Sym(a), Sym(b))
        @eval Base.:>=(a::$S, b::$T) = _compare(:>=, Sym(a), Sym(b))
    end
end

Base.:(==)(a::Relation, b::Relation) = a.op === b.op && a.lhs == b.lhs && a.rhs == b.rhs
Base.hash(r::Relation, h::UInt) = hash(r.rhs, hash(r.lhs, hash(r.op, h)))

function Base.show(io::IO, r::Relation)
    _show(io, r.lhs, 0)
    print(io, " ", _rel_symbol(r.op), " ")
    _show(io, r.rhs, 0)
end
Base.show(io::IO, ::MIME"text/plain", r::Relation) = show(io, r)

## TermInterface: a call of the relation's function on its two sides

const _REL_FUN = Dict(:eq => (~), :lt => Lt, :le => Le, :gt => Gt, :ge => Ge, :ne => Ne)
TermInterface.isexpr(::Relation) = true
TermInterface.iscall(::Relation) = true
TermInterface.operation(r::Relation) = _REL_FUN[r.op]
TermInterface.head(r::Relation) = operation(r)
TermInterface.arguments(r::Relation) = Sym[r.lhs, r.rhs]
TermInterface.children(r::Relation) = arguments(r)
TermInterface.maketerm(::Type{Relation}, head, args, metadata) = head(args...)

## calling: substitute into both sides; a relation between constants is decided

# (a side called with numbers evaluates to a plain number: wrapped back as a Sym)
(r::Relation)(args...; kws...) = _decide(Relation(r.op, Sym(r.lhs(args...; kws...)), Sym(r.rhs(args...; kws...))))
(r::Relation)() = _decide(r)

# Bool when both sides are constants, else the relation. Exact numbers compare exactly;
# otherwise numerically (equality to a relative tolerance).
function _decide(r::Relation)::Union{Bool,Relation}
    r.lhs == r.rhs && return _rel_cmp(r.op, 0, 0)    # identical sides: whatever they are
    (_hassymbol(r.lhs) || _hassymbol(r.rhs)) && return r
    d = r.lhs - r.rhs
    op = r.op
    if d.kind == NUMBER && isexact(d.num)
        return _rel_cmp(op, sign(d.num), 0)
    end
    v = N(d)
    v isa Real || return r.op === :eq ? false : r.op === :ne ? true :
        throw(ArgumentError("$r: the sides do not compare as real numbers"))
    scale = max(1.0, abs(N(r.lhs)), abs(N(r.rhs)))
    if isfinite(v) && isfinite(scale) && abs(v) > 1e-12 * scale
        return _rel_cmp(op, v, 0)
    end
    # past Float64's range, or equal to its precision: the sides at 256 bits, relative to
    # their own size (5 < exp(1000) was false, overflowing to -Inf; exp(-1000) > 0 false,
    # underflowing to 0; SymPy #10268)
    w = _decide_big(r)
    w === nothing || return _rel_cmp(op, w, 0)
    isfinite(v) || throw(ArgumentError("$r: the sides could not be compared numerically"))
    _rel_cmp(op, 0, 0)
end

# sign of lhs - rhs at 256 bits (0 when equal to that precision, relative to the larger
# side's size: a sum by its terms, whose cancellation leaves rounding of their size;
# (x + 1)^3 - 2 expanded at x = 2^(1/3) - 1 is -1.3e-77 on Julia 1.10); nothing when a
# side has no such value
function _decide_big(r::Relation)::Union{Nothing,Int}
    # sides equal to a precision's rounding: the next precision, before they are taken equal
    # (π^1000 - floor(π^1000) > 0 was false: its terms near 1e497 cancel below 256 bits;
    # SymPy #6167)
    for p in (256, 1024, 4096)
        L, R = _bigvalue(r.lhs, p), _bigvalue(r.rhs, p)
        (L === nothing || R === nothing || !isfinite(L) || !isfinite(R)) && return nothing
        s = setprecision(() -> max(_bigsize(r.lhs, L), _bigsize(r.rhs, R)), BigFloat, p)
        iszero(s) && return 0
        w = L - R
        abs(w) <= s * big(2.0)^(56 - p) && continue
        abs(imag(w)) > abs(w) * big(2.0)^-200 && return nothing
        return Int(sign(real(w)))
    end
    0
end

# |value| of e at 256 bits, a sum's constant and terms in absolute value added (v: its value)
function _bigsize(e::Sym, v)
    e.kind == ADD || return abs(v)
    sz(x) = (w = _bigvalue(x, precision(BigFloat)); w === nothing || !isfinite(w) ? nothing : abs(w))
    s = sz(Sym(e.num))
    s === nothing && return abs(v)
    for (t, c) in zip(e.args, e.exps)
        a, w = sz(Sym(c)), sz(t)
        (a === nothing || w === nothing) && return abs(v)
        s += a * w
    end
    max(s, abs(v))
end

# the sides of a relation as one expression compared with zero. Only for relations: a
# bare expression is never taken to mean `ex ~ 0` (solving requires an equation).
_as_zero(r::Relation) = r.lhs - r.rhs
