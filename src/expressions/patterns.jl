# Pattern matching: patterns with slots matched against expressions in canonical form
# (the design is notes/pattern_matching.md). A pattern is a Sym in which a slot is a
# private function node, _slot(x, flavor), and a head slot is _hslot(f, args...); it is
# built with SymJ's own arithmetic, so it is in the same canonical form as what it is
# matched against. It is compiled once to a tree of _PNode. Matching is backtracking in
# continuation-passing style: each matcher calls k(bindings) on success, and k returns
# true to stop the search.
#
# Sums and products are associative and commutative. Their pattern elements fall into
# literals (found by hash, no choice), other parts (each matching one subject element,
# tried only against elements with the right head), and slots, which take groups of the
# subject's elements: ~x and ~~~x one or more, ~!x and ~~x any number. Slots already
# bound take their value's elements; of the free ones, defaults go first (taking the
# number first, else nothing), then scaled slots (-~y), then slots with predicates, and
# the last takes what is left.

const _SL_ONE, _SL_DEF, _SL_STAR, _SL_PLUS, _SL_HEAD = 0x01, 0x02, 0x03, 0x04, 0x05

_slot(name::Symbol, fl::UInt8) = _mkfn_node(:_slot, Sym[Sym(name), Sym(Int(fl))])
_isslot(e::Sym) = e.kind == FN && e.name === :_slot
_hasslot(e::Sym) = (e.kind == FN && (e.name === :_slot || e.name === :_hslot)) ||
    any(_hasslot, e.args) || any(_hasslot, e.exps)

function _slotnames!(out::Set{Symbol}, e::Sym)
    e.kind == FN && (e.name === :_slot || e.name === :_hslot) && push!(out, e.args[1].name)
    foreach(a -> _slotnames!(out, a), e.args)
    foreach(a -> _slotnames!(out, a), e.exps)
    out
end

# ---- patterns from expressions

struct _PatBuild
    flavors::Dict{Symbol,UInt8}
    preds::Dict{Symbol,Any}
    order::Dict{Symbol,Int}      # where each slot first appears in the written pattern
    binds::Any                   # a rule's template: the slots' values (a _Binds), or nothing
end
_PatBuild(binds = nothing) = _PatBuild(Dict{Symbol,UInt8}(), Dict{Symbol,Any}(), Dict{Symbol,Int}(), binds)

# a template slot's value
function _boundvalue(P::_PatBuild, name::Symbol)
    haskey(P.binds, name) || throw(ArgumentError("rule: ~$name is not a slot of the rule's left side"))
    P.binds[name]
end
_isslotexpr(a) = a isa Expr && a.head === :call && length(a.args) == 2 && a.args[1] === :~

# the argument of the outermost ~: (name, flavor, predicate expression or nothing)
function _slotspec(a)
    fl = _SL_ONE
    if a isa Expr && a.head === :call && length(a.args) == 2 && a.args[1] === :~
        a, fl = a.args[2], _SL_STAR
        if a isa Expr && a.head === :call && length(a.args) == 2 && a.args[1] === :~
            a, fl = a.args[2], _SL_PLUS
        end
    elseif a isa Expr && a.head === :call && length(a.args) == 2 && a.args[1] === :!
        a, fl = a.args[2], _SL_DEF
    end
    pred = nothing
    a isa Expr && a.head === :(::) && ((a, pred) = (a.args[1], a.args[2]))
    a isa Symbol || throw(ArgumentError("pattern: a slot is ~name (and ~x^2 is ~(x^2): write (~x)^2); got ~($a)"))
    a, fl, pred
end

function _pred_value(p)
    p isa _Callable && return p
    if p isa Symbol
        for M in (Main, Base, @__MODULE__)
            isdefined(M, p) && return getfield(M, p)
        end
    elseif p isa Expr && p.head === :.
        return Core.eval(Main, p)
    end
    throw(ArgumentError("pattern: unknown predicate $p"))
end

function _regslot!(P::_PatBuild, name::Symbol, fl::UInt8, pred)
    old = get(P.flavors, name, fl)
    # ~x and ~!x may name the same slot (only ~!x may take the default); not other kinds
    old == fl || (old in (_SL_ONE, _SL_DEF) && fl in (_SL_ONE, _SL_DEF)) ||
        throw(ArgumentError("pattern: ~$name is used as two kinds of slot"))
    P.flavors[name] = fl
    get!(P.order, name, length(P.order) + 1)
    pred === nothing || (P.preds[name] = _pred_value(pred))
    nothing
end

_to_pat(x::Sym, P) = x
_to_pat(x::Number, P) = Sym(x)
_to_pat(x::QuoteNode, P) = _to_pat(x.value, P)
_to_pat(x::Symbol, P) = x === :π || x === :pi ? PI : x === :ℯ ? E : x === :im ? Sym(im) : Sym(x)
_to_pat(x, P) = throw(ArgumentError("pattern: can't read $x"))

function _to_pat(ex::Expr, P::_PatBuild)::Sym
    ex.head === :call || throw(ArgumentError("pattern: can't read $ex"))
    f = ex.args[1]
    if f === :~ && length(ex.args) == 2
        name, fl, pred = _slotspec(ex.args[2])
        P.binds === nothing || return _boundvalue(P, name)::Sym
        _regslot!(P, name, fl, pred)
        return _slot(name, fl)
    end
    args = Sym[]
    for a in ex.args[2:end]                  # in a template, a sequence's arguments in place
        v = P.binds !== nothing && _isslotexpr(a) ? _boundvalue(P, first(_slotspec(a.args[2]))) : nothing
        v isa Vector ? append!(args, v) : push!(args, _to_pat(a, P))
    end
    if _isslotexpr(f)
        name, fl, pred = _slotspec(f.args[2])
        fl == _SL_ONE || throw(ArgumentError("pattern: a head slot is written (~f)(…)"))
        P.binds === nothing || return Sym(_boundvalue(P, name)(args...))
        _regslot!(P, name, _SL_HEAD, pred)
        return _mkfn_node(:_hslot, Sym[Sym(name); args])
    end
    if (f === :^ || f === (^)) && P.binds === nothing && length(args) == 2 && args[2].kind == NUMBER && isexact(args[2].num)
        return _pat_pow(args[1], args[2].num)
    end
    # (a quotient likewise: the denominator's kept powers stay whole)
    if (f === :/ || f === (/) || f === ://) && P.binds === nothing && length(args) == 2 && _hasslot(args[2])
        return mul(args[1], _pat_pow(args[2], SymNumber(-1)))
    end
    f isa _Callable && return Sym(f(args...))
    f isa Symbol || throw(ArgumentError("pattern: can't read the function $f"))
    f === :// && length(args) == 2 && return args[1] / args[2]
    (f === :+ || f === :*) && length(args) == 1 && return args[1]
    fn = _pat_function(f)
    fn === nothing && return apply_function(f, args)
    try
        return Sym(fn(args...))
    catch err
        err isa MethodError || rethrow()
        return apply_function(f, args)
    end
end

# b^e in a pattern, e a number. A power of a product with a slot stays a power when the
# exponent is not an integer: arithmetic would split (p q)^(3/2) into p q sqrt(p q), which
# no longer has the shape of what it should match (sin(x)^(3/2), the slot taking 1). An
# integer exponent is distributed, as it is in the expressions: 1/(cos(x)*x) is held as
# cos(x)^-1 x^-1, which (~u*~v)^(-1) kept whole would not match. Distributed here, so
# that a kept power among the factors stays one: 1/((~!b*sin(x))^(3/2)*sqrt(~c)).
_slot_product(b::Sym) = b.kind == MUL && length(b.args) >= 2 && _hasslot(b)
function _pat_pow(b::Sym, e::SymNumber)::Sym
    if _slot_product(b)
        _isint(e) || return _mkpow_node(b, Sym(e))
        r = pow(Sym(b.num), Sym(e))
        for (a, p) in zip(b.args, b.exps)
            r = mul(r, p.kind == NUMBER && isexact(p.num) ? _pat_pow(a, p.num * e) : pow(_mkpow(a, p), Sym(e)))
        end
        return r
    elseif b.kind == POW && _isint(e) && b.args[2].kind == NUMBER && isexact(b.args[2].num) && _slot_product(b.args[1])
        return _pat_pow(b.args[1], b.args[2].num * e)      # a kept power to an integer
    end
    pow(b, Sym(e))
end

function _pat_function(f::Symbol)
    M = @__MODULE__
    isdefined(M, f) || return nothing
    g = getfield(M, f)
    g isa _Callable && !(g isa Sym) ? g : nothing
end

# the function a head slot binds, for a function node's name
const _HEADS = Dict{Symbol,Any}()
_head_function(name::Symbol) = get!(_HEADS, name) do
    g = _pat_function(name)
    g === nothing || g isa AbstractSymbolic ? SymFunction(name) : g
end

# ---- compiled patterns

const _P_LIT, _P_SLOT, _P_HEAD, _P_FN, _P_POW, _P_ADD, _P_MUL = 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07

struct _PNode
    kind::UInt8
    sym::Sym                 # the pattern
    name::Symbol             # slot or function name
    flavor::UInt8
    pred::Any                # nothing, or the slot's predicate
    num::SymNumber           # a product's coefficient; a slot's scale in a sum (-~y: -1)
    kids::Vector{_PNode}     # arguments; [base, exponent]; a sum's or product's other parts
    literals::Vector{Sym}    # a sum's or product's parts without slots
    slots::Vector{_PNode}    # a sum's or product's slots
    divides::Bool            # a product's coefficient divides into its slots
    optional::Bool           # a product ~!b*t, t literal: as a sum's term, absent when b = 0
    need::Int                # a sum's terms or a product's factors a subject needs at least
    most::Int                # and can have at most (typemax(Int): no bound; _most)
    # a product with a factor (P₁*P₂)^~!r: (the exponent's node, the product with that
    # factor replaced by P₁ and P₂), what the product is when r takes its default 1
    flat::Vector{Tuple{_PNode,_PNode}}
end
function _PN(kind, sym; name = NONAME, flavor = 0x00, pred = nothing, num = N1, kids = _PNode[],
             literals = Sym[], slots = _PNode[], divides = false)
    optional = kind == _P_MUL && length(_slotnames!(Set{Symbol}(), sym)) == 1 && any(sl -> sl.flavor == _SL_DEF, slots)
    need = kind == _P_ADD || kind == _P_MUL ?
        length(literals) + count(q -> !(kind == _P_ADD && q.optional), kids) + count(sl -> !_zero_ok(sl), slots) : 0
    _PNode(kind, sym, name, flavor, pred, num, kids, literals, slots, divides, optional, need,
           _most(kind, kids, literals, slots), Tuple{_PNode,_PNode}[])
end

# the most terms (factors) a sum (product) pattern can match: with no slot among its parts
# (a slot takes a group of elements), each part and literal takes one element, and a
# product's coefficient may be one more. Not for a sum with a part ~c*t, one free slot and
# the rest literal, which collects every term with t's factors (g x + 3g as (x + 3) g;
# _pm_others). (A product's (P₁*P₂)^~r factor matches more when r = 1, through p.flat:
# _quickfail checks for that.) A pattern of 4 parts against a sum of 92 terms then fails
# at once, not after every way of giving the terms to the parts.
function _most(kind, kids, literals, slots)
    (kind == _P_ADD || kind == _P_MUL) && isempty(slots) || return typemax(Int)
    kind == _P_ADD && any(q -> q.kind == _P_MUL && length(q.slots) == 1 && isempty(q.kids) && !isempty(q.literals), kids) &&
        return typemax(Int)
    length(kids) + length(literals) + (kind == _P_MUL)
end

# the product p with its flattened forms filled in: for each factor (P₁*P₂)^~e, e a slot,
# the product with that factor replaced by the factors of P₁*P₂ (itself with its
# flattened forms, for a second such factor)
function _with_flat(p::_PNode)::_PNode
    for i in eachindex(p.kids)
        q = p.kids[i]
        (q.kind == _P_POW && q.kids[1].kind == _P_MUL && q.kids[2].kind == _P_SLOT) || continue
        b = q.kids[1]
        kids = _PNode[]
        for j in eachindex(p.kids)
            j == i ? append!(kids, b.kids) : push!(kids, p.kids[j])
        end
        literals = append!(copy(p.literals), b.literals)
        slots = append!(copy(p.slots), b.slots)
        need = length(literals) + length(kids) + count(sl -> !_zero_ok(sl), slots)
        m = _PNode(_P_MUL, p.sym, p.name, p.flavor, p.pred, p.num * b.num, kids, literals, slots,
                   p.divides || b.divides, false, need, _most(_P_MUL, kids, literals, slots), Tuple{_PNode,_PNode}[])
        push!(p.flat, (q.kids[2], _with_flat(m)))
    end
    p
end

_zero_ok(sl::_PNode) = sl.flavor == _SL_DEF || sl.flavor == _SL_STAR

function _pcompile(p::Sym, P::_PatBuild)
    _hasslot(p) || return _PN(_P_LIT, p)
    if _isslot(p)
        name = p.args[1].name
        return _PN(_P_SLOT, p; name, flavor = UInt8(_toint(p.args[2].num)), pred = get(P.preds, name, nothing))
    end
    k = p.kind
    if k == FN && p.name === :_hslot
        name = p.args[1].name
        return _PN(_P_HEAD, p; name, pred = get(P.preds, name, nothing), kids = [_pcompile(a, P) for a in p.args[2:end]])
    elseif k == FN
        return _PN(_P_FN, p; name = p.name, kids = [_pcompile(a, P) for a in p.args])
    elseif k == POW
        return _PN(_P_POW, p; kids = [_pcompile(p.args[1], P), _pcompile(p.args[2], P)])
    end
    literals, others, slots = Sym[], _PNode[], _PNode[]
    if k == ADD
        p.num == N0 || push!(literals, Sym(p.num))
        for (c, a) in zip(p.coefs, p.args)
            if _isslot(a)
                s = _pcompile(a, P)
                push!(slots, _PN(_P_SLOT, a; name = s.name, flavor = s.flavor, pred = s.pred, num = c))
            else
                t = c == N1 ? a : Sym(c) * a
                _hasslot(t) ? push!(others, _pcompile(t, P)) : push!(literals, t)
            end
        end
        return _PN(_P_ADD, p; kids = _written_order(others, P), literals, slots = _slot_order(slots, P))
    end
    for (b, e) in zip(p.args, p.exps)
        if _isslot(b) && _eq(e, ONE)
            push!(slots, _pcompile(b, P))
        else
            # (a kept power of a product with a slot stays whole: see _pat_pow)
            f = _eq(e, ONE) ? b : e.kind == NUMBER && isexact(e.num) ? _pat_pow(b, e.num) : b^e
            _hasslot(f) ? push!(others, _pcompile(f, P)) : push!(literals, f)
        end
    end
    _with_flat(_PN(_P_MUL, p; num = p.num, kids = _written_order(others, P), literals, slots = _slot_order(slots, P),
                   divides = !isempty(slots) || any(q -> q.kind == _P_POW && _recip_pat(q), others)))
end

# defaults first, then scaled slots, then slots with predicates, each as written: so the
# number in 3x goes to ~b in ~b*~x, whatever the slots' names
_slot_order(slots, P) = sort(slots; by = s -> (s.flavor == _SL_DEF ? 0 : s.num != N1 ? 1 : s.pred !== nothing ? 2 : 3, P.order[s.name]))
# the parts of a sum or product: those with structure of their own (a power, a function,
# a literal factor) before those made of slots only, each group as written. A structured
# part matches few elements, so it binds its slots early: in ~!b*~u + ~!c*(~u)^2 the
# square fixes u from a squared factor, before ~!b*~u tries every group of every term's
# factors (a 54-term sum: 1.6 s, nearly all in ~u's predicate; SymJOSR)
_written_order(kids, P) = sort(kids; by = q -> (_slots_only(q) ? 1 : 0,
                                                minimum((P.order[n] for n in _slotnames!(Set{Symbol}(), q.sym)); init = typemax(Int))))
_slots_only(q::_PNode) = q.kind == _P_SLOT ||
    ((q.kind == _P_ADD || q.kind == _P_MUL) && isempty(q.literals) && all(_slots_only, q.kids))

"""
    SymJ.Pattern

A compiled pattern, made by [`SymJ.pattern`](@ref) and used with `match`, `eachmatch`
and `occursin`.
"""
struct Pattern
    ex::Sym
    node::_PNode
end
Base.show(io::IO, p::Pattern) = print(io, "pattern(", p.ex, ")")

"""
    SymJ.pattern(ex)

A pattern from the expression `ex`, usually quoted, in which `~x` marks a slot:

| Slot | In a function's arguments | In a sum or product |
|:--|:--|:--|
| `~x` | one argument | one or more terms (factors), bound to their sum (product) |
| `~!x` | one argument | any number; none gives 0 (1) |
| `~~x` | any number, bound to a vector | any number; none gives 0 (1) |
| `~~~x` | one or more, bound to a vector | one or more |

In an exponent, `~!n` is 1 when there is no power. A head slot `(~f)(~x)` matches any
function application and binds the function. `~x::pred` (with any flavor) accepts only
values for which `pred` returns `true`; a predicate's name is looked up in `Main`, then
`Base`, then SymJ, or a function can be interpolated (`:(~x::\$f)`).

The pattern is put in canonical form, as any expression is (`~x + ~x` is `2*~x`,
`exp(log(~x))` is `~x`), and means what that form means. A number divides into a slot:
`~x - ~y` matches `a - 2b` with `y => 2b`.

```julia
p = SymJ.pattern(:(~!a * sin(~x) + ~~r))
match(p, 3sin(t) + 1)          # Dict(:a => 3, :x => t, :r => 1)
eachmatch(SymJ.pattern(:(~x + ~y)), a + b + c)   # six matches
occursin(SymJ.pattern(:(sin(~x)^2)), 1 + sin(t)^2)   # true
```

Not exported.
"""
function pattern(ex)
    P = _PatBuild()
    p = _to_pat(ex, P)
    gone = setdiff(keys(P.flavors), _slotnames!(Set{Symbol}(), p))
    isempty(gone) || throw(ArgumentError("pattern: the slot ~$(first(gone)) is lost in the pattern's canonical form, $p"))
    Pattern(p, _pcompile(p, P))
end

# ---- continuations: what is left to match once a part has matched, as a linked list
# of concrete goals rather than closures, so the search is fully typed

const _G_DONE, _G_MATCH, _G_ARGS, _G_OTHERS, _G_SLOTS = 0x01, 0x02, 0x03, 0x04, 0x05

struct _Goal
    kind::UInt8
    p::_PNode                    # _G_MATCH, _G_OTHERS, _G_SLOTS: the pattern
    s::Sym                       # _G_MATCH: the subject
    ps::Vector{_PNode}           # _G_ARGS: the patterns; _G_SLOTS: the slots in order
    as::Vector{Sym}              # _G_ARGS: the arguments; _G_OTHERS, _G_SLOTS: the elements
    i::Int
    j::Int
    used::BitVector
    f::Any                       # _G_DONE: called with the bindings, true to stop
    next::Union{_Goal,Nothing}
end

const _NOPN = _PN(_P_LIT, ZERO)
const _NOUSED = falses(0)
const _NOPS = _PNode[]
const _NOAS = Sym[]
_gdone(f) = _Goal(_G_DONE, _NOPN, ZERO, _NOPS, _NOAS, 0, 0, _NOUSED, f, nothing)
_gmatch(p, s, k) = _Goal(_G_MATCH, p, s, _NOPS, _NOAS, 0, 0, _NOUSED, nothing, k)
_gargs(ps, i, as, j, k) = _Goal(_G_ARGS, _NOPN, ZERO, ps, as, i, j, _NOUSED, nothing, k)
_gothers(p, i, s, elems, used, k) = _Goal(_G_OTHERS, p, s, _NOPS, elems, i, 0, used, nothing, k)
_gslots(p, order, i, s, elems, used, k) = _Goal(_G_SLOTS, p, s, order, elems, i, 0, used, nothing, k)

function _run(g::_Goal, B)::Bool
    K = g.kind
    K == _G_DONE && return g.f(B)::Bool
    k = g.next::_Goal
    K == _G_MATCH && return _pm(g.p, g.s, B, k)
    K == _G_ARGS && return _pm_args(g.ps, g.i, g.as, g.j, B, k)
    K == _G_OTHERS && return _pm_others(g.p, g.i, g.s, g.as, g.used, B, k)
    _pm_slots(g.p, g.ps, g.i, g.s, g.as, g.used, B, k)
end

# ---- bindings: a stack of (name, value), cut back on failure

struct _Binds
    names::Vector{Symbol}
    vals::Vector{Any}
end
_Binds() = _Binds(Symbol[], Any[])

function _getb(B::_Binds, n::Symbol)
    for i in eachindex(B.names)
        B.names[i] === n && return B.vals[i]
    end
    nothing
end

_same(a::Sym, b::Sym) = _eq(a, b)
_same(a::Vector{Sym}, b::Vector{Sym}) = length(a) == length(b) && all(i -> _eq(a[i], b[i]), eachindex(a))
_same(a, b) = isequal(a, b)

_predok(f, v) = try f(v) === true catch err
    err isa TimeLimitExceeded && rethrow()     # (a time limit is not a failed predicate)
    false
end

function _bind(B::_Binds, name::Symbol, v, pred, k::_Goal)
    old = _getb(B, name)
    old === nothing || return _same(old, v) && _run(k, B)
    pred === nothing || _predok(pred, v) || return false
    push!(B.names, name)
    push!(B.vals, v)
    r = _run(k, B)
    pop!(B.names)
    pop!(B.vals)
    r
end

_bdict(B::_Binds) = Dict{Symbol,Any}(zip(B.names, B.vals))

# a rule's right side reads the bindings in place, without building a Dict
function Base.getindex(B::_Binds, n::Symbol)
    v = _getb(B, n)
    v === nothing && throw(KeyError(n))
    v
end
Base.haskey(B::_Binds, n::Symbol) = _getb(B, n) !== nothing

# ---- matching

function _pm(p::_PNode, s::Sym, B::_Binds, k::_Goal)::Bool
    K = p.kind
    K == _P_LIT && return _eq(p.sym, s) && _run(k, B)
    K == _P_SLOT && return _bind(B, p.name, s, p.pred, k)
    if K == _P_FN
        (s.kind == FN && s.name === p.name) || return false
        return _pm_args(p.kids, 1, s.args, 1, B, k)
    elseif K == _P_HEAD
        s.kind == FN || return false
        return _bind(B, p.name, _head_function(s.name), p.pred, _gargs(p.kids, 1, s.args, 1, k))
    elseif K == _P_POW
        return _pm_pow(p, s, B, k)
    end
    _pm_ac(p, s, B, k)
end

# a function's arguments, in order; sequence slots take runs, shortest first
function _pm_args(ps::Vector{_PNode}, i::Int, as::Vector{Sym}, j::Int, B::_Binds, k::_Goal)::Bool
    i > length(ps) && return j > length(as) && _run(k, B)
    p = ps[i]
    if p.kind == _P_SLOT && (p.flavor == _SL_STAR || p.flavor == _SL_PLUS)
        for n in (p.flavor == _SL_PLUS ? 1 : 0):(length(as) - j + 1)
            _bind(B, p.name, as[j:(j + n - 1)], p.pred, _gargs(ps, i + 1, as, j + n, k)) && return true
        end
        return false
    end
    j > length(as) && return false
    _pm(p, as[j], B, _gargs(ps, i + 1, as, j + 1, k))
end

# a power, then (for a default exponent ~!n) the whole subject to the power 1
function _pm_pow(p::_PNode, s::Sym, B::_Binds, k::_Goal)::Bool
    pb, pe = p.kids
    s.kind == POW && _pm(pb, s.args[1], B, _gmatch(pe, s.args[2], k)) && return true
    # a reciprocal against a number: ~b^-1 against 3 is b = 1/3 (x/~b against 3x had no
    # match; SymPy #4559)
    _recip_pat(p) && s.kind == NUMBER && !iszero(s.num) && _pm(pb, Sym(inv(s.num)), B, k) && return true
    _exp_one(pe, B) || return false
    _bind(B, pe.name, ONE, pe.pred, _gmatch(pb, s, k))
end

# a power pattern ~b^-1
_recip_pat(p::_PNode) = p.kids[1].kind == _P_SLOT && p.kids[2].kind == _P_LIT && _eq(p.kids[2].sym, MINUS_ONE)

# can the exponent pattern pe be 1, so that b^pe matches b: a default exponent ~!n, or
# a slot already bound to 1 (x^(~!n) * (c + x^(~n)))
_exp_one(pe::_PNode, B) = pe.kind == _P_SLOT &&
    (pe.flavor == _SL_DEF || (v = _getb(B, pe.name); v isa Sym && _eq(v, ONE)))

# the terms of a sum, its constant last; anything else is a one-term sum
function _add_parts(s::Sym)
    if s.kind == ADD
        out = Sym[c == N1 ? a : Sym(c) * a for (c, a) in zip(s.coefs, s.args)]
        s.num == N0 || push!(out, Sym(s.num))
        return out
    end
    s.kind == NUMBER && s.num == N0 ? Sym[] : Sym[s]
end

# the factors of a product and its coefficient
function _mul_parts(s::Sym)
    s.kind == MUL && return Sym[_eq(e, ONE) ? b : b^e for (b, e) in zip(s.args, s.exps)], s.num
    s.kind == NUMBER && return Sym[], s.num
    Sym[s], N1
end

# the subject's elements for a sum or product pattern, the number last; nothing when a
# product's coefficient can't match
function _ac_elems(p::_PNode, s::Sym)
    p.kind == _P_ADD && return _add_parts(s)
    out, d = _mul_parts(s)
    if p.divides
        q = d / p.num
        q == N1 || push!(out, Sym(q))
    else
        d == p.num || return nothing
    end
    out
end

# a cheap test that p can't match s, before any search: the head, a function's arity,
# whether a sum or product has enough terms or factors, and not too many
function _quickfail(p::_PNode, s::Sym)
    K = p.kind
    K == _P_LIT && return !_eq(p.sym, s)
    if K == _P_FN || K == _P_HEAD
        s.kind == FN || return true
        K == _P_FN && s.name !== p.name && return true
        any(q -> q.kind == _P_SLOT && (q.flavor == _SL_STAR || q.flavor == _SL_PLUS), p.kids) && return false
        return length(s.args) != length(p.kids)
    end
    K == _P_POW && return !(s.kind == POW || (p.kids[2].kind == _P_SLOT && p.kids[2].flavor in (_SL_ONE, _SL_DEF)) ||
                            (_recip_pat(p) && s.kind == NUMBER))
    if K == _P_ADD || K == _P_MUL
        # (p.need, set when p is compiled: a sum's term ~!b*t may be absent, b = 0)
        have = K == _P_ADD ? (s.kind == ADD ? length(s.args) + (s.num != N0) : !iszero(s)) :
            (s.kind == MUL ? length(s.args) + 1 : 2)   # a product's coefficient may be an element
        return have < p.need || (have > p.most && isempty(p.flat))
    end
    false
end

function _pm_ac(p::_PNode, s::Sym, B::_Binds, k::_Goal)::Bool
    _pm_ac1(p, s, B, k) && return true
    # a factor (P₁*P₂)^~!r with r = 1 is the factors P₁ and P₂, each matching elements of
    # its own: ~!e*((~!a + ~!b*x)^~!p*(~!c + ~!d*x)^~!q)^~!r against (x + 1)/(B*x + A)
    for (pe, q) in p.flat
        _exp_one(pe, B) && _bind(B, pe.name, ONE, pe.pred, _gmatch(q, s, k)) && return true
    end
    false
end
function _pm_ac1(p::_PNode, s::Sym, B::_Binds, k::_Goal)::Bool
    _quickfail(p, s) && return false
    elems = _ac_elems(p, s)
    elems === nothing && return false
    _pm_ac_elems(p, s, elems, B, k) && return true
    # a product pattern against integer powers: b^n split into copies of b, as many as
    # the pattern has parts (sin(~p) sin(~q) ~!c against sin(x)²; SymPy #3778). (ONE for
    # the subject: the slots' values are then the products of their elements.)
    # (only for a pattern of two or more factors that are not slots: ~!d*t^~n is not 3t·t²
    # against 3t³)
    p.kind == _P_MUL || return false
    nparts = length(p.literals) + length(p.kids)
    nparts >= 2 || return false
    nparts += length(p.slots)
    split = Sym[]
    for e in elems
        if e.kind == POW && e.args[2].kind == NUMBER && isexact(e.args[2].num) && _isint(e.args[2].num) &&
           e.args[2].num >= SymNumber(2)
            n = _toint(e.args[2].num)
            m = min(n, nparts)
            append!(split, fill(e.args[1], m - 1))
            push!(split, e.args[1]^(n - m + 1))
        else
            push!(split, e)
        end
    end
    length(split) > length(elems) || return false
    _pm_ac_elems(p, ONE, split, B, k)
end
function _pm_ac_elems(p::_PNode, s::Sym, elems::Vector{Sym}, B::_Binds, k::_Goal)::Bool
    used = falses(length(elems))
    for l in p.literals
        j = findfirst(i -> !used[i] && _eq(elems[i], l), eachindex(elems))
        j === nothing && return false
        used[j] = true
    end
    _pm_others(p, 1, s, elems, used, B, k)
end

function _headok(q::_PNode, e::Sym, B)
    q.kind == _P_FN && return e.kind == FN && e.name === q.name
    q.kind == _P_HEAD && return e.kind == FN
    q.kind == _P_POW && return e.kind == POW || _exp_one(q.kids[2], B) || (_recip_pat(q) && e.kind == NUMBER)
    true
end

# the parts that are not slots, each matching one element
function _pm_others(p::_PNode, i::Int, s::Sym, elems::Vector{Sym}, used::BitVector, B::_Binds, k::_Goal)::Bool
    if i > length(p.kids)
        slots = p.slots                      # bound slots first
        order = length(slots) <= 1 || all(sl -> _getb(B, sl.name) === nothing, slots) ? slots :
            sort(slots; by = sl -> _getb(B, sl.name) === nothing)
        return _pm_slots(p, order, 1, s, elems, used, B, k)
    end
    q = p.kids[i]
    for j in eachindex(elems)
        (used[j] || !_headok(q, elems[j], B)) && continue
        used[j] = true
        r = _pm(q, elems[j], B, _gothers(p, i + 1, s, elems, used, k))
        used[j] = false
        r && return true
    end
    # a term ~!b*t of a sum absent from the subject: b = 0 (~!a x³ + ~!b x² + ~!c x + ~!d
    # against 2x³ - 3x + 1 gives b = 0; SymPy #3208), t literal (with a slot, as in
    # ~!d*t^~n, the term stays required)
    if p.kind == _P_ADD && q.kind == _P_MUL
        d = findfirst(sl -> sl.flavor == _SL_DEF && _getb(B, sl.name) === nothing, q.slots)
        if d !== nothing
            dn = q.slots[d].name
            q.optional &&   # (dn the only slot)
                _bind(B, dn, ZERO, q.slots[d].pred, _gothers(p, i + 1, s, elems, used, k)) && return true
        end
    end
    # a term ~c*t of a sum (one free slot, the rest literal) collecting every term with
    # t's factors: g x + 3g as (x + 3) g (~g2*g against g x + 3g + x + 2log g + 5;
    # SymPy #3883), the slot's predicate deciding
    if p.kind == _P_ADD && q.kind == _P_MUL && length(q.slots) == 1 && isempty(q.kids) && !isempty(q.literals) &&
       _getb(B, q.slots[1].name) === nothing
        t = prod(q.literals; init = Sym(q.num))
        tf = _mul_slot_parts(t)
        G = Int[]
        for j in eachindex(elems)
            used[j] && continue
            ef = _mul_slot_parts(elems[j])
            all(f -> count(g -> _eq(g, f), ef) >= count(g -> _eq(g, f), tf), tf) && push!(G, j)
        end
        if length(G) >= 2
            v = _add_many(elems[j] / t for j in G)
            used[G] .= true
            r = _bind(B, q.slots[1].name, v, q.slots[1].pred, _gothers(p, i + 1, s, elems, used, k))
            used[G] .= false
            r && return true
        end
    end
    false
end

# a slot's value from a group of elements: their sum (divided by the slot's scale) or
# product. The group's terms (factors) are a subsequence of the subject's, so already in
# canonical order: the node is built from them directly.
function _group_value(p::_PNode, sl::_PNode, s::Sym, elems::Vector{Sym}, G::Vector{Int})
    if length(G) == length(elems) && sl.num == N1 &&     # all of s: s itself
       (p.kind == _P_ADD ? s.kind == ADD : s.kind == MUL && p.num == N1)
        return s
    end
    issorted(G) || (G = sort(G))
    if p.kind == _P_ADD
        if s.kind == ADD
            n, c = length(s.args), N0
            idx = Int[]
            for j in G
                j > n ? (c = s.num) : push!(idx, j)
            end
            v = _mkadd(c, s.args[idx], s.coefs[idx])
        else
            v = isempty(G) ? ZERO : s
        end
        return sl.num == N1 ? v : _scale(v, N1 / sl.num)
    end
    if s.kind == MUL
        n, c = length(s.args), N1
        idx = Int[]
        for j in G
            j > n ? (c = elems[j].num) : push!(idx, j)
        end
        return _mkmul(c, s.args[idx], s.exps[idx])
    end
    prod((elems[j] for j in G); init = ONE)
end

_isneg(n::SymNumber) = try n < N0 catch; false end
_isneg(e::Sym) = (e.kind == NUMBER || e.kind == MUL) && _isneg(e.num)

function _pm_slots(p::_PNode, order::Vector{_PNode}, i::Int, s::Sym, elems::Vector{Sym}, used::BitVector, B::_Binds, k::_Goal)::Bool
    i > length(order) && return all(used) && _run(k, B)
    sl = order[i]
    old = _getb(B, sl.name)
    if old !== nothing                       # a bound slot takes its value's elements
        old isa Sym || return false          # (none for 1 in a product, 0 in a sum)
        parts = p.kind == _P_ADD ? _add_parts(sl.num == N1 ? old : Sym(sl.num) * old) : _mul_slot_parts(old)
        idx = Int[]
        for v in parts
            j = findfirst(jj -> !used[jj] && !(jj in idx) && _eq(elems[jj], v), eachindex(elems))
            j === nothing && return false
            push!(idx, j)
        end
        used[idx] .= true
        rb = _pm_slots(p, order, i + 1, s, elems, used, B, k)
        used[idx] .= false
        return rb
    end
    # the free elements, the number (always last in elems) first: ~a*~x against 2x is a => 2
    n = length(elems)
    numlast = n > 0 && !used[n] && elems[n].kind == NUMBER
    free = numlast ? [n] : Int[]
    for j in 1:(numlast ? n - 1 : n)
        used[j] || push!(free, j)
    end
    if i == length(order)                    # the last slot takes what is left
        isempty(free) && !_zero_ok(sl) && return false
        return _bind(B, sl.name, _group_value(p, sl, s, elems, free), sl.pred, k)
    end
    need = count(s -> !_zero_ok(s), @view order[(i + 1):end])
    maxn = length(free) - need
    maxn < 0 && return false
    sl.num != N1 && sort!(free; by = j -> _isneg(elems[j]) != _isneg(sl.num))   # -~y: negative terms first
    try_group(G) = begin
        used[G] .= true
        r = _bind(B, sl.name, _group_value(p, sl, s, elems, G), sl.pred, _gslots(p, order, i + 1, s, elems, used, k))
        used[G] .= false
        r
    end
    numj = sl.flavor == _SL_DEF ? findfirst(j -> elems[j].kind == NUMBER, free) : nothing
    if _zero_ok(sl)
        numj === nothing || maxn < 1 || try_group([free[numj]]) && return true
        try_group(Int[]) && return true
    end
    for m in 1:maxn
        _combinations(free, m) do G
            numj !== nothing && m == 1 && G[1] == free[numj] && return false
            try_group(G)
        end && return true
    end
    false
end

# a bound value's elements in a product: its factors and its coefficient
function _mul_slot_parts(v::Sym)
    fs, d = _mul_parts(v)
    d == N1 || push!(fs, Sym(d))
    fs
end

# f on each m-element subset of xs, in lexicographic order, until f returns true
function _combinations(f, xs::Vector{Int}, m::Int)
    n = length(xs)
    idx = collect(1:m)
    G = Vector{Int}(undef, m)
    while true
        for t in 1:m
            G[t] = xs[idx[t]]
        end
        f(copy(G)) && return true
        t = m
        while t >= 1 && idx[t] == n - m + t
            t -= 1
        end
        t == 0 && return false
        idx[t] += 1
        for u in (t + 1):m
            idx[u] = idx[u - 1] + 1
        end
    end
end

# ---- the interface

_matchsubject(ex) = ex isa Sym ? ex : Sym(ex)

"""
    match(p::SymJ.Pattern, ex)

The first match of the pattern `p` against `ex`, as a `Dict` from slot names to values,
or `nothing`. See [`SymJ.pattern`](@ref).
"""
function Base.match(p::Pattern, ex)
    out = Ref{Any}(nothing)
    _pm(p.node, _matchsubject(ex), _Binds(), _gdone(B -> (out[] = _bdict(B); true)))
    out[]
end

"""
    eachmatch(p::SymJ.Pattern, ex)

Every match of the pattern `p` against `ex`, as a vector of `Dict`s, in the order the
search finds them. See [`SymJ.pattern`](@ref).
"""
function Base.eachmatch(p::Pattern, ex)
    out = Dict{Symbol,Any}[]
    _pm(p.node, _matchsubject(ex), _Binds(), _gdone(B -> (d = _bdict(B); any(o -> isequal(o, d), out) || push!(out, d); false)))
    out
end

"""
    occursin(p::SymJ.Pattern, ex)

Whether the pattern `p` matches `ex` or a part of it: a term of a sum, a factor of a
product, an argument. See [`SymJ.pattern`](@ref).
"""
Base.occursin(p::Pattern, ex) = _occurs(p.node, _matchsubject(ex))

function _occurs(p::_PNode, s::Sym)
    _pm(p, s, _Binds(), _gdone(_ -> true)) && return true
    parts = s.kind == ADD ? _add_parts(s) : s.kind == MUL ? first(_mul_parts(s)) : s.args
    s.kind == ADD || s.kind == MUL ? any(t -> !_eq(t, s) && _occurs(p, t), parts) : any(t -> _occurs(p, t), parts)
end

# ---- macros: patterns and rules written in code

# the pattern expression with each slot's predicate interpolated, so that it is
# evaluated where the macro is called
function _interp_preds(ex)
    ex isa Expr || return ex
    if _isslotexpr(ex)
        return Expr(:call, :~, _interp_pred_spec(ex.args[2]))
    end
    Expr(ex.head, (_interp_preds(a) for a in ex.args)...)
end
function _interp_pred_spec(a)
    a isa Expr && a.head === :(::) && return Expr(:(::), a.args[1], Expr(:$, a.args[2]))
    a isa Expr && a.head === :call && length(a.args) == 2 && a.args[1] in (:~, :!) &&
        return Expr(:call, a.args[1], _interp_pred_spec(a.args[2]))
    a
end

"""
    SymJ.@pattern ex

The pattern [`SymJ.pattern`](@ref) makes from `ex`, written without quoting. The
slots' predicates are evaluated where the macro is called, and `\$v` puts in the value
of `v`; other names are symbols (`a` in a pattern is `Sym(:a)`). Not exported.

```julia
isodd3(n) = isodd(n) && n > 3
p = SymJ.@pattern (~x)^(~n::isodd3)
c = sin(t)
q = SymJ.@pattern ~x + \$c
```
"""
macro pattern(ex)
    esc(:($pattern($(Expr(:quote, _interp_preds(ex))))))
end

"""
    SymJ.Rule

A rewrite rule, made by [`SymJ.@rule`](@ref) or [`SymJ.rule`](@ref). Called on an
expression, it gives the rewritten expression, or `nothing` when the left side doesn't
match (or every match's right side is `nothing`).
"""
struct Rule
    lhs::Pattern
    rhs::Any            # the bindings (a _Binds) to the value, or nothing to reject the match
    # the right side as written, for show: the text is made only when the rule is shown,
    # so the rules made while SymJ loads print nothing (printing an expression there
    # overflowed the stack of a WebAssembly build)
    src::Any
end
Base.show(io::IO, r::Rule) = print(io, "rule(", r.lhs.ex, " => ", r.src, ")")

function (r::Rule)(ex)
    _quickfail(r.lhs.node, _matchsubject(ex)) && return nothing
    out = Ref{Any}(nothing)
    done(B) = (v = r.rhs(B); v === nothing ? false : (out[] = v isa Sym ? v : Sym(v); true))
    _pm(r.lhs.node, _matchsubject(ex), _Binds(), _gdone(done))
    out[]
end

# a rule, once its right side's slots are known to be the left side's
function _mkrule(lhs::Pattern, f, t)
    missing = setdiff(_rhs_slots!(Set{Symbol}(), t), _slotnames!(Set{Symbol}(), lhs.ex))
    isempty(missing) || throw(ArgumentError("rule: ~$(first(missing)) is not a slot of the left side, $(lhs.ex)"))
    Rule(lhs, f, t)
end
function _rhs_slots!(out::Set{Symbol}, ex)
    ex isa Expr || return out
    _isslotexpr(ex) && (push!(out, first(_slotspec(ex.args[2]))); return out)
    foreach(a -> _rhs_slots!(out, a), ex.args)
    out
end

# the right side's code, with ~x the bound value b[:x]
function _rhs_code(ex, b::Symbol)
    ex isa Expr || return ex
    _isslotexpr(ex) && return :($b[$(QuoteNode(first(_slotspec(ex.args[2]))))])
    Expr(ex.head, (_rhs_code(a, b) for a in ex.args)...)
end

"""
    SymJ.@rule lhs => rhs

A rewrite rule: when the pattern `lhs` (as for [`SymJ.@pattern`](@ref)) matches, the
result is `rhs`, Julia code run where the macro is called with `~x` the value bound to
the slot `~x`. A right side that gives `nothing` rejects the match, and the search goes
on to the next. Use with [`SymJ.rewrite`](@ref) or `replace`, or call the rule on an
expression. Not exported.

```julia
r = SymJ.@rule sin(~x)^2 + cos(~x)^2 + ~~r => 1 + ~r
r(sin(t)^2 + cos(t)^2 + a)               # 1 + a
SymJ.@rule log(~x * ~y) => log(~x) + log(~y)
SymJ.@rule ~x^(~n::isinteger) => ~n * ~x^(~n - 1)
SymJ.@rule (~f)(~x + 2π) => (~f in (sin, cos) ? (~f)(~x) : nothing)
```
"""
macro rule(ex)
    (ex isa Expr && ex.head === :call && length(ex.args) == 3 && ex.args[1] === :(=>)) ||
        throw(ArgumentError("@rule: write the rule as lhs => rhs"))
    lhs, rhs = ex.args[2], ex.args[3]
    b = gensym(:b)
    esc(:($_mkrule($pattern($(Expr(:quote, _interp_preds(lhs)))), $b -> $(_rhs_code(rhs, b)), $(QuoteNode(rhs)))))
end

"""
    SymJ.rule(lhs => rhs)

A rewrite rule made at run time: `lhs` is a pattern or a quoted pattern, and `rhs` either
a quoted template, filled in with the bindings (`~x` its value, `(~f)(…)` the bound
function, a sequence slot's arguments in place), or a function of the bindings (a
`Dict`) that gives the value, or `nothing` to reject the match. See
[`SymJ.@rule`](@ref). Not exported.

```julia
SymJ.rule(:(sin(~x)^2) => :(1 - cos(~x)^2))
SymJ.rule(:((~x)^(~n)) => d -> d[:n] * d[:x]^(d[:n] - 1))
```
"""
function rule(p::Pair)
    lhs = p.first isa Pattern ? p.first : pattern(p.first)
    t = p.second
    t isa _Callable && !(t isa Sym) && return Rule(lhs, B -> t(_bdict(B)), t)
    _mkrule(lhs, d -> _to_pat(t, _PatBuild(d)), t)
end

# ---- rewriting

# e with f applied to its parts: a sum's terms, a product's factors, a power's base and
# exponent, a function's arguments; e itself when nothing changes
function _rw_parts(f, e::Sym)
    isempty(e.args) && return e
    k = e.kind
    if k == ADD
        ts = _add_parts(e)
        e.num == N0 || pop!(ts)
        na = Sym[f(t) for t in ts]
        all(i -> na[i] === ts[i], eachindex(ts)) && return e
        return Sym(e.num) + _add_many(na)
    elseif k == MUL
        fs, c = _mul_parts(e)
        nm = Sym[f(t) for t in fs]
        all(i -> nm[i] === fs[i], eachindex(fs)) && return e
        return Sym(c) * prod(nm; init = ONE)
    end
    new = Sym[f(a) for a in e.args]
    all(i -> new[i] === e.args[i], eachindex(new)) && return e
    _rebuild_node(e, new)
end

# rules indexed by what their left side can match: those whose left side is a function
# application (or a literal one) only at function nodes of that name, head slots only at
# function nodes, the rest everywhere; each list keeps the rules' order. The lists are
# built once, so a set can be shared (as simplify's is).
struct _RuleSet
    rules::Vector{Rule}
    generic::Vector{Int}
    anyfn::Vector{Int}                 # at a function node with no rules for its name
    byname::Dict{Symbol,Vector{Int}}   # per function name, all three kinds merged
end

function _RuleSet(rules::Vector{Rule})
    generic, anyfn, byname = Int[], Int[], Dict{Symbol,Vector{Int}}()
    for (i, r) in enumerate(rules)
        n = r.lhs.node
        if n.kind == _P_FN || (n.kind == _P_LIT && n.sym.kind == FN)
            push!(get!(byname, n.kind == _P_FN ? n.name : n.sym.name, Int[]), i)
        elseif n.kind == _P_HEAD
            push!(anyfn, i)
        else
            push!(generic, i)
        end
    end
    for (name, is) in byname
        byname[name] = sort!(vcat(is, anyfn, generic))
    end
    _RuleSet(rules, generic, sort!(vcat(anyfn, generic)), byname)
end

_candidates(R::_RuleSet, e::Sym) = e.kind == FN ? get(R.byname, e.name, R.anyfn) : R.generic

function _rw_at(R::_RuleSet, e::Sym, changed::Ref{Bool})
    for i in _candidates(R, e)
        v = R.rules[i](e)
        v === nothing && continue
        _eq(v, e) && return e
        changed[] = true
        return v
    end
    e
end

_rw_post(rules, e::Sym, changed) = _rw_at(rules, _rw_parts(t -> _rw_post(rules, t, changed), e), changed)
_rw_pre(rules, e::Sym, changed) = _rw_parts(t -> _rw_pre(rules, t, changed), _rw_at(rules, e, changed))

"""
    SymJ.rewrite(ex, rules...; order = :post, fixpoint = true, maxsteps = 100)

`ex` with the rules applied wherever they match: to every part (the terms of a sum, the
factors of a product, the arguments of a function), from the leaves up (`order =
:post`) or from the top down (`:pre`). At each part the first rule that gives a result
is used. With `fixpoint = true` the walk is repeated until nothing changes, at most
`maxsteps` times, with a warning when that limit is reached. `rules` are
[`SymJ.Rule`](@ref)s, or vectors of them. Not exported.

```julia
r = SymJ.@rule log(~x * ~y) => log(~x) + log(~y)
SymJ.rewrite(log(a * b * c), r)          # log(a) + log(b) + log(c)
```
"""
function rewrite(ex, rules...; order::Symbol = :post, fixpoint::Bool = true, maxsteps::Integer = 100)
    rs = Rule[]
    for r in rules
        if r isa Rule
            push!(rs, r)
        elseif r isa AbstractVector && all(q -> q isa Rule, r)
            append!(rs, r)
        else
            # (a Symbol such as :piecewise fell into append! with a MethodError; SymPy #12639)
            throw(ArgumentError("rewrite: $(repr(r)) is not a rule or a vector of rules" *
                (r isa Symbol ? "; to rewrite in terms of a function give the function, rewrite(ex, sin) (or use piecewise(ex) for piecewise)" : "")))
        end
    end
    order in (:post, :pre) || throw(ArgumentError("rewrite: order is :post or :pre, not $order"))
    _rewrite(_RuleSet(rs), _matchsubject(ex), order, fixpoint, maxsteps)
end

function _rewrite(R::_RuleSet, e::Sym, order::Symbol = :post, fixpoint::Bool = true, maxsteps::Integer = 100)
    for _ in 1:(fixpoint ? maxsteps : 1)
        changed = Ref(false)
        e = order === :post ? _rw_post(R, e, changed) : _rw_pre(R, e, changed)
        changed[] || return e
    end
    fixpoint && @warn "rewrite: still changing after $maxsteps passes; stopping"
    e
end

"""
    replace(ex::Sym, rules::SymJ.Rule...)
    replace(ex::Sym, old => new, ...)
    replace(f, ex::Sym)

`ex` with its subexpressions replaced, in one pass from the leaves up (SymPy's
`replace`): each part (a term of a sum, a factor of a product, a numeric coefficient, a
power's base and exponent, a function's argument) is done first, then the expression
made of the results is tried. At each subexpression the first replacement that applies
is used, and a result is not searched again. `old => new` is one of:

- a pattern (a [`SymJ.Pattern`](@ref) or a quoted one, `:(sin(~x))`) and a template or
  a function of the bindings, as for [`SymJ.rule`](@ref);
- a predicate and a function, `(e -> SymJ.isnumber(e) && e > 2) => (e -> e - 1)`: each
  subexpression for which `old(e)` is `true` replaced by `new(e)`;
- an expression and a value: that subexpression (as `subs` does).

`replace(f, ex)` (as Julia's `replace(f, A)`) replaces each subexpression `e` by `f(e)`
(return `e` to keep it). With rules only, the one pass of [`SymJ.rewrite`](@ref) with
`fixpoint = false`.

```julia
@syms x y
replace(sin(x) + sin(y)^2, :(sin(~u)) => :(cos(~u)))              # cos(x) + cos(y)^2
replace(exp(x) + exp(2y), :(exp(~u)) => :(1 + ~u))                 # x + 2y + 2
replace(x^2 + 3x + 5, (e -> SymJ.isnumber(e) && e > 2) => (e -> e - 1))   # x^2 + 2x + 4
replace(e -> SymJ.isnumber(e) ? 2e : e, x^2 + 3x + 1)              # x^4 + 6x + 2
```
"""
Base.replace(ex::Sym, r::Rule) = rewrite(ex, r; fixpoint = false)
Base.replace(ex::Sym, r::Rule, s::Rule, rs::Rule...) = rewrite(ex, r, s, rs...; fixpoint = false)
Base.replace(ex::Sym, p::Pair) = _replace_with(ex, (p,))
Base.replace(ex::Sym, p::Pair, q::Pair, rest::Pair...) = _replace_with(ex, (p, q, rest...))
Base.replace(ex::Sym, p::Union{Pair,Rule}, q::Union{Pair,Rule}, rest::Union{Pair,Rule}...) = _replace_with(ex, (p, q, rest...))
function _replace_with(ex::Sym, ps)
    fs = Any[_replacer(q) for q in ps]
    _replace_walk(e -> (for f in fs; v = f(e); v === nothing || return v; end; nothing), ex)
end
Base.replace(::AbstractSymbolic, ::Sym) = throw(ArgumentError("replace: give the replacements as old => new"))
function Base.replace(f::Function, ex::Sym)
    _replace_walk(e -> (v = f(e); v === nothing ? nothing : Sym(v)), ex)
end

# bottom-up: the parts first (numeric coefficients and constants among them), then the
# node built from them; an unchanged node is kept as it is
function _replace_walk(f, e::Sym)::Sym
    e2 = _replace_parts(t -> _replace_walk(f, t), e)
    v = f(e2)
    v === nothing ? e2 : Sym(v)
end
function _replace_parts(g, e::Sym)
    isempty(e.args) && return e
    k = e.kind
    if k == ADD
        c, c2 = Sym(e.num), iszero(e.num) ? ZERO : g(Sym(e.num))
        ts = Sym[Sym(q) * a for (q, a) in zip(e.coefs, e.args)]
        na = Sym[g(t) for t in ts]
        (_eq(c, c2) && all(i -> na[i] === ts[i], eachindex(ts))) && return e
        return c2 + _add_many(na)
    elseif k == MUL
        c = Sym(e.num)
        c2 = isone(e.num) ? ONE : g(c)
        fs = Sym[isone(p) ? b : b^p for (b, p) in zip(e.args, e.exps)]
        nm = Sym[g(t) for t in fs]
        (_eq(c, c2) && all(i -> nm[i] === fs[i], eachindex(fs))) && return e
        return c2 * prod(nm; init = ONE)
    end
    new = Sym[g(a) for a in e.args]
    all(i -> new[i] === e.args[i], eachindex(new)) && return e
    _rebuild_node(e, new)
end

# a replacement as a function of a subexpression: its replacement, or nothing
_replacer(r::Rule) = e -> r(e)
function _replacer(p::Pair)
    old, new = p.first, p.second
    if old isa Union{Pattern,Expr,QuoteNode}
        r = rule(old => new)
        return e -> r(e)
    elseif old isa Sym || old isa Number
        o = Sym(old)
        return e -> _eq(e, o) ? Sym(new) : nothing
    end
    old isa _Callable || throw(ArgumentError("replace: $old => $new is not a replacement"))
    new isa _Callable || throw(ArgumentError("replace: $new is not a function (for the predicate $old)"))
    function (e)
        t = old(e)
        t isa Bool || throw(ArgumentError("replace: $old($e) is $t, not true or false; to replace calls of a function, use a pattern, such as :(sin(~x)) => :(cos(~x))"))
        t ? Sym(new(e)) : nothing
    end
end
