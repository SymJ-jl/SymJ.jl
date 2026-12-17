# Answers by cases: an operation that takes assumptions asks for decisions (does this
# fact hold?) with `_decide`. When the assumptions do not settle one, the operation is
# run again for each way it can go, the case's condition added to the assumptions:
#   - a fact c ⋈ 0 with c known to be real: one case for each sign of c the assumptions
#     allow (c < 0, c = 0, c > 0);
#   - otherwise two cases, the fact and its negation (`!(a ≫ 0)`, which with symbols
#     complex by default includes a not real). The negation is recorded as a decided
#     answer rather than added as a fact.
# A fact is first reduced to a simpler one where that is equivalent (√a > 0 to a > 0,
# 1/a > 0 to a > 0, 2a - 1 > 0 to a > 1/2). Cases with the same answer are merged, as in
# GruntzLimit (c < 0 and c = 0 to c ≤ 0). With one case and no conditions, the answer is
# returned as it is.

"""
    Cases

The answer of an operation that depends on facts the assumptions do not decide: a
vector of `conditions => answer` pairs, the conditions a vector of facts that all hold
in that case. Not exported.

Calling it with values for the symbols in the conditions, `cs(a => 2)`, gives the
answer for those values; indexing with them, `cs[a => 2]`, gives their case. `subs`
substitutes into each case, keeping those whose conditions still can hold, and `limit`
takes the cases that hold near the point.

```julia
cs = solve(x^2 ~ a, x; assume = (x ≫ 0,))
cs[1]          # [a ≫ 0] => [sqrt(a)]
cs(a => 4)     # [2]
```
"""
struct Cases{T} <: AbstractVector{Pair{Vector{Any},T}}
    cases::Vector{Pair{Vector{Any},T}}
end
Base.size(cs::Cases) = size(cs.cases)
Base.getindex(cs::Cases, i::Int) = cs.cases[i]
Base.IndexStyle(::Type{<:Cases}) = IndexLinear()

function Base.getindex(cs::Cases, vals::Pair...)
    for c in cs.cases
        all(f -> _holds_at(f, vals), c.first) && return c
    end
    throw(ArgumentError("no case holds for $(join(vals, ", "))"))
end
function (cs::Cases)(vals::Pair...)
    v = cs[vals...].second
    v isa Exception && throw(v)
    _subsvals(v, vals)
end
_subsvals(v::Sym, vals) = subs(v, vals...)
_subsvals(v::AbstractVector{Sym}, vals) = Sym[_subsvals(u, vals) for u in v]
_subsvals(v::AbstractVector, vals) = map(u -> _subsvals(u, vals), v)
_subsvals(v::AbstractDict{Sym,Sym}, vals) = Dict{Sym,Sym}(k => subs(w, vals...) for (k, w) in v)
_subsvals(v::SymSet, vals) = (sb(e) = e === nothing ? nothing : subs(e, vals...);
    SymSet(SymInterval[SymInterval(sb(I.lo), sb(I.hi), I.lclosed, I.rclosed) for I in v.intervals], v.var))
_subsvals(v, vals) = v

# shown as GruntzLimit shows its LimitCases: conditions with Julia's operators
function Base.show(io::IO, ::MIME"text/plain", cs::Cases)
    println(io, "Cases with ", length(cs.cases), " cases:")
    for (i, (conds, v)) in enumerate(cs.cases)
        print(io, "  ")
        isempty(conds) ? print(io, "always") : print(io, _condsstring(conds))
        print(io, "  =>  ")
        v isa Exception ? print(io, sprint(showerror, v)) :
            v isa AbstractVector{Sym} ? print(io, "[", join(v, ", "), "]") : show(io, v)
        i < length(cs.cases) && println(io)
    end
end

# the negation of a fact, as a condition (not added to the assumptions)
struct _NotFact
    f::Any
end
Base.show(io::IO, n::_NotFact) = print(io, "!(", n.f, ")")
Base.:(==)(a::_NotFact, b::_NotFact) = a.f == b.f
Base.hash(n::_NotFact, h::UInt) = hash(n.f, hash(:not, h))
const _ASCII_REL = Dict(:eq => "==", :ne => "!=", :lt => "<", :le => "<=", :gt => ">", :ge => ">=")
_condstring(c::Relation) = string(c.lhs, " ", _ASCII_REL[c.op], " ", c.rhs)
_condstring(c::_NotFact) = "!(" * _condstring(c.f) * ")"
_condstring(c::FactAnd) = join(("(" * _condstring(g) * ")" for g in c.facts), " && ")
_condstring(c::FactOr) = join(("(" * _condstring(g) * ")" for g in c.facts), " || ")
_condstring(c) = string(c)
# a lower and an upper bound of the same expression chained: -3 < a < 3
function _condsstring(conds)
    parts, used = String[], falses(length(conds))
    for (i, c) in enumerate(conds)
        used[i] && continue
        used[i] = true
        if c isa Relation && c.op in (:gt, :ge, :lt, :le)       # in either order
            lower = c.op in (:gt, :ge)
            j = findfirst(k -> !used[k] && conds[k] isa Relation &&
                               conds[k].op in (lower ? (:lt, :le) : (:gt, :ge)) &&
                               _eq(conds[k].lhs, c.lhs), eachindex(conds))
            if j !== nothing
                used[j] = true
                l, u = lower ? (c, conds[j]) : (conds[j], c)
                lo, hi = l.op === :gt ? "<" : "<=", u.op === :lt ? "<" : "<="
                push!(parts, string(l.rhs, " ", lo, " ", l.lhs, " ", hi, " ", u.rhs))
                continue
            end
        end
        push!(parts, _condstring(c))
    end
    join(parts, " && ")
end

# does the condition hold for these values?
function _holds_at(f, vals)
    f isa _NotFact && return !_holds_at(f.f, vals)
    if f isa Membership
        v = subs(f.x, vals...)
        r = v in f.set
        r isa Bool || throw(ArgumentError("give values for the symbols in $f"))
        return r != f.negated
    end
    r = f::Relation
    d = subs(r.lhs - r.rhs, vals...)
    _hassymbol(d) && throw(ArgumentError("give values for the symbols in $r"))
    if r.op in (:lt, :le, :gt, :ge) && _isreal_const(d) !== true
        return false                         # an order fact needs a real number
    end
    v = _decide(Relation(r.op, d, ZERO))
    v isa Bool ? v : false
end

## decisions

struct _NeedDecision <: Exception
    f::Any                               # a Relation c ⋈ 0, or a Membership
end

# decided answers for the facts the assumptions cannot add (negations)
const _DECIDED = ScopedValue{Dict{Any,Bool}}(Dict{Any,Bool}())

# does the fact hold? Throws _NeedDecision when the assumptions do not say
function _decide(f, A::Assumptions)
    d = _DECIDED[]
    haskey(d, f) && return d[f]
    v = _holds(f, A)
    v === nothing || return v
    g = _reduce_fact(f)                       # an equivalent fact, perhaps decided
    haskey(d, g) && return d[g]
    g == f || (v = _holds(g, A)) === nothing || return v
    throw(_NeedDecision(f))
end

# true, false or nothing (nothing too for a fact undefined at the values given, F3/w at
# w = 0, a definite integral's case on a singular point that is no point there; SymPy
# #11992, #12568, #12249)
_holds(f, A::Assumptions) = try
    _holds_(f, A)
catch err
    _isdivzero(err) || rethrow()
    nothing
end
function _holds_(f, A::Assumptions)
    if f isa Membership
        # a constant: as ∈ decides it (log(3)/log(2) ∈ ℤ is false; SymPy #9152)
        if !_hassymbol(f.x)
            r = try f.x in f.set catch err; err isa ArgumentError || rethrow(); nothing end
            r isa Bool && return r != f.negated
        end
        q = f.set.rank == _ZR ? _isinteger(f.x, A) : f.set.rank == _RR ? _isreal(f.x, A) :
            f.set.rank == _CR ? true : _isrational(f.x, A)
        return q === nothing ? nothing : q != f.negated
    end
    r = f::Relation
    c = expand(r.lhs - r.rhs)
    if r.op in (:eq, :ne)
        nz = _isnonzero(c, A)
        return nz === nothing ? nothing : (r.op === :ne) == nz
    end
    m = _signs(c, A)
    if m === nothing
        return _isreal(c, A) === false ? false : nothing
    end
    ok = r.op === :lt ? _NEG : r.op === :le ? (_NEG | _ZER) : r.op === :gt ? _POS : (_POS | _ZER)
    m & ~ok == 0 ? true : m & ok == 0 ? false : nothing
end

function _isrational(e::Sym, A::Assumptions)
    _isinteger(e, A) === true && return true
    e.kind == NUMBER && return isexact(e.num)
    _hassymbol(e) || return _const_rational(e)
    _isnamed(e) && return get(A.dom, e, _CR) <= _QR ? true : get(A.notin, e, Int8(0)) >= _QR ? false : nothing
    nothing
end

## reducing a fact to an equivalent simpler one

const _FALSE = Relation(:eq, ONE, ZERO)

# f ⇔ the result; f itself when nothing simpler is known
function _reduce_fact(f)
    if f isa Membership && f.set.rank == _RR && !f.negated
        # b^q, q not an integer, |q| < 1 (and k b^q, k real): real exactly when b ≥ 0
        c = f.x
        c.kind == MUL && length(c.args) == 1 && (c = c.args[1]^c.exps[1])
        if c.kind == POW && c.args[2].kind == NUMBER && isexact(c.args[2].num) &&
           !isone(_denominator(c.args[2].num)) && abs(c.args[2].num) < N1
            return _solved_for(Relation(c.args[2].num > N0 ? :ge : :gt, c.args[1], ZERO))
        end
        return f
    end
    f isa Relation || return f
    r = Relation(f.op, expand(f.lhs - f.rhs), ZERO)
    for _ in 1:8
        g = _reduce_once(r)
        g === nothing && break
        r = g
    end
    _solved_for(r)
end

function _reduce_once(r::Relation)
    c = r.lhs
    flip(op) = op === :lt ? :gt : op === :le ? :ge : op === :gt ? :lt : op === :ge ? :le : op
    if c.kind == MUL && length(c.args) == 1               # k * b^q
        k = c.num
        op = k < N0 ? flip(r.op) : r.op
        return Relation(op, c.args[1]^c.exps[1], ZERO)
    end
    if c.kind == POW && c.args[2].kind == NUMBER && isexact(c.args[2].num) && r.op in (:lt, :le, :gt, :ge)
        b, q = c.args[1], c.args[2].num
        if isone(_denominator(q)) && isodd(_numerator(q))
            # b^n, n odd: the sign of b (never zero for n < 0)
            return Relation(q < N0 && r.op === :le ? :lt : q < N0 && r.op === :ge ? :gt : r.op, b, ZERO)
        elseif !isone(_denominator(q)) && abs(q) < N1
            # b^q, q not an integer, |q| < 1: real and positive exactly when b > 0, zero
            # when b = 0 (q > 0), never negative
            r.op === :gt && return Relation(:gt, b, ZERO)
            r.op === :ge && return Relation(q > N0 ? :ge : :gt, b, ZERO)
            r.op === :le && q > N0 && return Relation(:eq, b, ZERO)
            return _FALSE
        end
    end
    nothing
end

# c ⋈ 0 with c linear in a symbol: that symbol against the rest (2a - 1 > 0 to a > 1/2,
# a - b < 0 to a < b)
function _solved_for(r::Relation)
    vs = _named(r.lhs)
    isempty(vs) && return r
    a, k = _linform(r.lhs)
    i = findfirst(v -> haskey(a, v), vs)
    i === nothing && return r.op in (:eq, :ne) ? _solved_for_reciprocal(r, vs) : _solved_for_quotient(r)
    p = vs[i]
    c = a[p]
    rest = expand(r.lhs - Sym(c) * p)
    has(rest, p) && return r
    k = rest
    op = c < N0 && r.op in (:lt, :le, :gt, :ge) ?
        Dict(:lt => :gt, :le => :ge, :gt => :lt, :ge => :le)[r.op] : r.op
    Relation(op, p, -k / Sym(c))
end

# c/q ⋈ 0 (an order relation, c a number, q with symbols): q ⋈′ 0, 1/q having q's sign,
# ⋈ flipped for c < 0, q's positive numeric factor dropped and then solved for a symbol if
# linear (-1/(4a) > 0, a sign the integrator asks, is a < 0; -1/(4ab) > 0 is ab < 0); else
# r as it is
function _solved_for_quotient(r::Relation)
    flip = Dict(:lt => :gt, :le => :ge, :gt => :lt, :ge => :le)
    # (a sum without its numeric content: 4t^2 - 4 > 0 as t^2 - 1 > 0, 1 - t^2 > 0 as
    # t^2 - 1 < 0)
    if iszero(r.rhs) && r.op in keys(flip) && (c = _content_free(r.lhs); c !== r.lhs)
        q = cancel(r.lhs / c)
        q.kind == NUMBER && return Relation(q.num > N0 ? r.op : flip[r.op], c, ZERO)
    end
    n, d = numer_denom(r.lhs)
    (n.kind == NUMBER && !iszero(n) && _hassymbol(d)) || return r
    op = n.num > N0 ? r.op : flip[r.op]
    if d.kind == MUL && d.num > N0
        d = d / Sym(d.num)
    elseif d.kind == MUL
        d, op = d / Sym(d.num) * (d.num > N0 ? 1 : -1), d.num > N0 ? op : flip[op]
    end
    q = Relation(op, d, ZERO)
    s = _solved_for(q)
    s === q ? q : s
end

# c/p + k ⋈ 0 (⋈ = or ≠), c and k numbers, c ≠ 0 ≠ k: p ⋈ -c/k, the equation times p,
# which is nonzero where c/p is defined (-1/a - 1 ~ 0 to a ~ -1, the case a = -1 of a
# parametric integral); else r as it is. (Not < or >: the sign of p would decide.)
function _solved_for_reciprocal(r::Relation, vs)
    for p in vs
        t = expand(r.lhs * p)
        a, _ = _linform(t)
        haskey(a, p) || continue
        k = a[p]
        c = expand(t - Sym(k) * p)
        (c.kind == NUMBER && !iszero(c) && !iszero(k)) || continue
        return Relation(r.op, p, -c / Sym(k))
    end
    r
end

## running an operation by cases

# the first factor of a product whose zero the assumptions leave open, or nothing
function _zero_factor(c::Sym, A::Assumptions)
    c.kind == MUL || return nothing
    count(_hassymbol, c.args) >= 2 || return nothing
    for (b, p) in zip(c.args, c.exps)
        _hassymbol(b) && p.kind == NUMBER && p.num > N0 || continue
        _isnonzero(b, A) === nothing && return b
    end
    nothing
end

# A with the fact g, nothing if they contradict; A itself when g cannot be added (a
# membership of an expression, a relation not supported), its answer then only decided
function _with_fact(A::Assumptions, g)
    g isa Membership && !_isnamed(g.x) && return A
    try
        _build(_flatten!(Any[], (A.facts, g)))
    catch err
        err isa ArgumentError || rethrow()
        A
    end
end

# a case u = c whose solutions are a neighbouring case's u > c (or u < c) at u = c,
# merged into it as u ≥ c (u ≤ c): a ≥ 0 => [a²], not a = 0 => [0] beside a > 0 => [a²]
function _merge_eq_cases(r::Cases)
    cs = collect(r.cases)
    merged = true
    while merged
        merged = false
        for i in eachindex(cs)
            ci = cs[i].first
            (length(ci) == 1 && ci[1] isa Relation && ci[1].op === :eq) || continue
            e = ci[1]
            vi = cs[i].second
            vi isa AbstractVector{Sym} || continue
            for j in eachindex(cs)
                j == i && continue
                cj = cs[j].first
                (length(cj) == 1 && cj[1] isa Relation && cj[1].op in (:gt, :lt) &&
                 _eq(cj[1].lhs, e.lhs) && _eq(cj[1].rhs, e.rhs)) || continue
                vj = cs[j].second
                vj isa AbstractVector{Sym} && length(vj) == length(vi) || continue
                at = try [cancel(subs(w, e.lhs => e.rhs)) for w in vj] catch err; _isdivzero(err) || rethrow(); continue end
                all(k -> _eq(at[k], vi[k]) || iszero(cancel(at[k] - vi[k])), eachindex(vi)) || continue
                cs[j] = Any[Relation(cj[1].op === :gt ? :ge : :le, e.lhs, e.rhs)] => vj
                deleteat!(cs, i)
                merged = true
                break
            end
            merged && break
        end
    end
    typeof(r)(cs)
end

const _MAX_CASES = 64

# a factor in the parameters alone is nonzero unless the facts make it zero: parameters
# take generic values (a*x = b gives b/a; ∫x^n is x^(n+1)/(n+1)), the special ones only
# when assumed (a ~ 0). Decided 2026-11-14, replacing cases on vanishing coefficients.
# With _GENERIC false (an equation the user wrote in the parameters alone; rank's
# generic = false), the zero is decided by cases instead.
# Parameters assumed integers have no generic values (every one counts: ∫cos(nx)cos(x)
# over [-π, π] is π at n = 1), so their zeros are cases too.
const _GENERIC = ScopedValue(true)
function _pnz(f::Sym, A::Assumptions)
    (_GENERIC[] && !any(p -> _isinteger(p, A) === true, _named(f))) &&
        return _holds(Relation(:ne, f, ZERO), A) !== false
    _decide(Relation(:ne, f, ZERO), A)
end

# run(A) gives the answer, asking for decisions with `_decide`; the answer, or a Cases
function _by_cases(run, A::Assumptions)
    count = Ref(0)
    leaves = _case_tree(run, A, Dict{Any,Bool}(), count)
    length(leaves) == 1 && isempty(leaves[1].first) &&
        return (v = leaves[1].second; v isa Exception ? throw(v) : v)
    # the same answer in every case is the answer (a split on acos(A) > 0 for A > 1,
    # complex, gave 2π/√(A² - 1) in each; SymPy #26283)
    vs = [l.second for l in leaves]
    !any(v -> v isa Exception, vs) && all(v -> isequal(v, vs[1]), vs) && return vs[1]
    T = typejoin(map(l -> typeof(l.second), leaves)...)
    Cases{T}([_simplify_conds(l.first, A) => l.second for l in leaves])
end

# a case's conditions without those the others imply (a ≥ 0 & a > 0 is a > 0), and an
# order relation in 1/p or 1/p² cleared of it where the others decide p's sign
# (1/a + 1 > 0 with a < 0 is a < -1, then a < 0 is implied; 1/a² - 1 > 0 is a² < 1)
function _simplify_conds(conds, A::Assumptions)
    out = Vector{Any}(conds)
    for i in eachindex(out)
        c = out[i]
        (c isa Relation && c.op in (:lt, :le, :gt, :ge)) || continue
        rest = [out[j] for j in eachindex(out) if j != i && !(out[j] isa _NotFact)]
        B = try _build(_flatten!(Any[], (A.facts, rest))) catch; nothing end
        B === nothing && continue
        r = _clear_reciprocal(c, B)
        r === nothing || (out[i] = r)
    end
    i = 1
    while i <= length(out)
        c = out[i]
        if !(c isa _NotFact)
            ii = i
            rest = [out[j] for j in eachindex(out) if j != ii && !(out[j] isa _NotFact)]
            B = try _build(_flatten!(Any[], (A.facts, rest))) catch; nothing end
            if B !== nothing && _holds(c, B) === true
                deleteat!(out, i)
                continue
            end
        end
        i += 1
    end
    out
end

# c/pⁿ + k ⋈ 0 (n = 1, 2; c, k numbers, nonzero) times pⁿ: for n = 1 with p's sign
# decided by B, p ⋈′ -c/k; for n = 2 with p real by B (p² > 0), p² ⋈′ -c/k; nothing
# otherwise
function _clear_reciprocal(r::Relation, B::Assumptions)
    flip = Dict(:lt => :gt, :le => :ge, :gt => :lt, :ge => :le)
    for p in _named(r.lhs)
        for n in (1, 2)
            t = expand(r.lhs * p^n)
            k = expand(diff(t, p, n) / factorial(n))
            c = expand(t - k * p^n)
            (k.kind == NUMBER && c.kind == NUMBER && !iszero(k) && !iszero(c)) || continue
            if n == 1
                s = _holds(Relation(:gt, p, ZERO), B) === true ? 1 :
                    _holds(Relation(:lt, p, ZERO), B) === true ? -1 : 0
                s == 0 && return nothing
            else
                # (p ≠ 0 where c/p² is defined; p real makes p² > 0)
                _ismarkedreal(B, p) || return nothing
                s = 1
            end
            op = s > 0 ? r.op : flip[r.op]                  # (c + k pⁿ) op 0
            op = k.num > N0 ? op : flip[op]                 # pⁿ op -c/k
            return Relation(op, p^n, -c / k)
        end
    end
    nothing
end

# do the assumptions B allow the decided facts d? An order relation decided false (or
# true) is checked once its symbols are known real; others are taken as consistent
function _decisions_consistent(B::Assumptions, d::Dict{Any,Bool})
    for (f, v) in d
        f isa Relation && f.op in (:lt, :le, :gt, :ge) || continue
        all(s -> _ismarkedreal(B, s), _named(f.lhs - f.rhs)) || continue
        h = _holds(f, B)
        h === nothing || h == v || return false
    end
    true
end

function _case_tree(run, A::Assumptions, decided::Dict{Any,Bool}, count::Ref{Int})::Vector{Pair{Vector{Any},Any}}
    need = try
        v = with(() -> run(A), _DECIDED => decided)
        # an answer by cases of its own (one for each root of a degenerate factor): its
        # cases as leaves here
        v isa Cases && return [c.first => c.second for c in v.cases]
        return [Any[] => v]
    catch err
        err isa _NeedDecision || (err isa ArgumentError ? (return [Any[] => err]) : rethrow())
        err
    end
    count[] += 1
    count[] > _MAX_CASES && return [Any[] => ArgumentError("too many cases: this case is left unsolved; assumptions that settle its conditions solve it (SymPy #12117)")]
    f = need.f
    fsize = f isa Relation ? _nodes(f.lhs - f.rhs) : f isa Membership ? _nodes(f.x) : 0
    fsize > _MAX_FACT_NODES && return [Any[] => ArgumentError("a condition too large to split on (of $fsize nodes): this case is left unsolved (SymPy #6818)")]
    g = _reduce_fact(f)
    # condition => (assumptions, decided); (typed: with Pair{Any,Any} the destructuring
    # below was inferred on Any, which loading ForwardDiff invalidated)
    branches = Pair{Any,Tuple{Assumptions,Dict{Any,Bool}}}[]
    c = g isa Relation ? expand(g.lhs - g.rhs) : nothing
    if g isa Relation && g.op in (:lt, :le, :gt, :ge) && _isreal(c, A) === true
        m = _signs(c, A)
        for (bit, op, s) in ((_NEG, :lt, -1), (_ZER, :eq, 0), (_POS, :gt, 1))
            m & bit == 0 && continue
            h = _solved_for(Relation(op, c, ZERO))
            B = _with_fact(A, h)
            B === nothing && continue
            d = copy(decided)
            d[f] = d[g] = _rel_cmp(g.op, s, 0)   # f ⇔ g, and g at this sign
            push!(branches, h => (B, d))
        end
    elseif g isa Relation && g.op in (:eq, :ne) && (h = _zero_factor(c, A)) !== nothing
        # a product is zero when a factor is: split on one factor at a time (a = 0 or
        # not, then b), not on the product, whose zero is not a fact about the symbols
        for op in (:eq, :ne)
            B = _with_fact(A, Relation(op, h, ZERO))
            B === nothing || push!(branches, _solved_for(Relation(op, h, ZERO)) => (B, decided))
        end
    elseif g isa Relation && g.op in (:eq, :ne)
        for op in (:eq, :ne)
            h = _solved_for(Relation(op, c, ZERO))
            B = _with_fact(A, h)
            B === nothing && continue
            d = copy(decided); d[f] = d[g] = op === g.op
            push!(branches, h => (B, d))
        end
    else
        B = _with_fact(A, g)
        d1 = copy(decided); d1[f] = d1[g] = true
        B === nothing || push!(branches, g => (B, d1))
        d2 = copy(decided); d2[f] = d2[g] = false
        push!(branches, _NotFact(g) => (A, d2))
    end
    # a branch whose earlier decisions its facts now contradict (not y ≥ 0, then y > 0,
    # which makes y real: impossible) is dropped (SymPy #6060)
    filter!(((cond, (B, d)),) -> _decisions_consistent(B, d), branches)
    isempty(branches) && return Pair{Any,Any}[]
    kids = [cond => _case_tree(run, B, d, count) for (cond, (B, d)) in branches]
    _merge_cases(kids)
end

# children with the same answers merged: all the same, no condition; two neighbouring
# signs, one condition (c < 0 and c = 0 give c ≤ 0)
function _merge_cases(kids)
    length(kids) == 1 && return [vcat(Any[kids[1].first], l.first) => l.second for l in kids[1].second]
    same(a, b) = length(a) == length(b) && all(_samecase(p, q) for (p, q) in zip(a, b))
    all(k -> same(k.second, kids[1].second), kids) && return kids[1].second
    ks = kids
    if length(kids) == 3 && all(k -> k.first isa Relation, kids)
        lt, eq, gt = kids
        if same(lt.second, eq.second)
            ks = [Relation(:le, lt.first.lhs, lt.first.rhs) => lt.second, gt]
        elseif same(eq.second, gt.second)
            ks = [lt, Relation(:ge, gt.first.lhs, gt.first.rhs) => gt.second]
        elseif same(lt.second, gt.second)
            ks = [Relation(:ne, lt.first.lhs, lt.first.rhs) => lt.second, eq]
        end
    end
    out = Pair{Vector{Any},Any}[]
    # (the conditions built as a Vector{Any}: an abstractly typed pair pushed goes through
    # convert(::Type{Vector{Any}}, ::AbstractArray), which loading ForwardDiff invalidates,
    # and with it most of SymJ)
    for (cond, ls) in ks, l in ls
        c = Any[cond]
        append!(c, l.first)
        push!(out, Pair{Vector{Any},Any}(c, l.second))
    end
    out
end
_samecase(p, q) = p.first == q.first && _sameanswer(p.second, q.second)
# equal answers, Cases compared case by case
_same_result(a, b) = a isa Cases && b isa Cases ?
    (length(a.cases) == length(b.cases) &&
     all(((p, q),) -> (isequal(p.first, q.first) || string(p.first) == string(q.first)) &&
                      _same_result(p.second, q.second), zip(a.cases, b.cases))) :
    _sameanswer(a, b)

_sameanswer(a, b) = a isa Exception || b isa Exception ? (typeof(a) == typeof(b) && sprint(showerror, a) == sprint(showerror, b)) :
    isequal(a, b)

## with assumptions: the roots the assumptions allow for x, by cases where that depends
## on facts they do not decide

function _solve_assumed(eq::Relation, x::Sym, A::Assumptions)
    _isnamed(x) || throw(ArgumentError("solve: $x is not a symbol"))
    eq.op === :eq || return _solve_ineq_assumed(eq, x, A)
    # floating point coefficients with parameters: the cases and solutions of the rationals
    # they stand for, the solutions' numbers floats again. Split as floats, the case
    # k0 = -k1 of (1.0k0 + 1.0k1)/(2.0(0.5k0 + 0.5k1)) left 0.0/0.0 (SymPy #26820).
    ex = eq.lhs - eq.rhs
    if !_isexactex(ex) && !_float_exponent(ex) && any(s -> !_eq(s, x), free_symbols(ex))
        # (each float as the shortest rational near it, 0.3 as 3/10: its binary value made a
        # quadratic's root 5.6e-17 √(2.9e31 x² - 6.5e31) - 0.3x; SymPy #2993)
        q = try _exactfloats(ex; short = true) catch err; err isa ArgumentError || rethrow(); nothing end
        if q !== nothing && _isexactex(q)
            fl(v) = v isa AbstractVector{Sym} ? Sym[_floatify(r) for r in v] : v
            r = _solve_assumed(Relation(:eq, q, ZERO), x, A)
            return r isa Cases ? _map_cases(fl, r) : fl(r)
        end
    end
    _by_cases(A) do B
        sub = [k => w for (k, w) in B.subst if !_eq(k, x)]
        e = try
            isempty(sub) ? eq : Relation(:eq, subs(eq.lhs, sub...), subs(eq.rhs, sub...))
        catch err
            _isdivzero(err) || rethrow()
            return Sym[]                          # a denominator vanishes: not defined
        end
        v = get(B.subst, x, nothing)
        if v !== nothing                          # x itself is given: does it solve eq?
            return _decide(Relation(:eq, expand(subs(e.lhs - e.rhs, x => v)), ZERO), B) ? Sym[v] : Sym[]
        end
        rs = with(() -> _solve_case(e, x, B), _SOLVE_ASSUME => B)
        # a set (an equation that holds on intervals): within what the assumptions allow
        if rs isa SymSet
            S = get(B.sets, x, nothing)
            return S === nothing ? rs : SymSet(intersect(rs, S).intervals, x)
        end
        filter(r -> _allowed(r, x, B), _real_if_tiny(rs, x, B))
    end
end

## degenerate parameter values: coefficients that vanish
#
# The solutions of an equation with parameters hold where its coefficients do not
# vanish (a*x = b gives b/a for a ≠ 0). Each coefficient whose zero the assumptions
# leave open is decided by cases: the leading coefficients of a polynomial in x, until
# one is nonzero (a*x^2 + b*x + c: a ≠ 0, else b ≠ 0, else c ≠ 0); a denominator free of
# x (where it vanishes the equation is not defined); and otherwise the denominators of
# the solutions found (log(2)/a for exp(a*x) = 2). A case that sets a coefficient to zero
# is solved again with that value substituted.

# the factors of c's numerator that involve parameters but none of the unknowns, whose
# vanishing makes a case (each up to a constant factor)
# symbols that are not parameters: the variables of unknowns that are function calls
# (x for u(x): implicit differentiation divides by x without a case x = 0)
const _NOT_PARAMS = ScopedValue{Vector{Sym}}(Sym[])

function _param_factors(c::Sym, unknowns)
    out = Sym[]
    _hassymbol(c) || return out
    for part in (numer_denom(c)[1],)
        _hassymbol(part) || continue
        f = try factor(part) catch err; err isa ArgumentError || rethrow(); part end
        bs = f.kind == MUL ? [b for (b, p) in zip(f.args, f.exps) if p.kind == NUMBER && p.num > N0] :
             f.kind == POW && f.args[2].kind == NUMBER && f.args[2].num > N0 ? [f.args[1]] : [f]
        for b in bs
            _hassymbol(b) && !any(u -> has(b, u), unknowns) && !any(u -> has(b, u), _NOT_PARAMS[]) || continue
            # |u| vanishes where u does: u's factors (solve(|x| y ~ 0, y) has the case x = 0;
            # SymPy #21943)
            if b.kind == FN && b.name === :abs && length(b.args) == 1
                for q in _param_factors(b.args[1], unknowns)
                    any(o -> (r = cancel(o / q); r.kind == NUMBER), out) || push!(out, q)
                end
                continue
            end
            atoms = Set{Sym}()
            _poly_atoms!(atoms, b)
            # a polynomial in the parameters, its coefficients constants such as √3
            # (a - √3 b; SymPy #24344)
            all(a -> _isnamed(a) || !_hassymbol(a), atoms) || continue
            bc = _content_free(b)
            any(o -> (q = cancel(o / bc); q.kind == NUMBER), out) || push!(out, bc)
        end
    end
    out
end

# b without its numeric content and sign (2a^2 + 2b^2 and -a^2 - b^2 as a^2 + b^2)
function _content_free(b::Sym)
    b.kind == ADD && isexact(b.num) && all(isexact, b.coefs) || return b
    g = gcd(Rational{BigInt}[Rational{BigInt}(_numerator(c), _denominator(c)) for c in (iszero(b.num) ? b.coefs : [b.coefs; b.num])])
    b.coefs[1] < N0 && (g = -g)                   # the first term positive
    iszero(g) || isone(g) ? b : expand(b / Sym(SymNumber(g)))
end

# nothing when every factor of every expression in D is nonzero in this case; else the
# substitutions that make the first vanishing one zero: p => r for a factor linear in a
# parameter p (the assumptions substitute a = 0 or a = b themselves; this covers
# a*b = 1), one for each root otherwise (a^2 + b^2 = 0: a = ±i b)
function _degenerate_subst(D, B::Assumptions, unknowns)
    # the smallest factor first, solved for the parameter that gives the smallest value:
    # a large one substituted makes the system's coefficients large (a circuit's
    # determinant solved for one of its 13 parameters took hours; SymPy #24135)
    fs = Sym[]
    # (each expression factored once: the unknowns of a linear system share their
    # denominator, det A, and 18 factorizations of it took a second; SymPy #14694)
    gs = Sym[]
    for g in D
        any(o -> _eq(o, g), gs) || push!(gs, g)
    end
    for g in gs, f in _param_factors(g, unknowns)
        any(o -> _eq(o, f), fs) || push!(fs, f)
    end
    sort!(fs; by = f -> (_nodes(f), string(f)))
    for f in fs
        _pnz(f, B) && continue
        ps = _named(f)
        # f ≥ 0 in real parameters (a sum of squares, ζ²ω² + (Ω - ω₁)²): it vanishes where
        # its gradient does too; the real solutions of that system, each a substitution
        # (solved for one parameter, it had complex roots; SymPy #24518)
        sos = _nonneg_zero_set(f, ps, B)
        sos === nothing || return f => sos
        best = nothing
        for p in ps
            P = try Poly{Sym}(expand(f), [p]) catch; continue end
            degree(P, p) == 1 || continue
            c1, c0 = coeff(f, p, 1), coeff(f, p, 0)
            all(h -> _pnz(h, B), _param_factors(c1, unknowns)) || continue
            v = cancel(-c0 / c1)
            (best === nothing || (_nodes(v), string(p)) < (_nodes(best[2]), string(best[1]))) && (best = (p, v))
        end
        best === nothing || return f => [best[1] => best[2]]
        rs = isempty(ps) ? Sym[] : (try _solve_generic(f ~ 0, ps[1]) catch err; err isa ArgumentError || rethrow(); Sym[] end)
        # roots with large radicals of the other parameters: substituted, every equation
        # was cancelled over them (minutes for 11 parameters; SymPy #21694). The case is
        # left unsupported rather than computed.
        any(r -> _nodes(r) > 60 && _has_radical_of_symbols(r), rs) &&
            throw(ArgumentError("solve: the case $f = 0 is not supported (its solutions for $(ps[1]) are large radicals)"))
        # (√(-w²) as i w: the two roots ±i w, with no radical of a parameter for the
        # system to carry; a² + b² = 0 in a circle and a line, SymPy #23889)
        isempty(rs) || return f => [ps[1] => _imag_square_root(r) for r in rs]
        throw(ArgumentError("solve: the case $f = 0 is not supported"))
    end
    nothing
end

function _nonneg_zero_set(f::Sym, ps::Vector{Sym}, B::Assumptions)
    length(ps) >= 2 || return nothing
    all(p -> _isreal(p, B) === true, ps) || return nothing
    _ispoly_in(f, ps[1]) || return nothing
    all(p -> (P = try Poly{Sym}(expand(f), [p]) catch; nothing end; P !== nothing && degree(P, p) >= 2), ps) || return nothing
    (_nonneg(f, B) || _nonneg_quadratic(expand(f), ps, B, 2)) || return nothing
    eqs = Relation[Relation(:eq, f, ZERO); [Relation(:eq, diff(f, p), ZERO) for p in ps]]
    sols = try _solve_generic(eqs, ps) catch err; err isa ArgumentError || rethrow(); return nothing end
    out = Dict{Sym,Sym}[]
    for s in sols
        d = Dict{Sym,Sym}(p => v for (p, v) in s if !_eq(p, v))
        (isempty(d) || any(v -> has(v, IM), values(d))) && continue
        push!(out, d)
    end
    isempty(out) ? nothing : out
end

# a c p² + b p + c₀ ≥ 0 for real p when a > 0 and 4a c₀ - b² ≥ 0 (decided, or in turn
# such a quadratic in another parameter, to depth d)
function _nonneg_quadratic(f::Sym, ps::Vector{Sym}, B::Assumptions, d::Int)
    _nonneg(f, B) && return true
    d == 0 && return false
    for p in ps
        P = try Poly{Sym}(f, [p]) catch; continue end
        degree(P, p) == 2 || continue
        a, b, c = coeff(f, p, 2), coeff(f, p, 1), coeff(f, p, 0)
        _ispos(a, B) || continue
        _nonneg_quadratic(expand(4a * c - b^2), [q for q in ps if !_eq(q, p)], B, d - 1) && return true
    end
    false
end

# the answers under each alternative substitution for f = 0: one, or all of them when
# they are all empty (none has solutions); different answers depend on which root holds
function _alternatives(run, (f, ps))
    rs = try
        [run(p) for p in ps]
    catch err
        (err isa ArgumentError || _isdivzero(err)) && length(ps) > 1 || rethrow()
        text = "solve: the case $f = 0 is not supported ($(sprint(showerror, err)))"
        # (its reason holds for the whole equation, except that an identity in the case is
        # not one of the equation)
        why = _reason(err)
        throw(why === nothing || why === :identity ? ArgumentError(text) : _error_for(why, text))
    end
    length(rs) == 1 && return rs[1]
    all(r -> r isa AbstractVector && isempty(r), rs) && return rs[1]
    # the same answer under every alternative (the components ζ = 0 and ω = 0 of a sum of
    # squares ζ²ω² + (Ω - ω₁)²; SymPy #24518)
    all(r -> _same_result(r, rs[1]), rs) && return rs[1]
    # different answers for different roots (r² + rσ + σ² = 0 at r = σ(-1 ± i√3)/2): a
    # case for each, its condition the root
    conds = [p isa Pair ? Any[Relation(:eq, p.first, p.second)] :
             p isa AbstractDict ? Any[Relation(:eq, k, v) for (k, v) in p] : nothing for p in ps]
    any(isnothing, conds) && throw(ArgumentError("solve: the case $f = 0 is not supported"))
    Cases{Any}([c => r for (c, r) in zip(conds, rs)])
end

# the roots at which e stays defined in this case: an expression that must not vanish
# (a denominator, cos for tan) may vanish at a root for some parameter values
# (sin(x)/(cos(x) - a) at x = 0 when a = 1); each polynomial factor of its value there
# is decided, and a root where one vanishes is dropped
function _defined_roots(rs::AbstractVector, e::Sym, x::Sym, B::Assumptions)
    zs = unique(_zero_sets!(Sym[], e, x))
    (isempty(zs) || isempty(rs)) && return rs
    filter(rs) do r
        _hassymbol(r) || any(z -> any(u -> !_eq(u, x), _named(z)), zs) || return true
        for z in zs
            v = try subs(z, x => r) catch err; _isdivzero(err) && return false; rethrow() end
            _hassymbol(v) || continue
            # through a cubic's radicals: no polynomial factors in the parameters to decide
            # (and cancel over them took minutes; SymPy #25920)
            _has_high_root(v) && continue
            # with a radical of the parameters (a + x at x = 1 - √(2a + 1)): its zeros in a
            # parameter, each a case (a = 0, where that root is the pole; SymPy #19722)
            if _has_radical_of_symbols(v)
                ps = _named(v)
                if length(ps) == 1
                    p = only(ps)
                    ρs = try _solve_generic(v ~ 0, p) catch err; err isa ArgumentError || rethrow(); nothing end
                    if ρs isa AbstractVector
                        for ρ in ρs
                            (_hassymbol(ρ) || _isreal_const(ρ) === true) || continue
                            w = try simplify(subs(v, p => ρ)) catch err; _isdivzero(err) || rethrow(); continue end
                            iszero(w) || continue
                            # (p ≠ ρ by default, generic parameters: a case only when assumed;
                            # the roots of (a/x)¹² - 2(a/x)⁶ had a case a = 0, round 18)
                            _pnz(expand(p - ρ), B) || return false
                        end
                        continue
                    end
                end
            end
            all(f -> _pnz(f, B), _param_factors(cancel(v), (x,))) || return false
        end
        true
    end
end

# |u| with u real (x real): the equation solved with |u| = u, keeping the roots where
# u ≥ 0, and with |u| = -u, keeping those where u ≤ 0 (|2x + 1| = x + 4; SymPy #28742)
function _solve_abs_split(e::Relation, x::Sym, B::Assumptions)
    _ismarkedreal(B, x) || return nothing
    g = e.lhs - e.rhs
    ar = Ref{Union{Nothing,Sym}}(nothing)
    _replace_walk(g) do t
        ar[] === nothing && t.kind == FN && t.name === :abs && length(t.args) == 1 && has(t.args[1], x) &&
            _isreal(t.args[1], B) === true && (ar[] = t)
        nothing
    end
    a = ar[]
    a === nothing && return nothing
    # a lone |u| = r is inverted directly (r ≥ 0 by cases)
    (_eq(e.lhs, a) && !has(e.rhs, x)) || (_eq(e.rhs, a) && !has(e.lhs, x)) && return nothing
    u = a.args[1]
    out = Sym[]
    sets = SymSet[]
    for (w, op) in ((u, :ge), (-u, :le))
        eb = Relation(:eq, subs(e.lhs, a => w), subs(e.rhs, a => w))
        rs = try
            _solve_case(eb, x, B)
        catch err
            # the branch an identity: every x of its sign (|x| = -x for x ≤ 0), less the
            # points where the equation is not defined (|x|/x = 1: x > 0), not every x
            # (SymPy #22259)
            _reason(err) === :identity || rethrow()
            S = _identity_branch_set(e, Relation(op, u, ZERO), x)
            S === nothing && rethrow()
            push!(sets, S)
            continue
        end
        rs isa AbstractVector || return nothing
        for r in rs
            _decide(Relation(op, expand(subs(u, x => r)), ZERO), B) || continue
            # not where the equation is undefined: |x|/x = 1 at x = 0 (SymPy #17438)
            _defined_at(g, x, r) || continue
            any(o -> iszero(expand(o - r)), out) || push!(out, r)
        end
    end
    isempty(sets) && return _sort_roots!(out)
    all(r -> !_hassymbol(r) && _isreal_const(r) === true, out) || return nothing
    S = reduce(union, sets)
    isempty(out) || (S = union(S, SymSet([SymInterval(r, r, true, true) for r in _sort_roots!(out)])))
    SymSet(S.intervals, x)
end

# where the condition holds, less the points where eq is not defined; nothing when the
# condition's set is not found
function _identity_branch_set(eq::Relation, cond::Relation, x::Sym)
    S = try _solve_inequality(cond, x) catch err; err isa ArgumentError || rethrow(); return nothing end
    S isa SymSet || return nothing
    bad = Sym[]
    for z in unique(_zero_sets!(Sym[], eq.lhs - eq.rhs, x))
        rs = try _solve_eq(z ~ 0, x) catch err; err isa ArgumentError || rethrow(); return nothing end
        rs isa AbstractVector || return nothing
        append!(bad, [r for r in rs if !_hassymbol(r) && _isreal_const(r) === true])
    end
    isempty(bad) && return S
    setdiff(S, SymSet([SymInterval(r, r, true, true) for r in unique(bad)]))
end

# Σ cᵢ uᵢ^(2kᵢ) = 0 with cᵢ > 0 and the uᵢ real (x real): every uᵢ = 0. The roots of one
# that can be solved, kept where the others vanish too ((x - 5)² + (sin x - sin 5)² = 0
# is x = 5; SymPy #24207). nothing when e is not such a sum.
function _solve_sum_of_squares(e::Relation, x::Sym, B::Assumptions)
    _ismarkedreal(B, x) || return nothing
    g = e.lhs - e.rhs
    g.kind == ADD && iszero(g.num) && length(g.args) >= 2 || return nothing
    us = Sym[]
    for (c, t) in zip(g.coefs, g.args)
        c > N0 || return nothing
        (t.kind == POW && t.args[2].kind == NUMBER && _isint(t.args[2].num) && iseven(_toint(t.args[2].num)) &&
         t.args[2].num > N0) || return nothing
        u = t.args[1]
        has(u, x) && _isreal(u, B) === true || return nothing
        push!(us, u)
    end
    # the most solvable first: polynomials, then the rest
    sort!(us; by = u -> (_ispoly_in(u, x) ? 0 : 1, _nodes(u)))
    for (i, u) in enumerate(us)
        rs = try _solve_case(Relation(:eq, u, ZERO), x, B) catch err; err isa ArgumentError || rethrow(); continue end
        rs isa AbstractVector || continue
        return [r for r in rs if all(j -> j == i || _vanishes(subs(us[j], x => r)), eachindex(us))]
    end
    nothing
end

# the one atom of n (a function call, power) that involves x, when there is one
function _single_x_atom(n::Sym, x::Sym)
    atoms = Set{Sym}()
    _poly_atoms!(atoms, n)
    bad = [a for a in atoms if has(a, x)]
    length(bad) == 1 && !_eq(bad[1], x) ? bad[1] : nothing
end

function _solve_case(e::Relation, x::Sym, B::Assumptions)
    # c uⁿ + r = 0 with u linear in x and r free of x: through w = u, exactly ((1 + x)^30
    # = 3/2 was expanded and solved numerically; SymPy #15296)
    pw = _linear_base_power(e, x)
    if pw !== nothing
        u, n, cf, r = pw
        W = Sym(Symbol("_lin_base_w"))
        ws = _solve_case(Relation(:eq, cf * W^n + r, ZERO), W, B)
        if ws isa AbstractVector
            a1 = coeff(u, x, 1); a0 = expand(u - a1 * x)
            return _sort_roots!(Sym[expand((w - a0) / a1) for w in ws])
        end
    end
    fs = _power_factors_zero(e, x)
    if fs !== nothing
        out = Sym[]
        for b in fs
            rs = _solve_case(Relation(:eq, b, ZERO), x, B)
            rs isa AbstractVector || return _solve_case_full(e, x, B)
            for r in rs
                any(o -> iszero(expand(o - r)), out) || push!(out, r)
            end
        end
        return _sort_roots!(out)
    end
    _solve_case_full(e, x, B)
end

# (u, n, c, r) when e is c uⁿ + r = 0, u = a x + b (a ≠ 0, not just x), n ≥ 2 an integer,
# c and r free of x; nothing otherwise
function _linear_base_power(e::Relation, x::Sym)
    e.op === :eq || return nothing
    g = e.lhs - e.rhs
    terms = g.kind == ADD ? [(Sym(c) * t) for (c, t) in zip(g.coefs, g.args)] : [g]
    r = g.kind == ADD ? Sym(g.num) : ZERO
    hit = nothing
    for t in terms
        has(t, x) || (r += t; continue)
        hit === nothing || return nothing
        hit = t
    end
    hit === nothing && return nothing
    cf, p = hit.kind == MUL ? (Sym(hit.num), hit / Sym(hit.num)) : (ONE, hit)
    if p.kind == MUL && length(p.args) == 1
        p = p.args[1]^p.exps[1]
    end
    p.kind == POW || return nothing
    u, n = p.args
    (n.kind == NUMBER && _isint(n.num) && n.num >= SymNumber(2)) || return nothing
    _isnamed(u) && return nothing
    (_ispoly_in(u, x) && degree(Poly{Sym}(u, [x]), x) == 1) || return nothing
    has(coeff(u, x, 1), x) && return nothing
    (u, _toint(n.num), cf, r)
end

# b₁^k₁ ⋯ bₘ^kₘ = 0 with the kᵢ positive integers and the bᵢ polynomials in x: the bases'
# roots, without expanding the powers ((x + 2)^10000 = 0 took minutes; SymPy #17867);
# nothing otherwise
function _power_factors_zero(e::Relation, x::Sym)
    e.op === :eq && iszero(e.rhs) || return nothing
    g = e.lhs
    pairs = g.kind == POW ? [(g.args[1], g.args[2])] : g.kind == MUL ? collect(zip(g.args, g.exps)) : return nothing
    any(((b, k),) -> k.kind == NUMBER && _isint(k.num) && k.num > SymNumber(1), pairs) || return nothing
    bs = Sym[]
    deg = 0
    for (b, k) in pairs
        (k.kind == NUMBER && _isint(k.num) && k.num > N0) || return nothing
        has(b, x) || continue
        _ispoly_in(b, x) || return nothing
        push!(bs, b)
        deg += degree(Poly{Sym}(b, [x]), x) * _toint(k.num)
    end
    # (only where the expansion is large: small ones keep the usual path and its order)
    isempty(bs) || deg <= 64 ? nothing : bs
end

function _solve_case_full(e::Relation, x::Sym, B::Assumptions)
    if _has_fn(e.lhs - e.rhs, (:abs,))
        r = _solve_abs_split(e, x, B)
        r === nothing || return r
    end
    r = _solve_sum_of_squares(e, x, B)
    r === nothing || return r
    n, d = numer_denom(cancel(e.lhs - e.rhs))
    # zeros at poles of tan, cot, sec, csc in a denominator: in sin and cos (SymPy #12527)
    _has_recip_trig(d, x) && return _solve_case_full(Relation(:eq, _recip_trig_sincos(e.lhs - e.rhs, x), ZERO), x, B)
    for f in _param_factors(d, (x,))
        _pnz(f, B) || return Sym[]
    end
    reduced = false
    if has(n, x) && _ispoly_in(n, x)
        while has(n, x)
            k = degree(Poly{Sym}(n, [x]), x)
            lc = coeff(n, x, k)
            all(f -> _pnz(f, B), _param_factors(lc, (x,))) && break
            n = expand(n - lc * x^k)              # lc vanishes in this case
            reduced = true
        end
    elseif has(n, x)
        # a polynomial in one function g of x (c cos(x) + c): its leading coefficients in g
        # likewise (c = 0: every x)
        g = _single_x_atom(n, x)
        if g !== nothing
            u = Sym(Symbol("_g", objectid(g)))
            m = expand(subs(n, g => u))
            if !has(m, x) && _ispoly_in(m, u)
                m0 = m
                while has(m, u)
                    k = degree(Poly{Sym}(m, [u]), u)
                    lc = coeff(m, u, k)
                    all(f -> _pnz(f, B), _param_factors(lc, (x, u))) && break
                    m = expand(m - lc * u^k)
                end
                if !has(m, u)
                    iszero(m) && throw(_identity_error(x, e))
                    all(f -> _pnz(f, B), _param_factors(m, (x, u))) && return Sym[]
                    throw(_identity_error(x, e))
                end
                _eq(m, m0) || (n = subs(m, u => g); reduced = true)
            end
        end
    end
    if !has(n, x)
        iszero(n) && throw(_identity_error(x, e))
        all(f -> _pnz(f, B), _param_factors(n, (x,))) && return Sym[]
        throw(_identity_error(x, e))
    end
    rs = reduced ? _in_domain(_in_domain(_solve_eq(n ~ 0, x), e.lhs, x), e.rhs, x) : _solve_eq(e, x)
    rs isa AbstractVector || return rs            # an inequality's set
    rs = _defined_roots(rs, e.lhs - e.rhs, x, B)
    reduced && return rs
    ps = _degenerate_subst([numer_denom(r)[2] for r in rs], B, (x,))
    ps === nothing && return rs
    _alternatives(ps) do p
        _solve_case(Relation(:eq, subs(e.lhs, p), subs(e.rhs, p)), x, B)
    end
end

# for a real x, float roots whose imaginary part is tiny beside their size (a multiple
# root split by rounding: 264 ± 6e-6im) are taken as real, with a warning
function _real_if_tiny(rs, x::Sym, A::Assumptions)
    rs isa Vector{Sym} || return rs
    get(A.dom, x, _CR) <= _RR || haskey(A.sets, x) || return rs
    out = Sym[]
    for r in rs
        w = (_hassymbol(r) || _isexactex(r)) ? nothing : try _evalc(r) catch; nothing end
        if w isa Complex && !iszero(imag(w)) && abs(imag(w)) <= cbrt(eps()) * abs(w)
            any(o -> !_hassymbol(o) && isapprox(N(o), real(w); rtol = cbrt(eps())), out) && continue
            @warn "solve: the root $r is taken as real ($(real(w))); its imaginary part is presumed rounding error"
            r = Sym(real(w))
        end
        push!(out, r)
    end
    out
end

# may x take the value r?
function _allowed(r::Sym, x::Sym, A::Assumptions)
    S = get(A.sets, x, nothing)
    dom = get(A.dom, x, _CR)
    # (a set implies real values)
    (dom < _RR || (dom == _RR && S === nothing)) && !_decide(Membership(r, NumberSet(dom), false), A) && return false
    no = get(A.notin, x, Int8(0))
    no > 0 && !_decide(Membership(r, NumberSet(no), true), A) && return false
    S === nothing || _inset(r, S, A) || return false
    # (r - v in the parameters alone is nonzero by default, decided 2026-11-14: the root a of
    # an equation with x ≠ 0 was split on a = 0; round-18 review)
    for v in get(A.excluded, x, Sym[])
        _pnz(expand(r - v), A) || return false
    end
    for c in A.lin                                # relations of x with other symbols
        any(t -> has(t, x), keys(c.a)) || continue
        val = expand(_add_many(Sym(a) * subs(t, x => r) for (t, a) in c.a) + c.k)
        _decide(Relation(c.strict ? :gt : :ge, val, ZERO), A) || return false
    end
    for d in A.nonzero
        has(d, x) || continue
        _pnz(expand(subs(d, x => r)), A) || return false
    end
    true
end

_inset(r::Sym, S::SymSet, A::Assumptions) = any(S.intervals) do I
    (I.lo === nothing || _decide(Relation(I.lclosed ? :ge : :gt, r, I.lo), A)) &&
        (I.hi === nothing || _decide(Relation(I.rclosed ? :le : :lt, r, I.hi), A))
end

# an inequality: its set within x's; parameters given values by equalities substituted
function _solve_ineq_assumed(r::Relation, x::Sym, A::Assumptions)
    get(A.dom, x, _CR) <= _QR && throw(ArgumentError("solve: inequalities in an integer or rational unknown are not supported"))
    sub = [k => w for (k, w) in A.subst if !_eq(k, x)]
    r = isempty(sub) ? r : Relation(r.op, subs(r.lhs, sub...), subs(r.rhs, sub...))
    T = get(A.sets, x, nothing)
    if _ineq_params(r, x)
        T === nothing || throw(ArgumentError("solve: inequalities with parameters and assumptions about $x are not supported yet"))
        return _solve_inequality_params(r, x, A)
    end
    S = _solve_eq(r, x)
    T === nothing ? S : SymSet((S ∩ T).intervals, x)
end

## inequalities with parameters

_ineq_params(r::Relation, x::Sym) = (e = r.lhs - r.rhs;
    any(s -> !_eq(s, x), free_symbols(e)) || any(s -> !_eq(s, x), free_parameters(e)))

# An inequality in x with parameters, rational in x: by cases on the facts about the
# parameters that decide it, which are the realness of its roots and poles in x, their
# order, and the sign of lhs - rhs between them (a x > 1: a > 0 => (1/a, ∞), a < 0 =>
# (-∞, 1/a); x² < a: a ≤ 0 => ∅, a > 0 => (-√a, √a)). The parameters are real, as an
# order needs, and generic, as for equations: a leading coefficient in x is nonzero
# unless the assumptions make it zero (a x > 1 has no case a = 0).
function _solve_inequality_params(r::Relation, x::Sym, A::Assumptions)
    e = cancel(r.lhs - r.rhs)
    ps = Sym[s for s in union(free_symbols(e), free_parameters(e)) if !_eq(s, x)]
    B = A
    for p in ps
        _isreal(p, B) === true || (B = _with_fact(B, p ∈ ℝ))
    end
    n, d = numer_denom(e)
    for q in (n, d)
        has(q, x) && !_ispolyin(q, [x]) &&
            throw(ArgumentError("solve: inequalities with parameters are supported for rational functions of $x only, not $r"))
    end
    # generic: each leading coefficient nonzero, or the term dropped when it is zero
    # (B in a Ref: a reassigned capture is boxed)
    Bl = Ref{Assumptions}(B)
    function lead(q)
        has(q, x) || return q
        while has(q, x)
            P = Poly{Sym}(expand(q), [x])
            k = degree(P, x)
            c = coeff(q, x, k)
            _hassymbol(c) || return q
            z = _holds(Relation(:eq, c, ZERO), Bl[])
            z === true || (Bl[] = _with_fact(Bl[], Relation(:ne, c, ZERO)); return q)
            q = expand(q - c * x^k)
        end
        q
    end
    nl, dl = lead(expand(n)), lead(expand(d))
    S = _by_cases(C -> _ineq_params_case(r.op, nl, dl, x, C), Bl[])
    # (a fact decided twice, by the realness of a root and by its equality to another, is
    # listed once)
    S isa Cases ? typeof(S)([unique(c) => v for (c, v) in S.cases]) : S
end

# the radicands of even roots in e that involve symbols
function _even_radicands!(out, e::Sym)
    if e.kind == POW || e.kind == MUL
        bs, ps = e.kind == MUL ? (e.args, e.exps) : (e.args[1:1], e.args[2:2])
        for (b, p) in zip(bs, ps)
            p.kind == NUMBER && isexact(p.num) && iseven(_denominator(p.num)) && _hassymbol(b) && push!(out, b)
        end
    end
    foreach(a -> _even_radicands!(out, a), e.args)
    out
end

# a root in x, real for the case's parameter values: its even roots' radicands ≥ 0. Odd
# roots of expressions in the parameters are refused: the principal a^(1/3) is not the
# real cube root for a < 0, and its conjugates (-1)^(2/3) a^(1/3) are not real
function _param_root_real(ρ::Sym, B::Assumptions)
    v = _isreal(ρ, B)
    v === nothing || return v
    _has_node(ρ, t -> (t.kind == POW && t.args[2].kind == NUMBER && !_isint(t.args[2].num) &&
                       isodd(_denominator(t.args[2].num)) && _hassymbol(t.args[1])) ||
                      (t.kind == MUL && any(((b, p),) -> p.kind == NUMBER && !_isint(p.num) &&
                       isodd(_denominator(p.num)) && _hassymbol(b), zip(t.args, t.exps)))) &&
        throw(ArgumentError("solve: inequalities with parameters whose roots in x are odd roots ($ρ) are not supported yet"))
    all(R -> _decide(Relation(:ge, R, ZERO), B), unique(_even_radicands!(Sym[], ρ)))
end

function _ineq_params_case(op::Symbol, n::Sym, d::Sym, x::Sym, B::Assumptions)
    # the real roots of q with their multiplicities, by q's squarefree factors in x
    function roots(q)
        has(q, x) || return Tuple{Sym,Int}[]
        f = factor_squarefree(q)
        fs = f.kind == MUL ? collect(zip(f.args, f.exps)) : f.kind == POW ? [(f.args[1], f.args[2])] : [(f, ONE)]
        rs = Tuple{Sym,Int}[]
        for (g, k) in fs
            has(g, x) || continue
            (k.kind == NUMBER && _isint(k.num)) || throw(ArgumentError("solve: cannot find the multiplicities of the roots of $q in $x"))
            for ρ in _solve_eq(g ~ 0, x)
                _param_root_real(ρ, B) && push!(rs, (ρ, Int(_numerator(k.num))))
            end
        end
        rs
    end
    # the breakpoints, distinct and in order: point, multiplicity as a zero of n, of d
    # (two roots equal when c√u = 0, decided as u = 0, √u then 0 in the endpoints:
    # x² + ax + 1 has one double root -a/2 for a² = 4)
    zr = Sym[]
    function same(p, q)
        c = cancel(p - q)
        u = c.kind == POW && c.args[2] == HALF ? c.args[1] :
            c.kind == MUL && length(c.args) == 1 && c.exps[1] == HALF ? c.args[1] : nothing
        u === nothing && return _decide(Relation(:eq, c, ZERO), B)
        _decide(Relation(:gt, u, ZERO), B) && return false     # (u's sign as the radicand's)
        z = _decide(Relation(:eq, u, ZERO), B)
        z && push!(zr, u)
        z
    end
    pts = Tuple{Sym,Int,Int}[]
    for (ρ, kn, kd) in [[(z, k, 0) for (z, k) in roots(n)]; [(p, 0, k) for (p, k) in roots(d)]]
        j = findfirst(q -> same(q[1], ρ), pts)
        if j === nothing
            push!(pts, (ρ, kn, kd))
        else
            q = pts[j]
            pts[j] = (q[1], q[2] + kn, q[3] + kd)
        end
    end
    lt(p, q) = _decide(Relation(:lt, cancel(p[1] - q[1]), ZERO), B)
    for i in 2:length(pts)                         # (insertion sort: few points)
        j = i
        while j > 1 && lt(pts[j], pts[j - 1])
            pts[j], pts[j - 1] = pts[j - 1], pts[j]
            j -= 1
        end
    end
    # the sign right of every point, from the leading coefficients; to the left of a
    # point it flips when the point's multiplicity (zero less pole) is odd
    lc(q) = has(q, x) ? coeff(q, x, degree(Poly{Sym}(q, [x]), x)) : q
    m = length(pts)
    pos = Vector{Bool}(undef, m + 1)
    pos[m + 1] = _decide(Relation(:gt, cancel(lc(n) * lc(d)), ZERO), B)
    for i in m:-1:1
        pos[i] = isodd(pts[i][2] + pts[i][3]) ? !pos[i + 1] : pos[i + 1]
    end
    open_in = [op in (:gt, :ge) ? p : !p for p in pos]
    # a zero (not a pole) is in when the relation is not strict
    pt_in = [p[3] == 0 && op in (:le, :ge) for p in pts]
    # the case's equalities in the endpoints (a = 0: {0}, not {-√a})
    sub = [collect(B.subst); [sqrt(u) => ZERO for u in zr]]
    pv(p) = isempty(sub) ? p : expand(subs(p, sub...))
    # pieces (-∞, p1), {p1}, (p1, p2), …, {pm}, (pm, ∞) merged
    out = SymInterval[]
    lo, lclosed, building = nothing, false, false
    for i in 1:(m + 1)
        if open_in[i] && !building
            lo = i == 1 ? nothing : pv(pts[i - 1][1])
            lclosed = i > 1 && pt_in[i - 1]
            building = true
        end
        i == m + 1 && break
        p = pv(pts[i][1])
        if building
            pt_in[i] && open_in[i + 1] && continue
            push!(out, SymInterval(lo, p, lclosed, pt_in[i]))
            building = false
        elseif pt_in[i] && !open_in[i + 1]
            push!(out, SymInterval(p, p, true, true))
        end
    end
    building && push!(out, SymInterval(lo, nothing, lclosed, false))
    SymSet(out, x)
end

# r with each √(-u), u the square of a polynomial w, as i w (a root's sign is its pair's)
_imag_square_root(r::Sym) = _replace_walk(r) do t
    (t.kind == POW && t.args[2].kind == NUMBER && t.args[2].num == SymNumber(1 // 2) && _hassymbol(t.args[1])) || return nothing
    # (small radicands only: factoring a quadratic formula's discriminant in 11 parameters
    # took minutes; SymPy #21694)
    _nodes(t.args[1]) <= 40 || return nothing
    w = try _square_root(expand(-t.args[1])) catch; nothing end
    w === nothing ? nothing : IM * w
end

_has_radical_of_symbols(e::Sym) = (e.kind == POW && e.args[2].kind == NUMBER && !_isint(e.args[2].num) && _hassymbol(e.args[1])) ||
    (e.kind == MUL && any(((b, p),) -> p.kind == NUMBER && !_isint(p.num) && _hassymbol(b), zip(e.args, e.exps))) ||
    any(_has_radical_of_symbols, e.args)

# solve for a combination of relations in x: the sets of its parts intersected (&) or
# joined (|), equations' real roots as points ((x ≧ 0) & (x ≦ 1) is [0, 1]; it reached
# CommonSolve's init and a MethodError; SymPy #20080)
function solve(f::Union{FactAnd,FactOr}, x::Sym; assume = nothing)
    _isnamed(x) || throw(ArgumentError("solve: $x is not a symbol"))
    function set_of(g)
        g isa Union{FactAnd,FactOr} && return solve(g, x; assume)
        g isa Relation || throw(ArgumentError("solve: $g is not a relation in $x"))
        r = solve(g, x; assume)
        r isa SymSet && return r
        r isa AbstractVector || throw(ArgumentError("solve: the solutions of $g are by cases; solve its parts apart"))
        rs = _real_roots(r)
        length(rs) == length(r) || throw(ArgumentError("solve: $g has complex solutions; a combination of relations is solved over the reals"))
        SymSet(_set_from(rs, (v, atpoint) -> atpoint).intervals, x)
    end
    sets = [set_of(g) for g in f.facts]
    S = reduce(f isa FactAnd ? intersect : union, sets)
    SymSet(S.intervals, x)
end

# one antiderivative from cases on the parameters alone (see _integrate): the smallest
function _cases_one_antider(r::Cases, x::Sym)
    isempty(r.cases) && return nothing
    for (conds, v) in r.cases
        v isa Sym || return nothing
        all(c -> c isa Relation && !(x in free_symbols(c)), conds) || return nothing
    end
    argmin(_nodes, Sym[c.second for c in r.cases])
end
