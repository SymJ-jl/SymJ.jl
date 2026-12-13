# Linear systems: Gauss–Jordan elimination over an exact field, SymNumber for numeric
# coefficients and RatFun (rational functions in the other symbols and parameters)
# otherwise; RatFun's canonical form makes the pivot zero tests exact. With parameters
# the result is the generic solution (pivots such as `a` assumed nonzero), split by
# cases on those pivots by `solve`.

"""
    solve(eqs::AbstractVector{<:Relation}, vars)

Solve a system of equations (written with `~`) for the variables `vars`. The result is a
vector of solutions, each an `OrderedDict` (an `AbstractDict` from OrderedCollections.jl)
with every one of `vars` as a key, listed in the order of `vars`; an inconsistent system
gives an empty vector. Both arguments must be vectors (or tuples): one equation in one
unknown is `solve(eq, x)`, which gives a vector of values instead.

- **Linear systems** are solved by Gauss–Jordan elimination. An underdetermined system
  has one solution, with the pivot variables given in terms of the free ones, which map
  to themselves.
- **Polynomial (and rational) systems** are solved through a lex Gröbner basis
  ([`SymJ.groebner`](@ref)), which is triangular, by back-substitution. The values are exact
  where the equations in one variable along the way can be solved exactly, numeric
  otherwise. With infinitely many solutions, the variables left free map to
  themselves.

Coefficients may involve parameters, which take generic values: an expression in them
alone (a pivot of the elimination, a coefficient of the Gröbner basis, a denominator of
a solution) is taken to be nonzero unless the assumptions make it zero, as in `solve`
for one equation. `assume` for a system states facts about parameters and unknowns: `x ∈ ℝ` makes
`abs(x)`, `real(x)` real-valued (and keeps only real solutions), `x ≫ 0` keeps the
solutions with `x > 0`; without it the unknowns are complex.

```julia
solve([a*x + y ~ 1, x - y ~ 2], [x, y])        # [OrderedDict(x => 3/(a + 1), y => (1 - 2a)/(a + 1))]
solve([a*x + y ~ 1, x - y ~ 2], [x, y]; assume = (a ~ -1,))   # []
```

```julia
solve([x + y ~ 3, x - y ~ 1], [x, y])          # [OrderedDict(x => 2, y => 1)]
solve([x + y + z ~ 1, x - z ~ 0], [x, y, z])    # [OrderedDict(x => z, y => 1 - 2z, z => z)]
solve([x^2 + y^2 ~ 1, x ~ y], [x, y])          # [OrderedDict(x => -√2/2, y => -√2/2), OrderedDict(x => √2/2, y => √2/2)]
solve([x*y ~ 1, x + y ~ 3], [x, y])
```
"""
# equations and ≠: the equations' solutions, those where each ≠ holds (a = 1, b = 2,
# a ≠ b; SymPy #10408); nothing when a ≠ is left undecided
function _solve_ne_after(eqs, vars)
    r = solve(Relation[e for e in eqs if e.op === :eq], vars)
    r isa AbstractVector && !(r isa Cases) || return nothing
    out = similar(r, 0)
    for sol in r
        sol isa AbstractDict || return nothing
        ok = true
        for e in eqs
            e.op === :ne || continue
            d = expand(subs(e.lhs - e.rhs, sol))
            _hassymbol(d) && return nothing
            v = try _decide(Relation(:ne, d, ZERO)) catch err; err isa ArgumentError || rethrow(); return nothing end
            v isa Bool || return nothing
            ok &= v
        end
        ok && push!(out, sol)
    end
    out
end

# The user's solutions, each an OrderedDict with its keys in the order of `vars` (then
# any other keys, sorted): a Dict lists them in hash order. Inside the solvers they stay
# Dicts; only the outermost call converts. Cases are converted case by case.
function _ordered(r, vars)
    r isa Cases && return _map_cases(s -> _ordered(s, vars), r)
    r isa AbstractVector || return r
    vs = Sym[Sym(v) for v in vars]
    [s isa AbstractDict ? _ordered_dict(s, vs) : s for s in r]
end
function _ordered_dict(s::AbstractDict, vs::Vector{Sym})
    ks = collect(keys(s))
    rank(k) = something(findfirst(v -> _eq(v, k), vs), length(vs) + 1)
    sort!(ks; lt = (a, b) -> rank(a) != rank(b) ? rank(a) < rank(b) : _lt(a, b))
    OrderedDict{keytype(s),valtype(s)}(k => s[k] for k in ks)
end

# equations given with Bools among them (simplify can turn a relation into true): true
# dropped, false no solutions (MethodError CommonSolve.init(::Vector{Any}, …); SymPy #11659)
function solve(eqs::AbstractVector, vars::Union{AbstractVector,Tuple}; assume = nothing)
    rels = Relation[]
    for e in eqs
        if e === true
            continue
        elseif e === false
            return Dict{Sym,Sym}[]
        elseif e isa Relation
            push!(rels, e)
        else
            throw(ArgumentError("solve: $e is not an equation (write lhs ~ rhs)"))
        end
    end
    isempty(rels) && throw(ArgumentError("solve: no equations left (every one is true): every value solves them"))
    solve(rels, vars; assume)
end

function solve(eqs::AbstractVector{<:Relation}, vars::Union{AbstractVector,Tuple}; assume = nothing)
    # (the user's solve: exact or an error, as for one equation; _SOLVE_STRICT in solve.jl)
    _SOLVE_STRICT[] === nothing && return _ordered(with(() -> solve(eqs, vars; assume), _SOLVE_STRICT => true), vars)
    # assumptions: about the unknowns, they choose the domain (x ∈ ℝ: abs(x) as ±x, real
    # solutions only) and filter the solutions; about parameters, they decide cases
    if assume !== nothing
        A1 = _assumptions(assume)
        A = A1 === nothing ? Assumptions() : A1
        vs = Sym[Sym(v) for v in vars]
        # one equation with |u| in one unknown: the scalar solve's cases on the parameters
        # (in the system, solutions with parameters hold only on one side of u; SymPy #13306)
        if length(eqs) == 1 && length(vs) == 1 && _isnamed(only(vs)) && only(eqs).op === :eq &&
           _has_fn(only(eqs).lhs - only(eqs).rhs, (:abs,))
            x = only(vs)
            dicts(rs) = rs isa AbstractVector ? Dict{Sym,Sym}[Dict(x => r) for r in rs] : rs
            r = solve(only(eqs), x; assume = A)
            return r isa Cases ? _map_cases(dicts, r) : dicts(r)
        end
        # every unknown real, an equation with i: its real and imaginary parts, each an
        # equation (3x - (2 + i)y + 3i = 0 in reals is x = 2, y = 3; the linear method left x
        # complex; SymPy #6821)
        if all(v -> _isnamed(v) && _isreal(v, A) === true, vs) && any(e -> has(e.lhs - e.rhs, IM), eqs)
            split = Relation[]
            ok = true
            for e in eqs
                d = expand(e.lhs - e.rhs)
                has(d, IM) || (push!(split, e); continue)
                rf = Base.inferencebarrier(_refine)
                re, im = rf(Base.inferencebarrier(real)(d), A), rf(Base.inferencebarrier(imag)(d), A)
                (_has_fn(re, (:real, :imag)) || _has_fn(im, (:real, :imag))) && (ok = false; break)
                iszero(re) || push!(split, Relation(:eq, re, ZERO))
                iszero(im) || push!(split, Relation(:eq, im, ZERO))
            end
            # (solved anew, not eqs reassigned: a variable of two types in this method made
            # Julia 1.14's inference of the package run past 40 minutes)
            ok && !isempty(split) && return solve(split, vars; assume)
        end
        # integer unknowns in a polynomial equation that is not linear: its integer
        # solutions (Diophantine; diophantine.jl)
        # (a family in free unknowns narrowed by their facts first: a1 + b1 = 0 with a1, b1 > 0
        # has none; SymPy #12932, #12546; an integer family bounded by them is its points:
        # x + y = 10 with x, y > 0)
        function keep(sols)
            sols isa AbstractVector || return sols
            out = similar(sols, 0)
            for s in sols
                t = s isa AbstractDict ? _family_narrow(s, vs, A) : s
                ts = t isa AbstractDict ? _int_narrow(t, vs, A) : Any[t]
                for u in ts
                    if u isa _IntFam
                        # a ray: solveset's (collected), not solve's
                        coll = _INT_RAYS[]
                        coll === nothing && throw(ArgumentError(_INT_RAY_MSG))
                        push!(coll, u)
                    else
                        u === nothing || (u isa AbstractDict && !_system_sol_ok(u, vs, A)) || push!(out, u)
                    end
                end
            end
            out
        end
        if all(v -> _isnamed(v) && get(A.dom, v, _CR) <= _ZR, vs) && !_islinear(eqs, vs)
            # (Pell families recorded for keep to narrow)
            rz, reg = with(_PELL_REG => _PellFam[]) do
                _diophantine(eqs, vs, A), _PELL_REG[]
            end
            rz === nothing || return with(() -> keep(rz), _PELL_REG => reg)
        end
        r = with(() -> solve(eqs, vars), _SYSTEM_ASSUME => A)
        keepz(sols) = _dio_check_families(keep(sols), vs, A)
        try
            return r isa Cases ? _map_cases(keepz, r) : keepz(r)
        catch err
            (err isa ArgumentError && startswith(err.msg, _DIO_FAMILY_MSG)) || rethrow()
            # a family not of integers in the free unknown the solver chose (x = √(z - 1)
            # from y = x², z = y + 1): another unknown left free (the solver keeps the last)
            for i in 1:(length(vs) - 1)
                rot = circshift(vs, i)
                r2 = with(() -> solve(eqs, rot), _SYSTEM_ASSUME => A)
                out = try
                    r2 isa Cases ? _map_cases(keepz, r2) : keepz(r2)
                catch err2
                    (err2 isa ArgumentError && startswith(err2.msg, _DIO_FAMILY_MSG)) || rethrow()
                    nothing
                end
                out === nothing || return out
            end
            rethrow()
        end
    end
    uvars = Sym[Sym(v) for v in vars]
    all(_isnamed, uvars) || return with(_NOT_PARAMS => unique!(Sym[s for v in uvars for s in _named(v)])) do   # (typed: see _factsyms)
        _solve_for_calls((es, vs, _) -> solve(es, vs), collect(Relation, eqs), uvars)
    end
    if any(e -> e.op === :ne, eqs) && any(e -> e.op === :eq, eqs) && all(e -> e.op in (:eq, :ne), eqs)
        r = _solve_ne_after(eqs, uvars)
        r === nothing || return r
    end
    all(e -> e.op === :eq, eqs) || return _solve_ineq_system(eqs, uvars)
    r = _solve_float_constants(eqs, uvars)
    r === nothing || return r
    A0 = _SYSTEM_ASSUME[]
    try
        _by_cases(A0 === nothing ? Assumptions() : A0) do B
            _solve_system_case(collect(Relation, eqs), uvars, B)
        end
    catch err
        # floats with symbols: as the rationals they stand for, the solutions' numbers
        # floats again, as for one equation (five floats and a parameter; decided
        # 2026-11-14, floats converted and retried everywhere)
        (err isa ArgumentError && occursin("inexact coefficients", err.msg)) || rethrow()
        all(e -> _isexactex(e.lhs) && _isexactex(e.rhs), eqs) && rethrow()
        es = Relation[Relation(e.op, _exactfloats(e.lhs; short = true), _exactfloats(e.rhs; short = true)) for e in eqs]
        all(e -> _isexactex(e.lhs) && _isexactex(e.rhs), es) || rethrow()
        flv(v) = _hassymbol(v) ? _floatify(v) : (w = N(v); w isa Number ? Sym(w) : v)
        fdicts(ds) = ds isa AbstractVector ? [d isa AbstractDict ? Dict{Sym,Sym}(k => flv(w) for (k, w) in d) : d for d in ds] : ds
        rr = solve(es, uvars)
        rr isa Cases ? _map_cases(fdicts, rr) : fdicts(rr)
    end
end

# a solution against the assumptions about the unknowns: a real one's value real, an integer
# or rational one's such, one in a set within it (numbers only; one with symbols kept)
function _system_sol_ok(s::AbstractDict, vars::Vector{Sym}, A)
    for v in vars
        w = get(s, v, v)
        (_eq(w, v) || _hassymbol(w)) && continue
        # an integer or rational unknown (x ∈ ℤ: x + y = 1, x - y = 0 has no solution;
        # SymPy #14170)
        dom = get(A.dom, v, _CR)
        dom <= _ZR && _isinteger(w, Assumptions()) === false && return false
        dom <= _QR && _isrational(w, Assumptions()) === false && return false
        z = try _evalc(w) catch; continue end
        if _isreal(v, A) === true
            abs(imag(z)) > 1e-10 * max(1, abs(z)) && return false
        end
        S = get(A.sets, v, nothing)
        if S !== nothing && abs(imag(z)) <= 1e-10 * max(1, abs(z))
            inS = try w in S catch; true end
            inS || return false
        end
    end
    true
end

# a solution family (values in free unknowns t, those mapped to themselves) against the
# facts about the unknowns: nothing when no t satisfies them, the one solution when one t
# does, else the family. Facts used: each unknown's set (a1 > 0), for the values in one t
# alone, and integer unknowns, for values affine in integer t's (2x + 4y = -3 has no
# integer solutions: the values' fractional parts, periodic in the t's, are checked over
# one period). Values with parameters are left as they are.
function _family_narrow(s::AbstractDict, vars::Vector{Sym}, A)
    free = Sym[v for v in vars if _eq(get(s, v, v), v)]
    isempty(free) && return s
    vals = Dict{Sym,Sym}(v => Sym(get(s, v, v)) for v in vars)
    all(w -> _isexactex(w) && all(q -> any(v -> _eq(q, v), vars), _named(w)), values(vals)) || return s
    # sets: the values of each t allowed
    for t in free
        T = get(A.sets, t, nothing)
        T === nothing && continue                  # (t not known real)
        for v in vars
            S = get(A.sets, v, nothing)
            (S === nothing || _eq(v, t)) && continue
            w = vals[v]
            (has(w, t) && all(u -> _eq(u, t) || !has(w, u), free) && _ispoly_in(w, t)) || continue
            U = try
                reduce(union, (_set_where(w, I, t) for I in S.intervals); init = SymSet(SymInterval[], t))
            catch err
                err isa ArgumentError || rethrow(); nothing
            end
            U === nothing && continue
            T = intersect(T, U)
        end
        isempty(T) && return nothing
        if length(T.intervals) == 1 && (I = only(T.intervals); I.lo !== nothing && I.hi !== nothing && _eq(I.lo, I.hi))
            p = I.lo
            vals = Dict{Sym,Sym}(v => expand(subs(w, t => p)) for (v, w) in vals)
        end
    end
    # integers: some integer t's with every integer unknown's value an integer
    vz = vals  # (a new binding: a reassigned capture is boxed)
    zfree = Sym[t for t in free if any(v -> has(vz[v], t), vars)]
    zv = Sym[v for v in vars if get(A.dom, v, _CR) <= _ZR && _hassymbol(vz[v])]
    if !isempty(zv) && all(t -> get(A.dom, t, _CR) <= _ZR, zfree)
        ok = true
        D = big(1)
        W0 = Rational{BigInt}[]
        Cm = Vector{Rational{BigInt}}[]
        for v in zv
            w = vals[v]
            w0 = subs(w, (t => ZERO for t in zfree)...)
            cs = [subs(w, (u => (_eq(u, t) ? ONE : ZERO) for u in zfree)...) - w0 for t in zfree]
            aff = iszero(expand(w - w0 - sum(c * t for (c, t) in zip(cs, zfree))))
            (aff && all(c -> c.kind == NUMBER && _isrational(c, Assumptions()) === true, [w0; cs])) || (ok = false; break)
            push!(W0, _rat(w0.num))
            push!(Cm, [_rat(c.num) for c in cs])
            for c in [W0[end]; Cm[end]]
                D = lcm(D, denominator(c))
            end
        end
        if ok && D > 1
            # the integer t's with every integer unknown's value an integer, t = t0 + B n
            # over n ∈ ℤᵏ, the parameters C1, C2, … (2x + 4y = -3 has none; -123x + 77y = 3
            # has x = 77C1 + 46, y = 123C1 + 73; SymPy #14170)
            L = _integer_lattice(W0, reduce(vcat, permutedims.(Cm)), D)
            L === nothing && return nothing
            t0, B = L
            Cs = Sym[Sym(Symbol("C", j)) for j in 1:length(zfree)]
            tn = [zfree[i] => Sym(t0[i]) + sum(Sym(B[i, j]) * Cs[j] for j in eachindex(Cs)) for i in eachindex(zfree)]
            vals = Dict{Sym,Sym}(v => expand(subs(w, tn...)) for (v, w) in vals)
        end
    end
    T = typeof(s)
    vf = vals
    T(k => vf[k] for k in union(keys(s), Sym[v for v in free if !_eq(vf[v], v)]))
end

# The t ∈ ℤᵏ with w0 + C t ∈ ℤᵐ (C m × k, rational; D a common denominator): (t0, B) with
# those t exactly t0 + B n, n ∈ ℤᵏ, or nothing when there are none. With s = w0 + C t,
# [D C  -D I] (t, s) = -D w0 over the integers, by the Smith form U A V = S: y = V⁻¹(t, s)
# has yᵢ = (U b)ᵢ/Sᵢᵢ for i ≤ m (rank m) and y free beyond.
function _integer_lattice(w0::Vector{Rational{BigInt}}, C::Matrix{Rational{BigInt}}, D::BigInt)
    m, k = size(C)
    Ai = BigInt[j <= k ? numerator(D * C[i, j]) : (j - k == i ? -D : big(0)) for i in 1:m, j in 1:(k + m)]
    b = BigInt[numerator(-D * w0[i]) for i in 1:m]
    S, U, V = _smith!(copy(Ai))
    c = U * b
    y = zeros(BigInt, k + m)
    for i in 1:m
        d = S[i, i]
        (iszero(d) || !iszero(rem(c[i], d))) && return nothing
        y[i] = div(c[i], d)
    end
    t0 = (V * y)[1:k]
    B = V[1:k, (m + 1):(m + k)]
    # one parameter: a positive step, the offset in [0, step)
    if k == 1
        st = abs(B[1, 1])
        B = reshape([st], 1, 1)
        iszero(st) || (t0 = [mod(t0[1], st)])
    end
    t0, B
end

# the t with w(t) in I, a set in t
function _set_where(w::Sym, I::SymInterval, t::Sym)
    U = SymSet([SymInterval(nothing, nothing, false, false)], t)
    I.lo === nothing || (U = intersect(U, solve(Relation(I.lclosed ? :ge : :gt, w, I.lo), t)))
    I.hi === nothing || (U = intersect(U, solve(Relation(I.rclosed ? :le : :lt, w, I.hi), t)))
    U
end

# the floats put back for _solve_float_constants
_solve_float_constants_putback(back, v) = v isa Sym ? _floatify(subs(v, back...)) :
                 v isa AbstractDict ? Dict{Sym,Sym}(k => _solve_float_constants_putback(back, w) for (k, w) in v) :
                 v isa AbstractVector ? map(w -> _solve_float_constants_putback(back, w), v) : v

# floats among parameters: each float an opaque constant c, the system solved exactly in
# the c's, then the floats put back: conditions of the c's alone decided by their
# values, and the answer's numbers floats. (Exactly, a float such as 2^(1/6) became a
# 53-bit rational whose powers nearly cancelled, and cases split on that; SymPy #24193.)
# nothing when there are no such floats.
function _solve_float_constants(eqs, vars::Vector{Sym})
    exprs = Sym[e.lhs - e.rhs for e in eqs]
    any(e -> !_isexactex(e), exprs) || return nothing
    any(e -> any(p -> !any(v -> _eq(p, v), vars), _named(e)), exprs) || return nothing   # no parameters
    floats = SymNumber[]
    for e in exprs
        _replace_walk(e) do t
            # (by absolute value: -1.12 and 1.12 are one constant and its negative)
            cs0 = t.kind == NUMBER ? [t.num] : t.kind == ADD ? [t.num; t.coefs] : t.kind == MUL ? [t.num] : SymNumber[]
            for c in cs0
                isfloat(c) && !iszero(c) && !isone(abs(c)) && !any(f -> f == abs(c), floats) && push!(floats, abs(c))
            end
            nothing
        end
    end
    isempty(floats) && return nothing
    length(floats) <= 4 || return nothing
    cs = [Sym(Symbol("_fc", i)) for i in eachindex(floats)]
    sw(c::SymNumber) = (i = isfloat(c) ? findfirst(f -> f == abs(c), floats) : nothing;
                        i === nothing ? Sym(c) : (c < N0 ? -cs[i] : cs[i]))
    swap(e) = _replace_walk(e) do t
        if t.kind == NUMBER && isfloat(t.num)
            return sw(t.num)
        elseif t.kind == ADD && (any(isfloat, t.coefs) || isfloat(t.num))
            return sw(t.num) + _add_many(sw(c) * a for (c, a) in zip(t.coefs, t.args))
        elseif t.kind == MUL && isfloat(t.num)
            return sw(t.num) * (t / Sym(t.num))
        end
        nothing
    end
    es = Relation[Relation(:eq, swap(e.lhs), swap(e.rhs)) for e in eqs]
    any(e -> !_isexactex(e.lhs - e.rhs), es) && return nothing
    r = _by_cases(Assumptions()) do B
        _solve_system_case(es, vars, B)
    end
    back = [c => Sym(f) for (c, f) in zip(cs, floats)]
    putback(v) = _solve_float_constants_putback(back, v)
    r isa Cases || return putback(r)
    out = Pair{Vector{Any},Any}[]
    for (conds, v) in r.cases
        keep = true
        cs2 = Any[]
        for c in conds
            c isa Relation || (push!(cs2, c); continue)
            cr = Relation(c.op, subs(c.lhs, back...), subs(c.rhs, back...))
            d = expand(cr.lhs - cr.rhs)
            if !_hassymbol(d)
                holds = _rel_cmp(cr.op, _csign(d) === nothing ? sign(real(N(d))) : _csign(d), 0)
                holds || (keep = false; break)
            else
                push!(cs2, cr)
            end
        end
        keep && push!(out, cs2 => putback(v))
    end
    isempty(out) && return Dict{Sym,Sym}[]
    length(out) == 1 && isempty(out[1].first) && return out[1].second
    Cases{Any}(out)
end

# the divisions the generic solution made (pivots, Gröbner coefficients), collected
const _DIVISORS = ScopedValue{Union{Nothing,Vector{Sym}}}(nothing)
_divisor!(c) = (D = _DIVISORS[]; D === nothing || push!(D, Sym(c)); nothing)

# the system in the case B: no solutions where a denominator free of the unknowns
# vanishes; the generic solutions where none of the divisors does; else the system again
# with the vanishing one substituted
function _solve_system_case(eqs::Vector{Relation}, vars::Vector{Sym}, B)
    sub = [k => w for (k, w) in B.subst if !any(v -> _eq(v, k), vars)]
    es = try
        isempty(sub) ? eqs : Relation[Relation(:eq, subs(e.lhs, sub...), subs(e.rhs, sub...)) for e in eqs]
    catch err
        _isdivzero(err) || rethrow()
        return Dict{Sym,Sym}[]
    end
    for e in es, f in _param_factors(numer_denom(cancel(e.lhs - e.rhs))[2], vars)
        _pnz(f, B) || return Dict{Sym,Sym}[]
    end
    # an equation free of the unknowns is a condition on the parameters: no solutions
    # where it fails, and where it holds the parameter values it gives substituted, each
    # a case ((k + 1)² = 4(k + 4) beside a quadratic in x: k = -3 and k = 5; as a
    # coefficient field it was a nonzero constant, so no solutions; SymPy #19564)
    for e in es
        any(v -> has(e.lhs, v) || has(e.rhs, v), vars) && continue
        g = numer_denom(cancel(e.lhs - e.rhs))[1]
        iszero(g) && continue
        _hassymbol(g) || return Dict{Sym,Sym}[]
        # each factor decided: one linear in a parameter that vanishes is then substituted
        # by the case itself (k = -3), so the equation is gone when the system is solved
        # again; another's roots are the alternatives
        for f in _param_factors(g, vars)
            # (the user's own condition: its zeros are cases, parameters generic or not)
            with(() -> _pnz(f, B), _GENERIC => false) && continue
            ps = with(() -> _degenerate_subst([f], B, vars), _GENERIC => false)
            ps === nothing && return Dict{Sym,Sym}[]
            rest = Relation[q for q in es if q !== e]
            return _alternatives(ps) do p
                _solve_system_case(Relation[Relation(:eq, subs(q.lhs, p), subs(q.rhs, p)) for q in rest], vars, B)
            end
        end
        return Dict{Sym,Sym}[]
    end
    D = Sym[]
    sols = with(() -> _solve_generic(es, vars), _DIVISORS => D)
    for s in sols, v in vars
        push!(D, numer_denom(s[v])[2])
    end
    ps = _degenerate_subst(D, B, vars)
    ps === nothing && return sols
    _alternatives(ps) do p
        _solve_system_case(Relation[Relation(:eq, subs(e.lhs, p), subs(e.rhs, p)) for e in es], vars, B)
    end
end

# the generic solutions, coefficients with parameters taken to be nonzero (what internal
# callers use)
function _solve_generic(eqs::AbstractVector{<:Relation}, vars::Union{AbstractVector,Tuple})
    vars = Sym[Sym(v) for v in vars]
    all(_isnamed, vars) ||
        return _solve_for_calls((es, vs, _) -> _solve_generic(es, vs), collect(Relation, eqs), vars)
    if any(e -> e.op === :ne, eqs) && any(e -> e.op === :eq, eqs) && all(e -> e.op in (:eq, :ne), eqs)
        r = _solve_ne_after(eqs, vars)
        r === nothing || return r
    end
    all(e -> e.op === :eq, eqs) || return _solve_ineq_system(eqs, vars)
    sols = if _islinear(eqs, vars)
        sol = _solve_linear(eqs, vars)
        sol === nothing ? Dict{Sym,Sym}[] : [sol]
    else
        _solve_nonlinear(collect(Relation, eqs), vars)
    end
    # every solution has every unknown as a key; a free one stands for itself
    for s in sols, v in vars
        haskey(s, v) || (s[v] = v)
    end
    filter!(s -> _defined_in(eqs, s, vars), sols)
end

# is every equation defined at the solution s? cancel can remove a factor of a
# denominator, so (x^2 - 1)/(x - 1) = 2 with y = x has no solution, not x = y = 1.
# (Only decided where the expressions that must not vanish become constants: with
# x free, x ≠ 1 is not recorded.)
function _defined_in(eqs, s::Dict{Sym,Sym}, vars::Vector{Sym})
    ps = [v => get(s, v, v) for v in vars]
    for eq in eqs
        e = eq.lhs - eq.rhs
        zs = Sym[]
        foreach(v -> _zero_sets!(zs, e, v), vars)
        for b in unique(zs)
            v = try subs(b, ps...) catch err; _isdivzero(err) && return false; rethrow() end
            (iszero(v) || (!_hassymbol(v) && _iszero_value(v))) && return false
        end
    end
    true
end

# every equation of degree at most 1 in the unknowns, with no unknown in a denominator
# or inside a function
function _islinear(eqs, vars::Vector{Sym})
    for eq in eqs
        n, d = numer_denom(cancel(eq.lhs - eq.rhs))
        any(v -> has(d, v), vars) && return false
        atoms = Set{Sym}()
        _poly_atoms!(atoms, _exactfloats(n)) || return false
        any(a -> !any(v -> _eq(a, v), vars) && any(v -> has(a, v), vars), atoms) && return false
        P = Poly{Sym}(n, vars)
        all(ev -> sum(ev) <= 1, exponent_vectors(P)) || return false
    end
    true
end

# (denominators smaller by trigonometric identities, cos² + sin² = 1, reduced; SymPy #23140)
function _solve_linear(eqs, vars::Vector{Sym})
    r = _solve_linear0(eqs, vars)
    (r isa AbstractDict && any(v -> _has_fn(v, _CIRCFNS), values(r))) || return r
    Dict{Sym,Sym}(k => _trig_den(v) for (k, v) in r)
end
function _solve_linear0(eqs, vars::Vector{Sym})
    A, b = _linear_system(eqs, vars)
    # square, with parameters: Cramer's rule by fraction-free elimination, whose one
    # divisor is det A (the pivots of Gauss–Jordan are divisors too, each a case to
    # decide, and its rational functions took a gcd at every step: hours for a circuit in
    # 13 parameters, SymPy #24135; 30 s for an 18-equation chain, #14694)
    if size(A, 1) == size(A, 2) && any(_hassymbol, A)
        r = _cramer_sym(hcat(A, b), size(A, 1))
        if r !== nothing
            X, D = r
            Dt = _trig_reduced(D)
            _divisor!(Dt)
            return Dict{Sym,Sym}(v => X[i, 1] for (i, v) in enumerate(vars))
        end
    end
    if all(e -> e.kind == NUMBER, Iterators.flatten((A, b)))
        _gauss_jordan(map(e -> e.num, A), map(e -> e.num, b), vars, Sym)
    elseif !any(_hassymbol, Iterators.flatten((A, b))) && any(e -> !_isexactex(e), Iterators.flatten((A, b)))
        # complex numbers with floats (1.5 + 2.0im): solved in complex floating point
        # (SymPy #21445)
        _gauss_jordan(map(e -> ComplexF64(N(e)), A), map(e -> ComplexF64(N(e)), b), vars, Sym)
    else
        atoms = Set{Sym}()
        all(e -> _poly_atoms!(atoms, numer_denom(e)[1]) && _poly_atoms!(atoms, numer_denom(e)[2]),
            Iterators.flatten((A, b))) ||
            throw(ArgumentError("solve: inexact coefficients together with symbols are not supported"))
        # radicals among the coefficients: over the field they generate, its elements
        # normalized (√6√11 and √2√33 are one number; as independent generators a zero
        # pivot looked nonzero and the solutions were 0/0; SymPy #22852)
        if any(_isalgebraic_atom, atoms)
            return _gauss_jordan(map(e -> _AlgF(_algnorm(e)), A), map(e -> _AlgF(_algnorm(e)), b), vars, Sym)
        end
        gens = sort!(collect(atoms); lt = _lt)
        function rf(e)
            n, d = numer_denom(e)
            _ratfun(Poly{SymNumber}(n, gens), Poly{SymNumber}(d, gens))
        end
        _gauss_jordan(map(rf, A), map(rf, b), vars, Sym)
    end
end
solve(eqs::Tuple{Vararg{Relation}}, vars; kws...) = solve(collect(Relation, eqs), vars; kws...)

# d simplified by trigonometric identities when that makes it smaller, else d itself
function _trig_reduced(d::Sym)
    _has_fn(d, _CIRCFNS) || return d
    t = try simplify_trig(d) catch err; err isa InterruptException && rethrow(); return d end
    _nodes(t) < _nodes(d) ? t : d
end

function _trig_den(v::Sym)
    n, d = numer_denom(v)
    dt = _trig_reduced(d)
    dt === d ? v : cancel(n / dt)
end

"""
    SymJ.linear_eq_to_matrix(eqs, vars)

The matrix form `A x = b` of linear equations: `(A, b)`, `A` the `Matrix{Sym}` of the
coefficients of `vars` (a row per equation, a column per unknown) and `b` the `Vector{Sym}`
of the right sides, as SymPy's `linear_eq_to_matrix`. The equations are written with `~`
(as for [`solve`](@ref)); an equation that is not linear in `vars` (an unknown in a
denominator or inside a function, or a product of unknowns) is an error. Other symbols are
parameters. Not exported.

```julia
@syms x y a
A, b = SymJ.linear_eq_to_matrix([x + 2y ~ 3, a*x - y ~ 1], [x, y])
# A = [1 2; a -1], b = [3, 1]; A \\ b solves it
```
"""
function linear_eq_to_matrix(eqs, vars)
    es = eqs isa Relation ? Relation[eqs] : collect(eqs)
    all(e -> e isa Relation && e.op === :eq, es) || throw(ArgumentError(
        "linear_eq_to_matrix: give equations, written with ~ (x + y ~ 1), not expressions"))
    vs = Sym[Sym(v) for v in (vars isa Sym ? (vars,) : vars)]
    all(_isnamed, vs) || throw(ArgumentError("linear_eq_to_matrix: the unknowns are symbols, not $(join(vs, ", "))"))
    for e in es
        _islinear([e], vs) || throw(ArgumentError("linear_eq_to_matrix: $e is not linear in $(join(vs, ", "))"))
    end
    _linear_system(es, vs)
end

# A x = b from the equations: each lhs - rhs in lowest terms, no unknown in the
# denominator, of degree at most 1 in the unknowns
function _linear_system(eqs, vars::Vector{Sym})
    m, k = length(eqs), length(vars)
    A = fill(ZERO, m, k)
    b = fill(ZERO, m)
    for (i, eq) in enumerate(eqs)
        n, d = numer_denom(cancel(eq.lhs - eq.rhs))
        any(v -> has(d, v), vars) && throw(ArgumentError("solve: $eq is not linear in $(join(vars, ", "))"))
        P = Poly{Sym}(n, vars)
        for (ev, c) in zip(exponent_vectors(P), coefficients(P))
            s = sum(ev)
            s <= 1 || throw(ArgumentError("solve: $eq is not linear in $(join(vars, ", ")); nonlinear systems are not supported yet"))
            c = c / d
            s == 0 ? (b[i] = -c) : (A[i, findfirst(==(1), ev)] = c)
        end
    end
    A, b
end

# Gauss–Jordan over the field of the entries (SymNumber or RatFun)
function _gauss_jordan(A::Matrix{C}, b::Vector{C}, vars::Vector{Sym}, ::Type{Sym}) where {C}
    m, k = size(A)
    M = hcat(A, b)
    # floating point entries: a residue of rounding (5/3.0 - 1.6666666666666667) is zero,
    # not 0 = nonzero (SymPy #26223); the largest pivot is taken
    # (complex floats, C = ComplexF64, likewise; SymPy #21445)
    cx = C === ComplexF64
    fl = cx || (C === SymNumber && any(e -> isfloat(e), M))
    fabs(e) = cx ? abs(e) : abs(Float64(e))
    scale = fl ? maximum(fabs, M; init = 0.0) : 0.0
    # (an infinite or NaN entry: no tolerance means anything; every entry was zero below
    # it and the system "solved" with all unknowns free; SymPy #15113)
    fl && !isfinite(scale) && throw(ArgumentError("solve: a coefficient of the linear system is not finite"))
    # (and not 0 by trigonometric or hyperbolic identities: x + (sin²z + cos²z) y = 1 with
    # x + y = 1 was taken as independent; SymPy #10120)
    nz(e) = !iszero(e) && !(fl && (cx || isfloat(e)) && fabs(e) <= 1e-12 * scale) &&
        (C === SymNumber || cx || _circ_nonzero(Sym(e)))
    r = 1
    pivots = Tuple{Int,Int}[]
    for col in 1:k
        r > m && break
        p = fl ? (is = [i for i in r:m if nz(M[i, col])];
                  isempty(is) ? nothing : is[argmax([fabs(M[i, col]) for i in is])] - r + 1) :
                 findfirst(i -> nz(M[i, col]), r:m)
        p === nothing && continue
        p += r - 1
        if p != r
            M[r, :], M[p, :] = M[p, :], M[r, :]
        end
        C === SymNumber || cx || _divisor!(M[r, col])
        piv = inv(M[r, col])
        M[r, :] = [e * piv for e in M[r, :]]
        rr = r
        for i in 1:m
            (i == r || !nz(M[i, col])) && continue
            f = M[i, col]
            M[i, :] = [M[i, j] - f * M[rr, j] for j in 1:(k + 1)]
            fl && (M[i, col] = zero(M[i, col]))
        end
        fl && (M .= [nz(e) ? e : zero(e) for e in M])
        push!(pivots, (r, col))
        r += 1
    end
    if any(i -> nz(M[i, k+1]), r:m)                            # 0 = nonzero: inconsistent
        C === SymNumber || cx || foreach(i -> iszero(M[i, k+1]) || _divisor!(M[i, k+1]), r:m)
        return nothing
    end
    pivcols = Set(c for (_, c) in pivots)
    free = [j for j in 1:k if !(j in pivcols)]
    sol = Dict{Sym,Sym}()
    for (i, c) in pivots
        v = Sym(M[i, k+1])
        for j in free
            iszero(M[i, j]) || (v -= Sym(M[i, j]) * vars[j])
        end
        # (a large component, already normalized entry by entry: cancel's gcd over the
        # radicals of Cardano's roots took most of a minute; SymPy #16245)
        sol[vars[c]] = _nodes(v) <= 400 ? cancel(v) : v
    end
    sol
end
