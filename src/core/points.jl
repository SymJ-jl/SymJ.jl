# Helpers on points, values and zero sets, used across SymJ (solve, limits, intervals,
# piecewise, ...). They came from the definite-integral code, which is now in
# SymJIntegrate.

_fact_has(c, x::Sym) = c isa _NotFact ? _fact_has(c.f, x) : c isa Membership ? has(c.x, x) : has(c.lhs, x) || has(c.rhs, x)

_endpoint(v) = v isa Real && isinf(v) ? Sym(Float64(v)) : Sym(v)

_isinfpt(p::Sym) = p.kind == NUMBER && isfloat(p.num) && isinf(Float64(p.num))

_infsign(p::Sym) = Float64(p.num) > 0 ? 1 : -1

function _finite_value(v::Sym)::Bool
    # (a NaN among symbols, as from 0^(2n - 1) 0^(1 - 2n) at an end, is no value: the
    # limit is taken; SymPy #5804)
    _has_nan(v) && return false
    _hassymbol(v) && return true
    w = try N(v) catch; return false end
    isfinite(w)
end

_pos_in_solve(p::Sym) = (A = _SOLVE_ASSUME[]; A isa Assumptions && _signs(p, A) == _POS)

function _zero_sets!(out, e::Sym, x::Sym)
    has(e, x) || return out
    k = e.kind
    if k == MUL || k == POW
        bs, ps = k == MUL ? (e.args, e.exps) : (e.args[1:1], e.args[2:2])
        for (b, p) in zip(bs, ps)
            # a negative power, or a symbolic one (x^n, singular at 0 for n < 0)
            # (the zeros of |u| are those of u)
            bz = b.kind == FN && b.name === :abs && length(b.args) == 1 ? b.args[1] : b
            # (not a power known positive under a solve's assumptions: x^y = 0 at 0 for y > 0;
            # SymPy #6745)
            has(b, x) && ((p.kind == NUMBER && p.num < N0) || (p.kind != NUMBER && !has(p, x) && !_pos_in_solve(p))) && push!(out, bz)
            _zero_sets!(out, b, x)
            _zero_sets!(out, p, x)
        end
        return out
    elseif k == FN && length(e.args) == 1
        u = e.args[1]
        e.name === :log && push!(out, u)
        e.name in (:tan, :sec) && push!(out, cos(u))
        e.name in (:cot, :csc) && push!(out, sin(u))
        e.name in (:coth, :csch) && push!(out, sinh(u))
    end
    foreach(a -> _zero_sets!(out, a, x), e.args)
    out
end

# 2π/k when x enters z only through sin and cos of arguments k x + c (one k), else nothing
function _trig_period(z::Sym, x::Sym)
    ks = Sym[]
    _trig_args!(ks, z, x) || return nothing
    (isempty(ks) || any(k -> k != ks[1], ks)) && return nothing
    2PI / (ks[1].num < N0 ? -ks[1] : ks[1])
end

function _trig_args!(ks, e::Sym, x::Sym)
    has(e, x) || return true
    if e.kind == FN && e.name in (:sin, :cos) && length(e.args) == 1
        k = expand(diff(e.args[1], x))
        (k.kind == NUMBER && !iszero(k)) || return false
        push!(ks, k)
        return true
    end
    e.kind == SYMBOL && return false
    all(a -> _trig_args!(ks, a, x), e.args) && (e.kind != MUL || all(q -> _trig_args!(ks, q, x), e.exps))
end

function _same_value(p::Sym, q::Sym)
    syms = unique(vcat(free_symbols(p), free_symbols(q)))
    # (samples where both are real: the points are real there, branches agree)
    agree = 0
    for k in 1:(isempty(syms) ? 1 : 6)
        vals = [s => Sym(_SAMPLE_VALUES[mod1(k + 3j, length(_SAMPLE_VALUES))]) for (j, s) in enumerate(syms)]
        a, b = try (ComplexF64(N(subs(p, vals...))), ComplexF64(N(subs(q, vals...)))) catch; continue end
        (isfinite(a) && isfinite(b)) || continue
        isempty(syms) || (abs(imag(a)) < 1e-12 && abs(imag(b)) < 1e-12) || continue
        abs(a - b) <= 1e-10 * max(1, abs(a)) || return false
        agree += 1
    end
    agree >= (isempty(syms) ? 1 : 2)
end
