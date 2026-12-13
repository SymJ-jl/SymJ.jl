## trigonometric combination (linearization)

"""
    SymJ.combine_trig(ex; phase = false)

`ex` with its products and powers of sines and cosines combined into sines and cosines
of multiple and sum angles: the inverse of [`SymJ.expand_trig`](@ref) (Maple's
`combine(ex, trig)`, Giac's `tlin`, Mathematica's `TrigReduce`). `2*sin(x)*cos(x)` is
`sin(2x)`, `cos(x)^2` is `(1 + cos(2x))/2`. The functions are grouped into base angles as
[`SymJ.simplify_trig`](@ref) groups them; `tan`, `cot`, `sec` and `csc` are written
through `sin` and `cos`, and a quotient has its numerator and denominator combined each
on its own.

With `phase = true` a cosine and a sine of the same angle are then combined into one
cosine with a phase (Giac's `tcollect`): `A*cos(θ) + B*sin(θ)` is
`A*sqrt(1 + r^2)*cos(θ - atan(r))` for `r = B/A`, which holds for any `A` as long as `r`
is a real number; so the two are combined when their ratio is a real constant. When `A`
is a negative constant the phase is moved by `π`, so the amplitude is positive. Not exported.

```julia
@syms x y a
SymJ.combine_trig(2*sin(x)*cos(x))                 # sin(2*x)
SymJ.combine_trig(cos(x)^2)                        # cos(2*x)/2 + 1/2
SymJ.combine_trig(sin(x)*cos(y))                   # sin(x - y)/2 + sin(x + y)/2
SymJ.combine_trig(sin(x) + cos(x); phase = true)   # sqrt(2)*cos(x - pi/4)
SymJ.combine_trig(a*sin(x) + a*cos(x); phase = true)   # sqrt(2)*a*cos(x - pi/4)
```
"""
function combine_trig(ex; phase::Bool = false)
    e = _combine_trig(Sym(ex))
    phase ? _trig_phase(e) : e
end

# combined products, as simplify_trig's linearized candidate; e when there is nothing to
# combine
function _combine_trig(e::Sym)
    M = _TRIGMODE
    bases = _circ_bases(e, M)
    isempty(bases) && return e
    used = e
    fresh(name) = (k = 1; while has(used, Sym(Symbol(name, k))); k += 1; end; s = Sym(Symbol(name, k)); used += s; s)
    vars = [(fresh("_ctS"), fresh("_ctC")) for _ in bases]
    p = _circ_poly(e, bases, vars, M)
    p === nothing && return e
    allv = Sym[v for sc in vars for v in sc]
    q = expand(p)
    # a polynomial in the sines and cosines (other factors as coefficients, 1/y too):
    # linearized as it is; else numerator and denominator each
    r = if _ispolyin(q, allv)
        _circ_linear(q, vars, bases, M)
    else
        n, d = numer_denom(cancel(p))
        (_ispolyin(n, allv) && _ispolyin(d, allv)) || return e
        _circ_linear(n, vars, bases, M) / _circ_linear(d, vars, bases, M)
    end
    _circ_tan(r, M)
end

# A cos(θ) + B sin(θ) as one cosine when B/A is a real number
function _trig_phase(e::Sym)
    e.kind == ADD || return e
    terms = Sym[e.args[i] * Sym(e.coefs[i]) for i in eachindex(e.args)]
    # (index of the term, its coefficient) of cos θ and of sin θ, by θ
    cs, sn = Dict{Sym,Tuple{Int,Sym}}(), Dict{Sym,Tuple{Int,Sym}}()
    for (i, t) in enumerate(terms)
        hit = _trig_phase_split(t)
        hit === nothing && continue
        f, θ, A = hit
        D = f === :cos ? cs : sn
        haskey(D, θ) && continue                    # (not expected after expand)
        D[θ] = (i, A)
    end
    drop = Int[]
    out = Sym(e.num)
    for (θ, (i, A)) in cs
        haskey(sn, θ) || continue
        j, B = sn[θ]
        r = cancel(B / A)
        # (a real constant: no symbols, no i)
        (!_hassymbol(r) && !has(r, IM)) || continue
        φ = atan(r)
        amp = sqrt(1 + r^2)
        if !_hassymbol(A) && !has(A, IM) && N(A) < 0
            A, φ = -A, φ + PI
        end
        out += A * amp * cos(expand(θ - φ))
        push!(drop, i, j)
    end
    isempty(drop) && return e
    for (i, t) in enumerate(terms)
        i in drop || (out += t)
    end
    out
end

# a term c*cos(θ) or c*sin(θ), c free of the function: (:cos or :sin, θ, c); else nothing
function _trig_phase_split(t::Sym)
    if t.kind == FN && t.name in (:cos, :sin) && length(t.args) == 1
        return t.name, t.args[1], ONE
    end
    t.kind == MUL || return nothing
    k = findall(i -> (b = t.args[i]; b.kind == FN && b.name in (:cos, :sin) && length(b.args) == 1 && _eq(t.exps[i], ONE)), eachindex(t.args))
    length(k) == 1 || return nothing
    b = t.args[only(k)]
    c = Sym(t.num) * prod((t.args[i]^t.exps[i] for i in eachindex(t.args) if i != only(k)); init = ONE)
    b.name, b.args[1], c
end
