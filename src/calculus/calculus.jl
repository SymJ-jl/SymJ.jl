"""
    diff(ex::Sym, x::Sym, n=1)
    diff(ex::Sym, x::Sym, y::Sym, zs::Sym...)
    diff(eq::Relation, args...)

Derivative of `ex` with respect to the symbol `x`, `n` times. With several symbols, the
mixed derivative: `ex` differentiated with respect to `x`, then `y`, then each of `zs`,
so `diff(ex, x, y)` is `∂²ex/∂y∂x` and `diff(ex, x, x, y)` is `∂³ex/∂y∂x²`.

Functions without a registered derivative rule give an unevaluated
`Derivative(f(...), x)`. An unknown function of an expression follows the chain rule,
its derivative at a point written as `H'(g)` writes it: `diff(H(x^2), x)` is
`2*H'(x^2)*x`.

A special case: an equation `a ~ b` is differentiated side by side, giving
`diff(a, args...) ~ diff(b, args...)`, as Mathematica's `D` does. It is for implicit
differentiation: `diff(x^2 + u(x)^2 ~ 1, x)` is `2*x + 2*u(x)*Derivative(u(x), x) ~ 0`, and
`diff.(eq, x)` is the same, as a relation is one value in a broadcast. An inequality is an
error, as the derivatives of its sides need not keep its order.

```julia
diff(x^3 * y^2, x, 2)        # 6*x*y^2
diff(x^3 * y^2, x, y)        # 6*x^2*y
diff(sin(x * y), x, y)       # -x*y*sin(x*y) + cos(x*y)
```
"""
function Base.diff(ex::Sym, x::Sym, n::Integer = 1)::Sym
    _isnamed(x) || throw(ArgumentError("can only differentiate with respect to a symbol or parameter, got $x"))
    n < 0 && throw(ArgumentError("diff: the order must be nonnegative, got $n"))   # (SymPy #13873)
    for _ in 1:n
        ex = _diff(ex, x)
    end
    ex
end
Base.diff(ex::Number, x::Sym, n::Integer = 1) = ZERO

function Base.diff(ex::Sym, x::Sym, y::Sym, zs::Sym...)::Sym
    for v in (x, y, zs...)
        ex = diff(ex, v)
    end
    ex
end
Base.diff(ex::Number, x::Sym, y::Sym, zs::Sym...) = ZERO

## gradient, Jacobian, Hessian, divergence, curl, Laplacian (SymPy #30186), in
## Cartesian coordinates

# the variables as a vector of symbols (a vector, tuple, matrix or a single symbol)
function _diff_vars(vars, name)
    vs = vars isa Sym ? Sym[vars] : Sym[Sym(v) for v in vec(collect(vars))]
    for v in vs
        _isnamed(v) || throw(ArgumentError("$name: can only differentiate with respect to symbols, got $v"))
    end
    vs
end

"""
    SymJ.gradient(f, vars)

The vector of partial derivatives of the expression `f` with respect to each of `vars`
(a vector or tuple of symbols): `[∂f/∂v for v in vars]`. Not exported.

```julia
@syms x y
SymJ.gradient(x^2 * y + sin(y), [x, y])      # [2x*y, x^2 + cos(y)]
```

See also [`SymJ.jacobian`](@ref), [`SymJ.hessian`](@ref).
"""
function gradient(f, vars)
    vs = _diff_vars(vars, "gradient")
    f isa Union{AbstractArray,Tuple} && throw(ArgumentError("gradient: f is a scalar expression; use SymJ.jacobian for a vector of them"))
    Sym[diff(Sym(f), v) for v in vs]
end

"""
    SymJ.jacobian(F, vars)

The Jacobian matrix of `F`, a vector of expressions, with respect to `vars`: entry
`(i, j)` is `∂F[i]/∂vars[j]`, so it is `length(F) × length(vars)`. A scalar `f` gives the
`1 × n` row, the gradient transposed. Not exported.

```julia
@syms r θ
SymJ.jacobian([r * cos(θ), r * sin(θ)], [r, θ])   # [cos(θ) -r*sin(θ); sin(θ) r*cos(θ)]
```

See also [`SymJ.gradient`](@ref), [`SymJ.hessian`](@ref).
"""
function jacobian(F::Union{AbstractArray,Tuple}, vars)
    vs = _diff_vars(vars, "jacobian")
    Fs = vec(collect(F))
    Sym[diff(Sym(Fs[i]), v) for i in eachindex(Fs), v in vs]
end
jacobian(f::Union{Sym,Number}, vars) = permutedims(gradient(f, vars))

"""
    SymJ.hessian(f, vars)

The Hessian matrix of the expression `f`: entry `(i, j)` is `∂²f/∂vars[i]∂vars[j]`. The
gradient is taken once and each of its entries differentiated only for `j ≥ i`; the
matrix is symmetric, so the rest is mirrored (half the derivatives of the Jacobian of
the gradient). Not exported.

```julia
@syms x y
SymJ.hessian(x^3 + x * y^2, [x, y])      # [6x 2y; 2y 2x]
```

See also [`SymJ.gradient`](@ref), [`SymJ.jacobian`](@ref), [`SymJ.laplacian`](@ref).
"""
function hessian(f, vars)
    vs = _diff_vars(vars, "hessian")
    f isa Union{AbstractArray,Tuple} && throw(ArgumentError("hessian: f is a scalar expression"))
    g = gradient(f, vs)
    n = length(vs)
    H = Matrix{Sym}(undef, n, n)
    for i in 1:n, j in i:n
        H[i, j] = diff(g[i], vs[j])
        H[j, i] = H[i, j]
    end
    H
end

"""
    SymJ.divergence(F, vars)

The divergence `∑ᵢ ∂F[i]/∂vars[i]` of the vector field `F`, in Cartesian coordinates;
`F` and `vars` have the same length. Not exported.

```julia
@syms x y z
SymJ.divergence([x^2, x * y, y * z], [x, y, z])      # 3x + y
```

See also [`SymJ.curl`](@ref), [`SymJ.laplacian`](@ref).
"""
function divergence(F::Union{AbstractArray,Tuple}, vars)
    vs = _diff_vars(vars, "divergence")
    Fs = vec(collect(F))
    length(Fs) == length(vs) || throw(ArgumentError(
        "divergence: the field has $(length(Fs)) components and there are $(length(vs)) variables"))
    _add_many(diff(Sym(Fs[i]), vs[i]) for i in eachindex(vs))
end

"""
    SymJ.curl(F, vars)

The curl `∇ × F` of a vector field `F` with three components, in Cartesian coordinates
`vars = [x, y, z]`:
`[∂F₃/∂y - ∂F₂/∂z, ∂F₁/∂z - ∂F₃/∂x, ∂F₂/∂x - ∂F₁/∂y]`. Not exported.

```julia
@syms x y z
SymJ.curl([-y, x, 0], [x, y, z])        # [0, 0, 2]
```

See also [`SymJ.divergence`](@ref), [`SymJ.gradient`](@ref).
"""
function curl(F::Union{AbstractArray,Tuple}, vars)
    vs = _diff_vars(vars, "curl")
    Fs = Sym[Sym(e) for e in vec(collect(F))]
    length(Fs) == 3 && length(vs) == 3 || throw(ArgumentError(
        "curl: a field with 3 components in 3 variables (for a plane field [P, Q], " *
        "diff(Q, x) - diff(P, y) is the curl's z component)"))
    d(i, j) = diff(Fs[i], vs[j])
    Sym[d(3, 2) - d(2, 3), d(1, 3) - d(3, 1), d(2, 1) - d(1, 2)]
end

"""
    SymJ.laplacian(f, vars)

The Laplacian `∑ᵢ ∂²f/∂vars[i]²` of the expression `f`, in Cartesian coordinates; for an
array of expressions, the Laplacian of each entry. Not exported.

```julia
@syms x y
SymJ.laplacian(x^2 * y + y^3, [x, y])      # 8y
SymJ.laplacian(log(x^2 + y^2), [x, y])     # 0 after simplify
```

See also [`SymJ.hessian`](@ref) (whose trace it is), [`SymJ.divergence`](@ref).
"""
function laplacian(f, vars)
    vs = _diff_vars(vars, "laplacian")
    f isa Union{AbstractArray,Tuple} && return map(e -> laplacian(e, vs), f)
    _add_many(diff(Sym(f), v, 2) for v in vs)
end

# Derivative(f, v) evaluates when f has a derivative rule (after a substitution:
# Derivative(y(x), x) with y(x) => sin(x) is cos(x)); Derivative(f, v, a), the derivative
# at a, when the derivative has no Derivative left
"""
    SymJ.Integral(f, x)
    SymJ.Integral(f, (x, a, b), more...)

An unevaluated integral: `∫ f dx`, or `∫ₐᵇ f dx` (with more ranges, the integral of the
integral, the first range innermost). Nothing is integrated; the integral is an expression
like any other. Its numeric value is found by quadrature when the limits are numbers
(`N`, `float`, `SymJ.evalf`, calling it), and `integrate(ex)`
carries out the integrals in `ex`. Not exported.

```julia
I = SymJ.Integral(exp(-x^2), (x, 0, Inf))
SymJ.N(I)            # 0.886226925452758
integrate(I)    # sqrt(π)/2
```
"""
function Integral(f, x::Sym)
    _isnamed(x) || throw(ArgumentError("Integral: $x is not a symbol"))
    _mkfn_node(:Integral, Sym[Sym(f), x])
end
function Integral(f, xab::Tuple, more::Tuple...)
    length(xab) == 3 || throw(ArgumentError("Integral: give the limits as (x, a, b)"))
    x = Sym(xab[1])
    _isnamed(x) || throw(ArgumentError("Integral: $x is not a symbol"))
    I = _mkfn_node(:Integral, Sym[Sym(f), x, _endpoint(xab[2]), _endpoint(xab[3])])
    isempty(more) ? I : Integral(I, more...)
end

function _derivative_rule(args::Vector{Sym})
    length(args) in (2, 3) || return nothing
    f, v = args[1], args[2]
    _isnamed(v) || return nothing
    d = _diff(f, v)
    length(args) == 2 && return _eq(d, _mkfn_node(:Derivative, Sym[f, v])) ? nothing : d
    _hasfn(d, :Derivative) ? nothing : subs(d, v => args[3])
end
register_function!(:Derivative; eval = _derivative_rule)

# dsolve's integrals: the registered integrator's (integrate.jl), else SymJ's own rules;
# one neither can do unevaluated, its derivative the integrand
# (false for dsolve's integrals: log u, not log|u|, as its constant absorbs the sign and
# log|y| would keep y from being solved for)
const _LOG_ABS = ScopedValue(true)
function _integrate(f::Sym, x::Sym)
    iszero(f) && return ZERO
    has(f, x) || return f * x
    r = _dsolve_integral(f, x)
    r isa Sym && return r
    # cases on the signs of the parameters alone, as of an integration constant
    # (∫ du/√(u² + 2u + 2C1): C1 < 1/2 or > 1/2): each case's form is an antiderivative
    # where it is defined, and they differ by constants, which the solution's constants
    # absorb (every solution is checked); the smallest
    r isa Cases && (G = _cases_one_antider(r, x)) !== nothing && return G
    _integrate_rules(f, x)
end
# SymJ's own rules: polynomials, and exp, sin, cos, sinh, cosh and powers of a linear
# argument, term by term; an Integral where they do not apply
function _integrate_rules(f::Sym, x::Sym)
    iszero(f) && return ZERO
    has(f, x) || return f * x
    r = _integrate_linear_fn(f, x)       # before expanding: (2x + 1)^-2 stays a power
    r === nothing || return r
    # polynomials in x, term by term
    p = expand(f)
    terms = p.kind == ADD ? [(Sym(c), t) for (c, t) in zip(p.coefs, p.args)] : [(ONE, p)]
    out = p.kind == ADD ? Sym(p.num) * x : ZERO
    for (c, t) in terms
        k = _monomial_power(t, x)
        if k === nothing
            r = _integrate_linear_fn(t, x)
            r === nothing && return _mkfn_node(:Integral, Sym[f, x])
            out += c * r
            continue
        end
        cf, e = k
        out += c * (e == -1 ? cf * log(x) : cf * x^(e + 1) / (e + 1))
    end
    out
end
# cf h(u) for h exp, sin, cos, sinh or cosh and u linear in x: its antiderivative, or nothing
function _integrate_linear_fn(t::Sym, x::Sym)
    cf, h = ONE, nothing
    fs = t.kind == MUL ? [(b, p) for (b, p) in zip(t.args, t.exps)] : [(t, ONE)]
    t.kind == MUL && (cf = Sym(t.num))
    for (b, p) in fs
        if !has(b, x) && !has(p, x)
            cf *= b^p
        elseif h === nothing
            h = b^p
        else
            return nothing
        end
    end
    h === nothing && return nothing
    lin(u) = (d = diff(u, x); has(u, x) && !has(d, x) ? d : nothing)
    if h.kind == POW && _eq(h.args[1], E)
        a = lin(h.args[2])
        return a === nothing ? nothing : cf * h / a
    end
    if h.kind == POW && h.args[2].kind == NUMBER     # (a x + b)^k
        u, k = h.args[1], h.args[2]
        a = lin(u)
        a === nothing && return nothing
        return k == -1 ? cf * log(u) / a : cf * u^(k + 1) / ((k + 1) * a)
    end
    (h.kind == FN && length(h.args) == 1) || return nothing
    a = lin(h.args[1])
    a === nothing && return nothing
    u = h.args[1]
    h.name === :sin && return -cf * cos(u) / a
    h.name === :cos && return cf * sin(u) / a
    h.name === :sinh && return cf * cosh(u) / a
    h.name === :cosh && return cf * sinh(u) / a
    nothing
end
# t = cf * x^e, cf free of x and e an integer, or nothing
function _monomial_power(t::Sym, x::Sym)
    _eq(t, x) && return (ONE, 1)
    has(t, x) || return (t, 0)
    if t.kind == POW && _eq(t.args[1], x) && t.args[2].kind == NUMBER && _isint(t.args[2].num)
        return (ONE, _toint(t.args[2].num))
    end
    t.kind == MUL || return nothing
    cf, e = Sym(t.num), 0
    for (b, q) in zip(t.args, t.exps)
        if _eq(b, x) && q.kind == NUMBER && _isint(q.num)
            e += _toint(q.num)
        elseif has(b, x) || has(q, x)
            return nothing
        else
            cf *= b^q
        end
    end
    cf, e
end

# nodes that are not unknown functions (no chain rule through their arguments)
# (i, p, j): piece i of the piecewise e holds only at x = p, piece j is the one around it
function _pw_point_pieces(e::Sym, x::Sym)
    out = Tuple{Int,Sym,Int}[]
    np = length(e.args) ÷ 2
    cond(i) = e.args[2i - 1]
    ptof(c, nm) = (c.kind == FN && c.name === nm && length(c.args) == 2) ?
        (d = expand(c.args[1] - c.args[2]); a = diff(d, x);
         (a.kind == NUMBER && !iszero(a.num) && !has(expand(d - a * x), x)) ? expand(-(d - a * x) / a) : nothing) : nothing
    for i in 1:np
        p = ptof(cond(i), :Eq)
        if p !== nothing                      # x = p: the next piece is around it
            i < np && push!(out, (i, p, i + 1))
            continue
        end
        for j in 1:(i - 1)                    # x ≠ p earlier, and this piece is next
            q = ptof(cond(j), :Ne)
            if q !== nothing && j == i - 1 && _eq(cond(i), ONE)
                push!(out, (i, q, j))
            end
        end
    end
    out
end

# Derivative(ex, x), a nest of derivatives of one expression with its variables in a
# canonical order: mixed partials commute (∂²f/∂x∂y = ∂²f/∂y∂x, and integrate takes one
# order; SymPy #11107)
function _derivative_node(ex::Sym, x::Sym)
    vs = Sym[x]
    g = ex
    while g.kind == FN && g.name === :Derivative && length(g.args) == 2 && _isnamed(g.args[2])
        push!(vs, g.args[2])
        g = g.args[1]
    end
    length(vs) == 1 && return _mkfn_node(:Derivative, Sym[ex, x])
    sort!(vs; lt = _lt)
    for v in vs
        g = _mkfn_node(:Derivative, Sym[g, v])
    end
    g
end

const _NO_CHAIN = (:Integral, :Sum, :Product, :Derivative, :piecewise, :And, :Or, :Not)

# a symbol for a bound variable that occurs nowhere in ex
function _fresh_dummy(ex::Sym)
    for n in (:t, :s, :u, :v, :w)
        t = Sym(n)
        has(ex, t) || return t
    end
    k = 1
    while has(ex, Sym(Symbol(:t, k)))
        k += 1
    end
    Sym(Symbol(:t, k))
end

# d|u|/dx = Re(conj(u) u')/|u| of a complex-valued u, `ex` = |u| (x real, as diff takes it:
# the real part through x's own parts)
function _diff_complex_abs(ex::Sym, x::Sym, u::Sym, du::Sym)
    B = _with_fact(Assumptions(), x ∈ ℝ)
    expand(_refine(real(expand(conj(u) * du)), something(B, Assumptions()))) / ex
end

# Julia compiles what a function may call along with it. The rare branches below that use
# limits or assumptions call them behind inference barriers, all of them, or a first `diff`
# compiles most of SymJ when its stored code is invalidated (by ForwardDiff or Plots: 15 s
# and 25 s, not 1-2 s).
function _diff(ex::Sym, x::Sym)::Sym
    k = ex.kind
    _isnamed(ex) && return _eq(ex, x) ? ONE : ZERO
    k == NUMBER && return isfloat(ex.num) && isnan(_floatval(ex.num)) ? ex : ZERO    # NaN stays NaN
    k == CONSTANT && return ZERO
    if k == ADD
        return _add_many(_scale(_diff(ex.args[i], x), ex.coefs[i]) for i in eachindex(ex.args))
    elseif k == MUL
        terms = Sym[]
        for i in eachindex(ex.args)
            df = _diff(_mkpow(ex.args[i], ex.exps[i]), x)
            iszero(df) && continue
            rest = _mkmul(ex.num, _deleteat(ex.args, i), _deleteat(ex.exps, i))
            push!(terms, mul(rest, df))
        end
        return _add_many(terms)
    elseif k == POW
        b, e = ex.args
        db, de = _diff(b, x), _diff(e, x)
        if iszero(de)
            iszero(db) && return ZERO
            return mul(mul(e, pow(b, add(e, MINUS_ONE))), db)
        end
        return mul(ex, add(mul(de, log(b)), mul(mul(e, db), pow(b, MINUS_ONE))))
    elseif ex.name === :Integral && length(ex.args) == 2 && _eq(ex.args[2], x)
        return ex.args[1]
    elseif ex.name === :Integral && length(ex.args) == 4
        # Integral(f, s, a, b) = ∫ₐᵇ f ds: f(b) b' - f(a) a' + ∫ₐᵇ ∂f/∂x ds (Leibniz). A
        # bound variable named x is renamed first: ∫_{g(x)}^{h(x)} f(x) dx in x was left
        # unevaluated (SymPy #5086)
        f, v, lo, hi = ex.args
        if _eq(v, x)
            w = _fresh_dummy(ex)
            f, v = subs(f, x => w), w
        end
        r = add(mul(subs(f, v => hi), _diff(hi, x)), mul(MINUS_ONE, mul(subs(f, v => lo), _diff(lo, x))))
        df = _diff(f, x)
        iszero(df) || (r = add(r, _mkfn_node(:Integral, Sym[df, v, lo, hi])))
        return r
    elseif ex.name === :Sum && length(ex.args) == 4 && !_eq(ex.args[2], x) &&
           !has(ex.args[3], x) && !has(ex.args[4], x)
        # Σ term by term: the summand's derivative summed again, a Sum if no closed form
        # (d/dx Σ xᵏ/k stayed a Derivative; SymPy #5312)
        f, k, lo, hi = ex.args
        df = _diff(f, x)
        iszero(df) && return ZERO
        r = try
            Base.inferencebarrier(_summation_kab)(df, k, lo, hi)
        catch err
            err isa ArgumentError || rethrow()
            nothing
        end
        return r isa Sym ? r : _mkfn_node(:Sum, Sym[df, k, lo, hi])
    elseif _isderivat(ex) && (_eq(ex.args[2], x) || !has(ex.args[1], x))
        # F′(a) for F = F(t): F″(a) a′ (a constant unless the point has x)
        F, t, a = ex.args
        da = _diff(a, x)
        iszero(da) && return ZERO
        return mul(apply_function(:Derivative, Sym[_mkfn_node(:Derivative, Sym[F, t]), t, a]), da)
    elseif _isderivat(ex)
        # G_t(a, x) for G = F(t, x): G_tt(a, x) a′ + G_tx(a, x), the second the derivative
        # in t at a of ∂F/∂x (SymPy #26958)
        F, t, a = ex.args
        da = _diff(a, x)
        Fx = apply_function(:Derivative, Sym[_diff(F, x), t, a])
        iszero(da) && return Fx
        return add(mul(apply_function(:Derivative, Sym[_mkfn_node(:Derivative, Sym[F, t]), t, a]), da), Fx)
    elseif ex.name in (:real, :imag, :conj) && length(ex.args) == 1
        # in a real variable: the part of the derivative (not holomorphic, so not through
        # a derivative rule; SymPy #24318)
        du = _diff(ex.args[1], x)
        return iszero(du) ? ZERO : apply_function(ex.name, Sym[du])
    elseif ex.name === :angle && length(ex.args) == 1
        # angle(u) = atan(Im u, Re u): (Re u Im u' - Im u Re u') / |u|²
        u = ex.args[1]
        du = _diff(u, x)
        iszero(du) && return ZERO
        ru, iu = real(u), imag(u)
        return (ru * imag(du) - iu * real(du)) / (ru^2 + iu^2)
    elseif ex.name === :piecewise
        # piece by piece, and a jump J at a breakpoint p is J dirac(x - p), as for
        # heaviside (SymPy #24127)
        d = apply_function(:piecewise, Sym[isodd(i) ? a : _diff(a, x) for (i, a) in enumerate(ex.args)])
        # a piece that holds at one point p only (x = p, or what an earlier x ≠ p leaves):
        # its derivative is the neighbouring piece's derivative's limit at p, not that of
        # its own value (sin(x)/x at x ≠ 0, 1 at 0: f''(0) = -1/3, it was 0; SymPy #11402)
        pts = Base.inferencebarrier(_pw_point_pieces)(ex, x)::Vector{Tuple{Int,Sym,Int}}
        if !isempty(pts)
            args = copy(d.kind == FN && d.name === :piecewise ? d.args : Sym[])
            if !isempty(args)
                for (i, pnt, nb) in pts
                    v = try
                        Base.inferencebarrier(limit)(_diff(ex.args[2nb], x), x => pnt)
                    catch err
                        err isa ArgumentError || _isdivzero(err) || rethrow()
                        nothing
                    end
                    v isa Sym && !_isinfpt(v) && (args[2i] = v)
                end
                d = apply_function(:piecewise, args)
            end
        end
        return add(d, Base.inferencebarrier(_pw_jumps)(ex, x)::Sym)
    else
        rule = get(FUNCTION_RULES, ex.name, nothing)
        if rule === nothing && length(ex.args) == 1 && ex.args[1].kind != SYMBOL
            # an unknown function of an expression, by the chain rule: H(g)′ = H′(g) g′,
            # with H′(g) the derivative at a point, as H'(g) writes it
            a = ex.args[1]
            da = _diff(a, x)
            iszero(da) && return ZERO
            return mul(SymDerivative(SymFunction(ex.name), 1)(a), da)
        end
        if rule === nothing && length(ex.args) >= 2 && !_isderivat(ex) && !(ex.name in _NO_CHAIN)
            # an unknown function of several arguments: Σ ∂ᵢf(args) ∂argsᵢ/∂x, with ∂ᵢf at
            # the point the derivative in slot i at argsᵢ, Derivative(f(…, t, …), t, argsᵢ)
            # for a dummy t that occurs nowhere else
            t = _fresh_dummy(ex)
            terms = Sym[]
            for i in eachindex(ex.args)
                da = _diff(ex.args[i], x)
                iszero(da) && continue
                ai = ex.args[i]
                slot = Sym[j == i ? t : ex.args[j] for j in eachindex(ex.args)]
                Fi = apply_function(ex.name, slot)
                Di = ai.kind == SYMBOL && !any(j -> j != i && has(ex.args[j], ai), eachindex(ex.args)) ?
                     _mkfn_node(:Derivative, Sym[apply_function(ex.name, ex.args), ai]) :
                     apply_function(:Derivative, Sym[Fi, t, ai])
                push!(terms, mul(Di, da))
            end
            return isempty(terms) ? ZERO : _add_many(terms)
        end
        # log|u| of a real u (no i in it), x real: u'/u, as for log u (u u'/|u|², from |u|'s
        # rule, left integrate's log|x| answers to differentiate to x/|x|², not 1/x)
        if ex.name === :log && length(ex.args) == 1 && ex.args[1].kind == FN && ex.args[1].name === :abs &&
           length(ex.args[1].args) == 1 && !_has_imag_unit(ex.args[1].args[1])
            u = ex.args[1].args[1]
            du = _diff(u, x)
            return iszero(du) ? ZERO : du / u
        end
        # |u| of a complex-valued u (an i in it), x real: d|u|/dx = Re(conj(u) u')/|u|, not
        # u u'/|u|, which holds for real u only (SymPy #4757)
        if ex.name === :abs && length(ex.args) == 1 && _has_imag_unit(ex.args[1])
            u = ex.args[1]
            du = _diff(u, x)
            iszero(du) && return ZERO
            return Base.inferencebarrier(_diff_complex_abs)(ex, x, u, du)::Sym
        end
        terms = Sym[]
        for i in eachindex(ex.args)
            da = _diff(ex.args[i], x)
            iszero(da) && continue
            (rule === nothing || rule.diff === nothing) && return _derivative_node(ex, x)
            d = rule.diff(ex.args, i)
            d === nothing && return _mkfn_node(:Derivative, Sym[ex, x])   # no closed form
            push!(terms, mul(d::Sym, da))
        end
        return _add_many(terms)
    end
end

# an i in e (also as the factor (-1)^(1/2) of a product, which has() does not see)
_has_imag_unit(e::Sym) = _has_node(e, t -> _eq(t, IM) || (t.kind == MUL && any(i -> _eq(t.args[i]^t.exps[i], IM), eachindex(t.args))) ||
                                          (t.kind == ADD && any(a -> _eq(a, IM), t.args)))
