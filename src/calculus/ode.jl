
# Ordinary differential equations: SymJ.dsolve.
#
# The equation is read as F(x, y, y', …, y⁽ⁿ⁾) = 0 with placeholders Y₀, …, Yₙ for the
# derivatives, and the methods are tried in turn:
#
# - a missing y (and its lower derivatives): v = y⁽ʲ⁾ solved, then integrated j times;
# - linear (F affine in the Yₖ): first order by an integrating factor; constant
#   coefficients by the roots of the characteristic polynomial, a particular solution by
#   undetermined coefficients or variation of parameters; Cauchy–Euler through x = eᵗ;
#   second order: Kummer's and Gauss's hypergeometric equations (a polynomial solution
#   and reduction of order, or ₁F₁ and ₂F₁), Bessel's, Airy's and Whittaker's through
#   the normal form;
# - first order, y' = f(x, y): separable, Bernoulli, exact (or with an integrating factor
#   in x or in y alone), homogeneous (f a function of y/x), Riccati (made linear, or
#   from a particular solution), Abel (cubic in y, or of the second kind, with a constant
#   invariant), Riccati or Abel in x(y); else a Lie point symmetry (ξ, η), whose integrating
#   factor 1/(η - f ξ) makes it exact, or whose canonical coordinates (r, s) make it
#   ds/dr = F(r); else a scaling symmetry, u = y/xᵏ;
# - autonomous, y'' = f(y, y'): p = y' as a function of y, then ∫ dy/p = x + C₂;
# - else second order with a Lie point symmetry: v = ds/dr in canonical coordinates is of
#   first order, s = ∫ v dr + C₂.
#
# With `series = n`, a series solution instead ("series solutions", at the end); with
# method = :laplace, or heaviside or dirac on the right side, Laplace transforms
# (laplace.jl).
#
# Systems, linear with constant coefficients, are at the end ("systems").
#
# A solution is explicit, y = S(x, C₁, …), or implicit, φ(x, y) = C₁. It is checked by
# substitution: symbolically, else numerically at a few points.

# g(x) h(y, y′, …) = 0 is h = 0 where g ≠ 0: factors free of the unknown function divided
# out (x(u″ + u) = 0; SymPy #17397)
function _ode_drop_factors(eq::Relation, yx::Sym)
    g = eq.lhs - eq.rhs
    f = g.kind == MUL ? g : (try factor(g) catch err; err isa InterruptException && rethrow(); g end)
    f.kind == MUL || return eq
    # (an exponential with y in it, never 0, is dropped too: e^(-2λ)(λ'² - λ'' - 2λ'/r) = 0;
    # SymPy #5279)
    isexp(b, q) = (_eq(b, E) && has(q, yx)) || (b.kind == POW && _eq(b.args[1], E) && has(b, yx))
    keep = [(b, q) for (b, q) in zip(f.args, f.exps) if has(b, yx) && !isexp(b, q)]
    # (only polynomial factors dropped: exp(-t) taken out of a Laplace problem left a worse one)
    all(((b, q),) -> has(b, yx) || isexp(b, q) || (_ispoly_in_all(b) && q.kind == NUMBER), zip(f.args, f.exps)) || return eq
    (length(keep) == length(f.args) && isone(f.num)) && return eq
    length(keep) == 1 && _isone(keep[1][2]) || return eq
    keep[1][1] ~ 0
end

# the factors with y in them of g = 0, when there are two or more (each once), else nothing
function _ode_y_factors(eq::Relation, yx::Sym)
    g = eq.lhs - eq.rhs
    f = g.kind == MUL ? g : (try factor(g) catch err; err isa InterruptException && rethrow(); g end)
    f.kind == MUL || return nothing
    fs = [b for (b, q) in zip(f.args, f.exps) if has(b, yx) && q.kind == NUMBER && q.num > N0]
    length(fs) >= 2 || return nothing
    # (a factor's own power of y, y·y″, is a factor; one that is a power of a call of
    # another function is left to the methods)
    fs
end

# y' - rᵢ for the roots rᵢ of eq as a polynomial of degree ≥ 2 in y' (y' only, as a
# first derivative); nothing otherwise
function _ode_derivative_roots(eq::Relation, yx::Sym)::Union{Nothing,Vector{Sym}}
    (yx.kind == FN && length(yx.args) == 1 && _isnamed(yx.args[1])) || return nothing
    x = yx.args[1]
    D = diff(yx, x)
    g = expand(eq.lhs - eq.rhs)
    p = Sym(:_ode_p)
    h = subs(g, D => p)
    # (no other derivative left, y' really replaced)
    (has(h, p) && !_hasfn(h, :Derivative)) || return nothing
    P = try Poly{Sym}(h, [p]) catch; return nothing end
    degree(P, p) >= 2 || return nothing
    rs = try _solve_eq(h ~ 0, p) catch err; err isa ArgumentError || rethrow(); return nothing end
    (rs isa AbstractVector && !(rs isa Cases) && !isempty(rs)) || return nothing
    Sym[D - r for r in rs]
end

# the solutions of each factor = 0: a vector of equations, those of one factor first
function _dsolve_factors(fs::Vector{Sym}, yx::Sym)
    out = Relation[]
    for b in fs
        rs = if _hasfn(b, :Derivative)
            dsolve(b ~ 0, yx)
        else                                     # no derivative: y itself, y = value
            vs = solve(b ~ 0, yx)
            vs isa AbstractVector && !(vs isa Cases) || throw(ArgumentError("dsolve: no method for the factor $b = 0"))
            [yx ~ v for v in vs]
        end
        for r in (rs isa AbstractVector ? rs : [rs])
            any(q -> q == r, out) || push!(out, r)
        end
    end
    out
end

"""
    SymJ.dsolve(eq, y(x), ics...; assume = nothing)

Solve the ordinary differential equation `eq` (an equation, written with `~`) for the
function `y(x)`. Derivatives are written `diff(y(x), x)` or `y'(x)`. The result is an
equation: `y(x) ~ S` with constants `C1, C2, …` (one for each order), or an implicit
solution `φ(x, y(x)) ~ C1` when `y` cannot be solved for. An implicit solution quadratic
in `y` gives a vector, one equation for each branch: `y'(x) ~ (1 - x)/y(x)` gives
`y(x) ~ ±sqrt(C1 + 2x - x^2)`. An equation that factors, with `y` in two or more factors
(`y'(x) (y''(x) + 1) ~ 0`), gives the solutions of each factor, a vector of equations.

A first-order equation nonlinear in `y'` gives a vector: the general solutions, then
the singular solutions (from `F = 0` and `∂F/∂y' = 0`, those that solve the equation and
are no member of the general solution; `y'^2 + y^2 ~ 1` gives `±sin(x + C1)` and `±1`).
Clairaut's `y = x y' + f(y')` gives the lines `C1 x + f(C1)` and the envelope; d'Alembert's
`y = x g(y') + f(y')` and `x = h(y')` are solved in the parameter `p = y'`, a
[`SymJ.ParametricSolution`](@ref) `{x = X(p), y(x) = Y(p); p}` unless `p` can be
eliminated simply; otherwise each branch `y' = rᵢ(x, y)` is solved. `y' = f(ax + by + c)`
is separable in `u = ax + by + c`. With `y(a) => b`, the solutions through the point.

Initial conditions are pairs, one for each order: `y(0) => 1, y'(0) => 0`. They fix the
constants.

With assumptions (`assume = (k ≫ 0, m ≫ 0)`, an [`Assumptions`](@ref), or inside
[`assuming`](@ref)), a characteristic root they show to be complex gives cosines and
sines: `y'' = -(k/m) y` is `C1 cos(√(km) x/m) + C2 sin(√(km) x/m)` with `k, m > 0`, and
`C1 exp(-√(-km) x/m) + C2 exp(√(-km) x/m)` without.

An autonomous equation `y'' = f(y, y')` whose `y'` has several branches (`y' =
±sqrt(…)`, as for `y'' = -sin(y)`) gives a vector of solutions, one for each branch;
with initial conditions, the branch through them (`∫ᵥʸ dy/y' = x - a`, a definite
`Integral(f, (y, v, y(x)))`, when the integral has no closed form).

With `method = :laplace`, a linear equation with constant coefficients is solved by
Laplace transforms ([`SymJ.laplace_transform`](@ref)); this is the method used, without
asking, when the right side has [`SymJ.heaviside`](@ref) or [`SymJ.dirac`](@ref). The
initial conditions (constants for those not given) are at one point, and the solution
holds from there on.

With `series = n`, the solution is a series about `x0` (the point of the initial
conditions, else `0`) with error `O((x - x0)^n)`, returned as the truncated sum. At an
ordinary point it is the Taylor series, for any equation that can be solved for its
highest derivative, nonlinear ones included; a linear one is grouped by constant,
`C1*(…) + C2*(…)`. At a regular singular point of a second-order linear homogeneous
equation it is the Frobenius series, with a `log` term when the indicial roots are equal
or an integer apart.

Methods: first order linear, separable, Bernoulli, exact (with an integrating factor in
`x` or `y` alone), homogeneous, Riccati, Abel (`y' = f₃y³ + f₂y² + f₁y + f₀`, or
`(y + g) y' = f₂y² + f₁y + f₀` through `y + g = 1/u`, when the invariant `Φ` of the
canonical form `dz/dξ = z³ + Φ` is constant: `y' = y³ + y + e^(3x)` is
`∫ dz/(z³ + 1) = e^(2x)/2 + C1`, `z = e^(-x) y`), Riccati or Abel in `x(y)` (`y' = 1/(x² + y)`,
in Airy functions of `-y`), and else a Lie point symmetry (from
[`SymJ.infinitesimals`](@ref); its integrating factor `1/(η - f ξ)`, or its canonical
coordinates `r`, `s`, in which the equation is `ds/dr = F(r)`: `s - ∫ F dr = C1`, a
definite `Integral` from a point when `∫ F` has no closed form; local, on one branch of
`r = R`: `y' = y²/(sin(y - x) - x² + 2xy)` is `-1/y - ∫₁^(y-x) dr/(r² - sin r) = C1`), or a
scaling symmetry (`f(λx, λᵏy) = λ^(k-1) f`, separable in `u = y/xᵏ`: `y' = y⁴ + x^(-4/3)` is
`∫₀^(x^(1/3) y) du/(u⁴ + u/3 + 1) - log(x) = C1`); linear with constant coefficients, of any order
(undetermined coefficients, else variation of parameters, for the right side);
Cauchy–Euler; Bessel's equation `x²y'' + xy' + (α²x² - ν²)y = 0` (`C1 besselj(ν, αx) +
C2 bessely(ν, αx)`) and the second-order homogeneous equations that reduce to it or to
Airy's: `y = e^(-∫p/2) v` turns `y'' + p y' + q y = 0` into `v'' + I v = 0`, and `I = A xᵐ
+ B/x²` gives `√x Z_ν(β x^γ)`, `I = A e^(λx) + B` gives `Z_ν(β e^(λx/2))` (`Z` is `besselj`
and `bessely`, or `besseli` and `besselk` when `A < 0`; elementary for half-integer `ν`:
`x y'' + y' + y = 0` is `C1 besselj(0, 2√x) + C2 bessely(0, 2√x)`), `I` linear in `x` gives
`airyai` and `airybi` (also Riccati equations made linear: `y' = x + y²`), and
`I = A + B/x + D/x²` Whittaker's functions (in `_₁F₁`); hypergeometric equations,
`a₂ y'' + a₁ y' + a₀ y = 0` with `a₀` constant, `a₁` linear and `a₂` linear (Kummer's,
`x y'' + (b - x) y' - a y = 0`: `C1 ₁F₁(a, b, x) + C2 x^(1-b) ₁F₁(a - b + 1, 2 - b, x)`),
constant (Hermite's) or quadratic with two roots (Gauss's, `₂F₁`), after a linear change
of variable: a polynomial solution when the series terminates (Legendre's, Laguerre's,
Hermite's, Chebyshev's polynomials) and the second by reduction of order when that is
elementary (Legendre's `Q₆` in logarithms), else the two hypergeometric solutions; when
they coincide (`b` or `c` an integer), only reduction of order (Legendre's equation for
`ν = 1/3` has no method: no Kummer `U` or Legendre `Q`); equations
without `y` (reduced to a lower order); second order without
`x` (autonomous: `p = y'` as a function of `y`); else a Lie point symmetry of a second-order
equation `y'' = ω(x, y, y')` (`ξ`, `η` polynomials of degree at most 2 in `x` and `y`), whose
canonical coordinates `r`, `s` reduce it to a first-order equation for `v = ds/dr`:
`x²y y'' = (y - xy')²` is `y = C2 x e^(C1/x)`, `y'' + y'/x + eʸ = 0` gives two implicit
solutions, one for each sign of `v`. Integrals are done by
the RischIntegrate extension when it is loaded (an unevaluated `Integral` otherwise, or
when there is no elementary antiderivative).

Not exported.

```julia
@syms x y()
SymJ.dsolve(y'(x) ~ y(x), y(x))                          # y(x) ~ C1*exp(x)
SymJ.dsolve(y''(x) + y(x) ~ 0, y(x), y(0) => 0, y'(0) => 1)   # y(x) ~ sin(x)
SymJ.dsolve(y'(x) ~ x * y(x)^2, y(x))                    # y(x) ~ -2/(x^2 + 2C1)
SymJ.dsolve(x^2 * y''(x) - 2y(x) ~ 0, y(x))              # y(x) ~ C1/x + C2*x^2
SymJ.dsolve(y''(x) - x * y(x) ~ 0, y(x); series = 6)      # C1*(1 + x^3/6) + C2*(x + x^4/12)
```

    SymJ.dsolve([eq₁, eq₂, …], [y₁(t), y₂(t), …], ics...; assume = nothing)

A system of linear equations with constant coefficients, of any order. When the highest
derivatives can't be solved for, a differential-algebraic system: an unknown may appear
without derivatives (`I_C + I_L = I`), and a combination of the equations free of the
highest derivatives, `G = 0`, is differentiated in place of one of them until they can be
(Luenberger's shuffle), `G = 0` fixing constants (`A' = B - B' + c`, `A = B' + A' + d`
gives `A = C1 e^(t/2) + d`, `B = C1 e^(t/2) - c`); inconsistent or dependent equations
are an error. The result is a vector of equations, with as many constants as the
unknowns' orders add up to (fewer for a differential-algebraic system); the initial
conditions fix them, one for each unknown and each order below its highest (at least as
many as the constants for a differential-algebraic system, the others checked against
the solution). A right side `F(t)` is integrated in
closed form when it is made of polynomials, exponentials, sines and cosines. With
`assume`, as for one equation, eigenvalues the facts show complex give cosines and
sines (`v' = -k u` with `k ≫ 0`).

```julia
@syms t u() v()
SymJ.dsolve([u'(t) ~ v(t), v'(t) ~ -u(t)], [u(t), v(t)])
# [u(t) ~ C1*sin(t) + C2*cos(t), v(t) ~ C1*cos(t) - C2*sin(t)]
SymJ.dsolve([u'(t) ~ v(t), v'(t) ~ -u(t)], [u(t), v(t)], u(0) => 1, v(0) => 0)
# [u(t) ~ cos(t), v(t) ~ -sin(t)]
```
"""
function dsolve(eq::Relation, yx::Sym, ics::Pair...; series::Union{Nothing,Integer} = nothing, x0 = nothing,
                method::Symbol = :auto, assume = nothing)
    if assume !== nothing
        eq0 = eq                                 # (a new binding: a reassigned capture is boxed)
        return with(() -> dsolve(eq0, yx, ics...; series, x0, method), _ASSUMING => _assumptions(assume))
    end
    method in (:auto, :laplace) || throw(ArgumentError("dsolve: method is :auto or :laplace, not $method"))
    eq = _ode_drop_factors(eq, yx)
    # several factors with y in them: each factor's solutions (φ′(M + c φ″) = 0 lost φ = C
    # to a method dividing by φ′; SymPy #10043)
    if isempty(ics) && series === nothing && method === :auto
        fs = _ode_y_factors(eq, yx)
        fs === nothing || return _dsolve_factors(fs, yx)
        # a polynomial of degree ≥ 2 in y' alone (no higher derivative): y' = each root,
        # a first-order equation each (y'² = x³; SymPy #7093)
        # nonlinear in y' (first order): Clairaut, the branches of y', d'Alembert, x = h(y'),
        # parametric solutions, and the singular solutions
        rs = _ode_nonlinear_p(eq, yx)
        rs === nothing || return length(rs) == 1 ? rs[1] : rs
        fs = _ode_derivative_roots(eq, yx)
        fs === nothing || return _dsolve_factors(fs, yx)
    end
    P = _ode_parse(eq, yx)
    Cs = _ode_constants(P.n, eq)
    series === nothing || return yx ~ _ode_series(P, Cs, series, x0, [_ode_ic(p, P) for p in ics])
    # Laplace transforms: asked for, or a right side with heaviside or dirac
    if method === :laplace || (_hasfn(P.F, :heaviside) || _hasfn(P.F, :dirac))
        conds = [_ode_ic(p, P) for p in ics]
        isempty(ics) || length(ics) == P.n || throw(ArgumentError("dsolve: give $(P.n) initial condition$(P.n == 1 ? "" : "s"), one for each order"))
        S = try _ode_laplace(P, Cs, conds) catch err; err isa ArgumentError || rethrow(); nothing end
        if S !== nothing
            _ode_verified(P, :explicit, S, Cs) || throw(ArgumentError("dsolve: the solution found does not satisfy $(eq)"))
            return yx ~ S
        end
        method === :laplace && throw(ArgumentError("dsolve: no Laplace transform solution for $(eq) (linear, constant coefficients, transformable right side)"))
    end
    # initial values y(a) = c, y'(a) = … = 0 with y ≡ c a solution (an equilibrium: y' =
    # log(y), y(1) = 1): that constant, which the general solution can miss
    if !isempty(ics) && length(ics) == P.n
        c = _ode_equilibrium(P, [_ode_ic(p, P) for p in ics])
        c === nothing || return yx ~ c
    end
    # first order, nonlinear in y', y(a) = b: the general solutions (C from it) and the
    # singular ones through the point (y'² + y² = 1, y(0) = 0: ±sin x)
    if length(ics) == 1 && P.n == 1 && has(diff(P.F, P.ys[2]), P.ys[2])
        (o, a, b) = _ode_ic(ics[1], P)
        rs = o == 0 ? _ode_nonlinear_p(eq, yx) : nothing
        if rs !== nothing
            T = _ode_fit_point(rs, P, Cs[1], a, b)
            isempty(T) || return length(T) == 1 ? T[1] : T
        end
    end
    sol = _ode_solve(P, Cs)
    if (sol === nothing || sol[1] === :several) && !isempty(ics)
        # an autonomous equation with several branches of y': the constants and the
        # branch from the initial conditions
        length(ics) == P.n || throw(ArgumentError("dsolve: give $(P.n) initial condition$(P.n == 1 ? "" : "s"), one for each order"))
        bs = _ode_auto_branches(P, Cs; conds = [_ode_ic(p, P) for p in ics])
        if bs !== nothing
            rs = [k === :explicit ? (yx ~ S_) : (subs(S_, P.ys[1] => yx) ~ c_) for (k, S_, c_) in bs if _ode_verified(P, k, S_, Cs)]
            isempty(rs) && throw(ArgumentError("dsolve: the solution found does not satisfy $(eq)"))
            return length(rs) == 1 ? rs[1] : rs
        end
    end
    sol === nothing && throw(ArgumentError("dsolve: no method for $(eq)"))
    if sol[1] === :several                       # one solution for each branch
        rs = Relation[]
        for (k, S_) in sol[2]
            k === :explicit && (S_ = _ode_absorb(S_, Cs, P.x))
            _ode_verified(P, k, S_, Cs) || throw(ArgumentError("dsolve: the solution found does not satisfy $(eq)"))
            push!(rs, k === :explicit ? (yx ~ S_) : (subs(S_, P.ys[1] => yx) ~ Cs[P.n]))
        end
        return rs
    end
    kind, S = sol
    kind === :explicit && (S = _ode_absorb(S, Cs, P.x))
    _ode_verified(P, kind, S, Cs) || throw(ArgumentError("dsolve: the solution found does not satisfy $(eq)"))
    c = Cs[P.n]                                  # an implicit solution is φ = c
    if !isempty(ics)
        length(ics) == P.n || throw(ArgumentError("dsolve: give $(P.n) initial condition$(P.n == 1 ? "" : "s"), one for each order"))
        conds = [_ode_ic(p, P) for p in ics]
        r = try
            _ode_ics(P, kind, S, Cs, conds)
        catch err
            err isa ArgumentError || rethrow()
            # an autonomous equation's explicit solution can give a nonlinear system for
            # the constants; its implicit form, ∫ dy/p(y) - x = C₂, a simpler one
            alt = kind === :explicit ? (try _ode_autonomous(P, Cs; implicit = true) catch; nothing end) : nothing
            alt === nothing || alt[1] !== :implicit || !_ode_verified(P, alt..., Cs) ? rethrow() :
                _ode_ics(P, alt..., Cs, conds)
        end
        kind, S, c = r
        if kind === :several
            # the candidates that solve the equation on both sides of the initial point
            # ((x/2 - 1)² meets f(0) = 1 but not f′ = √f near 0; SymPy #16880)
            a1, eq1 = conds[1][2], eq
            T = [t for t in S if _ode_holds_near(eq1, yx, P.x, t, a1)]
            isempty(T) && throw(ArgumentError("dsolve: no solution satisfies the initial conditions"))
            length(T) == 1 || return [yx ~ t for t in T]
            kind, S = :explicit, T[1]
        end
    end
    if kind === :implicit && isempty(ics) && P.n == 1
        bs = _ode_quadratic_branches(P, S, c, Cs)
        bs === nothing || return [yx ~ b for b in bs]
    end
    kind === :explicit ? (yx ~ S) : (subs(S, P.ys[1] => yx) ~ c)
end

# does y = t solve eq at a ± 1/100 (numerically)?
function _ode_holds_near(eq::Relation, yx::Sym, x::Sym, t::Sym, a::Sym)
    F = SymFunction(yx.name)
    r = try subs(eq.lhs - eq.rhs, F => (z -> subs(t, x => z))) catch err; err isa InterruptException && rethrow(); return true end
    for δ in (Sym(1 // 100), Sym(-1 // 100))
        v = try _evalc(subs(r, x => a + δ)) catch; continue end
        (isfinite(v) && abs(v) > 1e-9) && return false
    end
    true
end

# an implicit solution φ = C quadratic in y: its two branches y = …, each a solution
function _ode_quadratic_branches(P, S::Sym, c::Sym, Cs)
    Y0 = P.ys[1]
    d2 = diff(S, Y0, 2)
    (iszero(d2) || has(d2, Y0)) && return nothing
    ys = try _solve_generic(S ~ c, Y0) catch; return nothing end
    (ys isa AbstractVector && length(ys) == 2) || return nothing
    bs = [_ode_absorb(_ode_tidy(y), Cs, P.x) for y in ys]
    all(b -> _ode_verified(P, :explicit, b, Cs), bs) ? bs : nothing
end
dsolve(eq, yx::Sym, ics::Pair...) = throw(ArgumentError("dsolve: give an equation, `lhs ~ rhs`"))

struct _ODE
    F::Sym              # the equation, F = 0, in the placeholders
    ys::Vector{Sym}     # Y₀ = y(x), Y₁ = y'(x), …
    x::Sym
    yx::Sym
    n::Int              # the order
end

# _ode_parse's: e = y⁽ᵒ⁾(x): o, else nothing
# (nothing, not false, for another function: g'(x) is no y'; SymPy #13691)
_ode_parse_order(yx, x, e) = _eq(e, yx) ? 0 :
           (e.kind == FN && e.name === :Derivative && length(e.args) == 2 && _eq(e.args[2], x)) ?
           (o = _ode_parse_order(yx, x, e.args[1]); o === nothing ? nothing : o + 1) : nothing

# _ode_parse's: the derivatives of y in e, recorded in ders
function _ode_parse_walk(ders, yx, x, e)
    o = e.kind == FN ? _ode_parse_order(yx, x, e) : nothing
    if o isa Int
        ders[e] = o
        return
    end
    for a in e.args; _ode_parse_walk(ders, yx, x, a); end
    for a in e.exps; _ode_parse_walk(ders, yx, x, a); end
end

function _ode_parse(eq::Relation, yx::Sym)
    (yx.kind == FN && length(yx.args) == 1 && yx.args[1].kind == SYMBOL) ||
        throw(ArgumentError("dsolve: the unknown is a function of one symbol, y(x); got $yx"))
    x = yx.args[1]
    F = lhs(eq) - rhs(eq)
    ders = Dict{Sym,Int}()
    _ode_parse_walk(ders, yx, x, F)
    isempty(ders) && throw(ArgumentError("dsolve: $yx does not appear in $eq"))
    n = maximum(values(ders))
    n >= 1 || throw(ArgumentError("dsolve: no derivative of $yx in $eq"))
    ys = [Sym(Symbol("_ode_y", k)) for k in 0:n]
    Fs = subs(F, (d => ys[o + 1] for (d, o) in ders)...)
    _hasfn(Fs, yx.name) && throw(ArgumentError("dsolve: $(yx.name) appears other than as $yx and its derivatives"))
    _ODE(Fs, ys, x, yx, n)
end

# C1, …, Cn, skipping names in eq (or in the equations)
_ode_constants(n::Int, eq::Relation) = _ode_constants(n, [eq])
function _ode_constants(n::Int, eqs::AbstractVector)
    used = Set(s.name for eq in eqs for s in free_symbols(lhs(eq) - rhs(eq)))
    # and the names of functions (an unknown C1(t) and a constant C1; SymPy #15056)
    for eq in eqs
        _replace_walk(lhs(eq) - rhs(eq)) do t
            t.kind == FN && push!(used, t.name)
            nothing
        end
    end
    out = Sym[]
    i = 1
    while length(out) < n
        nm = Symbol("C", i)
        nm in used || push!(out, Sym(nm))
        i += 1
    end
    out
end

# the residual of a solution: explicit y = S, or implicit φ = C (y' = -φₓ/φ_y, and the
# higher derivatives by differentiating along the curve)
function _ode_residual(P::_ODE, kind::Symbol, S::Sym)
    if kind === :explicit
        return subs(P.F, (P.ys[k + 1] => diff(S, P.x, k) for k in 0:P.n)...)
    end
    subs(P.F, (P.ys[k + 1] => d for (k, d) in enumerate(_ode_implicit_derivs(P, S)))...)
end

# y', …, y⁽ⁿ⁾ on the curve φ(x, y) = C, as functions of x and y
function _ode_implicit_derivs(P::_ODE, S::Sym)
    x, Y0 = P.x, P.ys[1]
    yp = _ode_tidy(-diff(S, x) / diff(S, Y0))
    ds = [yp]
    for _ in 2:P.n
        push!(ds, _ode_tidy(diff(ds[end], x) + yp * diff(ds[end], Y0)))
    end
    ds
end

function _ode_verified(P::_ODE, kind::Symbol, S::Sym, Cs)
    r = _ode_residual(P, kind, S)
    z = try simplify(r) catch; r end
    iszero(z) && return true
    vars = free_symbols(r)
    ok = _ode_numzero(r, vars)
    ok === nothing ? true : ok          # no numeric value (an unevaluated integral): accepted
end

# r at a few rational points: true if ≈ 0 at all, false if clearly not, nothing if no
# point gives a value
function _ode_numzero(r::Sym, vars)
    seen = false
    for t in 1:3
        vals = [v => Sym((7i + 5t) // (3 + i + t)) for (i, v) in enumerate(vars)]
        v = try _evalc(isempty(vals) ? r : subs(r, vals...)) catch; continue end
        (v isa Number && isfinite(v)) || continue
        seen = true
        # (relative to the terms' sizes: I₀(eˣ) is 10⁷ at x = 3; y'' = e^(2x) y)
        sc = try sum(t -> abs(_evalc(isempty(vals) ? t : subs(t, vals...))), _terms(r)) catch; 1.0 end
        abs(v) < 1e-8 * max(1.0, isfinite(sc) ? sc : 1.0) || return false
    end
    seen ? true : nothing
end

## solving

function _ode_solve(P::_ODE, Cs)
    for m in (_ode_reduce, _ode_linear, _ode_clairaut, _ode_first_order, _ode_autonomous, _ode_lie2)
        r = try m(P, Cs) catch err; err isa InterruptException && rethrow(); nothing end
        r === nothing || return r
    end
    nothing
end

# exp(a + c log(u)) = u^c exp(a), and the solution simplified where smaller
function _ode_tidy(e::Sym)::Sym
    e = _ode_signs(_explog(_empty_integrals(e)))
    # (a large solution is left as it is: simplify's gcds on a circuit's constants in five
    # parameters did not finish on Julia 1.13; SymPy #16125)
    _nodes(e) > 600 && return e
    s = try simplify(e) catch; e end
    _nodes(s) <= _nodes(e) ? s : e
end
# a product's sums with every coefficient negative, to an odd power, negated with it:
# -u/(-v - 1) is u/(v + 1)
function _ode_signs(e::Sym)
    e.kind == MUL || return e
    neg(b, p) = b.kind == ADD && b.num <= 0 && all(<(0), b.coefs) && p.kind == NUMBER && _isint(p.num) && isodd(_toint(p.num))
    count(i -> neg(e.args[i], e.exps[i]), eachindex(e.args)) > 0 || return e
    Sym(e.num) * prod((neg(b, p) ? (-b)^p * (-1) : b^p for (b, p) in zip(e.args, e.exps)); init = ONE)
end
function _explog(e::Sym)
    isempty(e.args) && return e
    e.kind == POW && _eq(e.args[1], E) && return _explog_exp(e.args[2])
    e.kind == MUL && return Sym(e.num) * prod((_eq(b, E) ? _explog_exp(p) : _explog(b)^_explog(p) for (b, p) in zip(e.args, e.exps)); init = ONE)
    _rebuild_node(e, Sym[_explog(a) for a in e.args])
end
function _explog_exp(p::Sym)
    begin
        u = _explog(p)
        terms = u.kind == ADD ? [(Sym(c), t) for (c, t) in zip(u.coefs, u.args)] : [(ONE, u)]
        num = u.kind == ADD ? Sym(u.num) : ZERO
        out, rest = ONE, num
        for (c, t) in terms
            l = t.kind == MUL && length(t.args) == 1 && _eq(t.exps[1], ONE) ? (Sym(t.num), t.args[1]) : (ONE, t)
            if l[2].kind == FN && l[2].name === :log && length(l[2].args) == 1
                out *= l[2].args[1]^(c * l[1])
            else
                rest += c * t
            end
        end
        return out * exp(rest)
    end
end

# a solution with its constants absorbed, where C appears once: k*C (k a number) is C,
# and e^C (in an exponent) is C. Given x, C in several exponents, each k*C + (free of C)
# with one k free of x, is C as well: e^(kC) is C
function _ode_absorb(S::Sym, Cs, x = nothing)
    for C in Cs
        x === nothing || _ode_count(S, C) == 1 || (S = _ode_absorb_exp(S, C, x))
        _ode_count(S, C) == 1 || continue
        k = _ode_ccoef(S, C)
        k === nothing || isone(k) || (S = subs(S, C => C / Sym(k)))
        if _ode_inexp(S, C)
            T = _explog(subs(S, C => log(C)))
            _ode_count(T, C) == 1 && !_ode_haslog(T, C) && (S = _ode_tidy(T))
        end
    end
    S
end
function _ode_absorb_exp(S::Sym, C::Sym, x::Sym)
    ks = Sym[]
    (_ode_expcoefs!(ks, S, C) && !isempty(ks)) || return S
    k = ks[1]
    (has(k, x) || iszero(k) || !all(kk -> iszero(_ode_tidy(kk - k)), ks)) && return S
    T = _ode_tidy(_explog(_ode_expandexp(subs(S, C => log(C) / k))))
    _ode_haslog(T, C) ? S : T
end
# the exponents of e expanded, so e^((log(C)/k + x) k) is C e^(k x)
function _ode_expandexp(e::Sym)
    isempty(e.args) && return e
    e.kind == POW && _eq(e.args[1], E) && return exp(expand(e.args[2]))
    e.kind == MUL && return Sym(e.num) * prod((_eq(b, E) ? exp(expand(p)) : _ode_expandexp(b)^p for (b, p) in zip(e.args, e.exps)); init = ONE)
    _rebuild_node(e, Sym[_ode_expandexp(a) for a in e.args])
end
# the coefficients k of C in the exponents of e that have it, each linear in C; false
# where C is elsewhere
function _ode_expcoefs!(ks, e::Sym, C::Sym)
    _eq(e, C) && return false
    function expo!(p)
        has(p, C) || return true
        k = diff(p, C)
        has(k, C) && return false
        push!(ks, k)
        true
    end
    if e.kind == POW && _eq(e.args[1], E)
        return expo!(e.args[2])
    elseif e.kind == MUL
        for (b, p) in zip(e.args, e.exps)
            _eq(b, E) ? (expo!(p) || return false) : (_ode_expcoefs!(ks, b, C) && _ode_expcoefs!(ks, p, C) || return false)
        end
        return true
    end
    all(a -> _ode_expcoefs!(ks, a, C), e.args) && all(a -> _ode_expcoefs!(ks, a, C), e.exps)
end
_ode_count(e::Sym, C::Sym)::Int = _eq(e, C) ? 1 : sum(a -> _ode_count(a, C), e.args; init = 0) + sum(a -> _ode_count(a, C), e.exps; init = 0)
function _ode_ccoef(e::Sym, C::Sym)
    if e.kind == ADD
        for (c, t) in zip(e.coefs, e.args)
            (_eq(t, C) || (t.kind == MUL && any(i -> _eq(t.args[i], C) && _eq(t.exps[i], ONE), eachindex(t.args)))) && return c
        end
    elseif e.kind == MUL && length(e.args) == 1 && _eq(e.args[1], C) && _eq(e.exps[1], ONE)
        return e.num
    end
    for a in Iterators.flatten((e.args, e.exps))
        k = _ode_ccoef(a, C)
        k === nothing || return k
    end
    nothing
end
_ode_inexp(e::Sym, C::Sym) = (e.kind == POW && _eq(e.args[1], E) && has(e.args[2], C)) ||
    (e.kind == MUL && any(i -> _eq(e.args[i], E) && has(e.exps[i], C), eachindex(e.args))) ||
    any(a -> _ode_inexp(a, C), e.args) || any(a -> _ode_inexp(a, C), e.exps)
_ode_haslog(e::Sym, C::Sym) = (e.kind == FN && e.name === :log && has(e.args[1], C)) ||
    any(a -> _ode_haslog(a, C), e.args) || any(a -> _ode_haslog(a, C), e.exps)

# y missing: v = y⁽ʲ⁾, the equation of order n - j in v solved, then v integrated j times
function _ode_reduce(P::_ODE, Cs)
    j = findfirst(k -> has(P.F, P.ys[k + 1]), 0:P.n) - 1
    j == 0 && return nothing
    j == P.n && return _ode_integrate_only(P, Cs)
    m = P.n - j
    Q = _ODE(subs(P.F, (P.ys[k + 1] => P.ys[k - j + 1] for k in j:P.n)...), P.ys[1:(m + 1)], P.x, P.yx, m)
    sol = _ode_solve(Q, Cs[1:m])
    (sol === nothing || sol[1] === :several) && return nothing
    kind, v = sol
    if kind !== :explicit
        vs = try _solve_generic(v ~ Cs[1], Q.ys[1]) catch; Sym[] end
        length(vs) == 1 || return nothing
        v = vs[1]
    end
    for i in 1:j
        v = _integrate(v, P.x) + Cs[m + i]
    end
    (:explicit, _ode_tidy(v))
end

# y⁽ⁿ⁾ = f(x): integrated n times
function _ode_integrate_only(P::_ODE, Cs)
    Yn = P.ys[end]
    a = diff(P.F, Yn)
    has(a, Yn) && return nothing
    f = -subs(P.F, Yn => ZERO) / a
    has(f, Yn) && return nothing
    v = _ode_tidy(f)
    for i in 1:P.n
        v = _integrate(v, P.x) + Cs[i]
    end
    (:explicit, _ode_tidy(v))
end

## linear equations

# the coefficients aₖ of a linear equation Σ aₖ y⁽ᵏ⁾ = g, and g; nothing if not linear
function _ode_linear_coefs(P::_ODE)
    a = Sym[diff(P.F, Y) for Y in P.ys]
    any(c -> any(Y -> has(c, Y), P.ys), a) && return nothing
    g = -subs(P.F, (Y => ZERO for Y in P.ys)...)
    a, g
end

function _ode_linear(P::_ODE, Cs)
    lc = _ode_linear_coefs(P)
    lc === nothing && return nothing
    a, g = lc
    x = P.x
    if P.n == 1                                    # y' + p y = q: integrating factor
        p, q = _ode_tidy(a[1] / a[2]), _ode_tidy(g / a[2])
        μ = _ode_tidy(exp(_integrate(p, x)))
        S = (_integrate(_ode_tidy(μ * q), x) + Cs[1]) / μ
        return (:explicit, _ode_tidy(S))
    end
    if all(c -> !has(c, x), a)                     # constant coefficients
        return (:explicit, _ode_constcoeff(a, g, x, Cs))
    end
    # Cauchy–Euler: aₖ = cₖ xᵏ (up to a common factor), through x = eᵗ
    n = P.n
    cs = Sym[_ode_tidy(a[k + 1] * x^(n - k) / a[n + 1]) for k in 0:n]
    if any(c -> has(c, x), cs)
        r = _ode_exact_linear(P, a, g, Cs)
        r === nothing || return r
        r = n == 2 ? _ode_normal_form(a, g, x, Cs) : nothing
        r === nothing || return r
        # (Kummer's and Gauss's forms before the normal form's Bessel and Whittaker
        # reductions: ₁F₁(a, b, x) itself, not e^(-x/2) x^(b/2) M_{κ,μ}(x))
        r = n == 2 && iszero(g) ? _ode_hypergeometric(a, x, Cs) : nothing
        r === nothing || return r
        r = n == 2 && iszero(g) ? _ode_bessel(a, x, Cs) : nothing
        r === nothing || return r
        n == 2 && return _ode_reduction_of_order(a, g, x, Cs)
        return nothing
    end
    t = Sym(:_ode_t)
    # x^k y⁽ᵏ⁾ = θ(θ - 1)…(θ - k + 1) y, θ = d/dt: the coefficients of the polynomial in θ
    ρ = Sym(:_ode_r)
    q = expand(sum(cs[k + 1] * prod((ρ - i for i in 0:(k - 1)); init = ONE) for k in 0:n))
    b = Sym[_ode_coeff(q, ρ, k) for k in 0:n]
    G = _explog(subs(_ode_tidy(g * x^n / a[n + 1]), x => exp(t)))
    S = _ode_constcoeff(b, G, t, Cs)
    (:explicit, _ode_tidy(_explog(subs(S, t => log(x)))))
end

# y'' + p y' + q y = 0 through y = w v, w = e^(-∫p/2), to the normal form v'' + I v = 0,
# I = q - p²/4 - p'/2. With I = A xᵐ + B/x² (A, B, m constants, m ≠ -2): v = √x Z_ν(β x^γ),
# γ = (m + 2)/2, β = √A/|γ|, ν = √(1/4 - B)/|γ|, Z Bessel's J and Y, or I and K when A is
# negative (Bowman's form; Bessel's equation itself is A = α², B = 1/4 - ν²). For ν a half
# integer the Bessel functions are elementary (y'' + 3y'/(2x) + y/(4x³) = 0 is
# C1 sin(1/√x) + C2 cos(1/√x); SymPy #26275). With I linear in x: Airy functions.
function _ode_bessel(a::Vector{Sym}, x::Sym, Cs)
    p, q = _ode_tidy(a[2] / a[3]), _ode_tidy(a[1] / a[3])
    I = _ode_tidy(simplify(q - p^2 / 4 - diff(p, x) / 2))
    has(I, x) || return nothing
    w = _ode_tidy(exp(-_integrate(p, x) / 2))
    _hasfn(w, :Integral) && return nothing
    v = _ode_airy(I, x, Cs)
    v === nothing && (v = _ode_bessel_v(I, x, Cs))
    v === nothing && return _ode_whittaker(a, I, w, x, Cs)
    (:explicit, _ode_tidy(w * v))
end

# v'' + I v = 0, I = -(c x + d): v = C1 Ai(k x + d/k²) + C2 Bi(k x + d/k²), k = ∛c (real)
function _ode_airy(I::Sym, x::Sym, Cs)
    e = expand(I)
    P = try Poly{Sym}(e, [x]) catch; return nothing end
    degree(P, x) == 1 || return nothing
    c, d = -coeff(e, x, 1), -coeff(e, x, 0)
    (has(c, x) || has(d, x)) && return nothing
    k = c.kind == NUMBER && c.num < N0 ? -(-c)^(1 // 3) : c^(1 // 3)
    z = _ode_tidy(k * x + d / k^2)
    Cs[1] * apply_function(:airyai, Sym[z]) + Cs[2] * apply_function(:airybi, Sym[z])
end

# v'' + I v = 0 with I = A xᵐ + B/x² (v = √x Z_ν(s), s = β x^γ) or I = A e^(λx) + B
# (v = Z_ν(s), s = β e^(λx/2), β = 2√A/|λ|, ν = 2√(-B)/|λ|: y'' + e^(2x) y = 0 is
# J₀(eˣ), Y₀(eˣ))
function _ode_bessel_v(I::Sym, x::Sym, Cs)
    root(u) = u.kind == POW && _eq(u.args[2], Sym(2)) ? u.args[1] : _ode_tidy(sqrt(u))
    negative(u) = _holds(Relation(:lt, u, ZERO), something(_ASSUMING[], Assumptions())) === true
    e = expand(I)
    R = _add_many(t for t in _terms(e) if has(t, x))
    λ = _ode_tidy(simplify(diff(R, x) / R))
    if !has(λ, x) && !iszero(λ)                                   # R = A e^(λx)
        A = _ode_tidy(simplify(R / exp(λ * x)))
        B = _ode_tidy(e - R)
        (has(A, x) || has(B, x)) && return nothing
        g = _ode_tidy(abs(λ) / 2)
        modified = negative(A)
        β = _ode_tidy(root(modified ? -A : A) / g)
        ν = _ode_tidy(root(_ode_tidy(-B)) / g)
        s = β * exp(λ * x / 2)
        return _ode_bessel_pair(ν, s, ONE, exp(-λ * x / 4), modified, Cs)
    end
    J = expand(_ode_tidy(x^2 * I))
    R = _add_many(t for t in _terms(J) if has(t, x))
    B = _ode_tidy(J - R)
    has(B, x) && return nothing
    k = _ode_tidy(simplify(x * diff(R, x) / R))         # R = A xᵏ, k = m + 2
    (k.kind == NUMBER && !iszero(k)) || return nothing
    A = _ode_tidy(simplify(R / x^k))
    has(A, x) && return nothing
    γ = k / 2
    g = abs(γ)
    modified = negative(A)
    β = _ode_tidy(root(modified ? -A : A) / g)
    ν = _ode_tidy(root(_ode_tidy(1 // 4 - B)) / g)
    _ode_bessel_pair(ν, β * x^γ, sqrt(x), x^((1 - γ) / 2), modified, Cs)
end

# C1 Z₁(ν, s) + C2 Z₂(ν, s) times pre; for ν a half integer, n = ν - 1/2, √s Z_ν(s) in
# elementary functions (s jₙ(s), s yₙ(s); e^(∓s) Σ (n+k)!/(k!(n-k)!) (±2s)^(-k)) times
# pre2 (pre/√s up to a constant)
function _ode_bessel_pair(ν::Sym, s::Sym, pre::Sym, pre2::Sym, modified::Bool, Cs)
    if ν.kind == NUMBER && _isint(ν.num - 1 // 2) && ν.num > N0
        n = _toint(ν.num - 1 // 2)
        F1, F2 = if modified
            f(σ) = exp(σ * s) * _add_many(Sym(factorial(big(n + j)) // (factorial(big(j)) * factorial(big(n - j)))) *
                                          (-2σ * s)^(-j) for j in 0:n)
            f(1), f(-1)
        else
            s * _spherical_bessel_elementary(true, n, s), s * _spherical_bessel_elementary(false, n, s)
        end
        return pre2 * (Cs[1] * F1 + Cs[2] * F2)
    end
    Z1, Z2 = modified ? (:besseli, :besselk) : (:besselj, :bessely)
    pre * (Cs[1] * apply_function(Z1, Sym[ν, s]) + Cs[2] * apply_function(Z2, Sym[ν, s]))
end

# Bessel functions of orders μ, μ - 1 and μ - 2 of one argument z: Z_μ by the recurrence
# in the lower two (J_μ = 2(μ-1)/z J_{μ-1} - J_{μ-2}; Y alike; I_μ = I_{μ-2} - 2(μ-1)/z
# I_{μ-1}; K_μ = K_{μ-2} + 2(μ-1)/z K_{μ-1}), as a derivative leaves them
function _bessel_lower(e::Sym)
    fns = (:besselj, :bessely, :besseli, :besselk)
    nodes = Sym[]
    _has_node(e, t -> (t.kind == FN && t.name in fns && length(t.args) == 2 && push!(nodes, t); false))
    have = Set{Tuple{Symbol,Sym,Sym}}((t.name, t.args[1], t.args[2]) for t in nodes)
    rules = Pair{Sym,Sym}[]
    for t in nodes
        nm, μ, z = t.name, t.args[1], t.args[2]
        ((nm, _ode_tidy(μ - 1), z) in have && (nm, _ode_tidy(μ - 2), z) in have) || continue
        Z(o) = apply_function(nm, Sym[_ode_tidy(o), z])
        c = 2 * (μ - 1) / z
        v = nm === :besselj || nm === :bessely ? c * Z(μ - 1) - Z(μ - 2) :
            nm === :besseli ? Z(μ - 2) - c * Z(μ - 1) : Z(μ - 2) + c * Z(μ - 1)
        any(r -> _eq(r[1], t), rules) || push!(rules, t => v)
    end
    isempty(rules) ? e : subs(e, rules...)
end

# y'' + p y' + q y = g through y = w v, w = e^(-∫p/2): v'' + I v = g/w with the invariant
# I = q - p²/4 - p'/2; when I is a constant, v has constant coefficients (y'' + 2y'/x + y
# = 0 is v'' + v = 0, y = (C1 sin x + C2 cos x)/x; SymPy #4414)
function _ode_normal_form(a::Vector{Sym}, g::Sym, x::Sym, Cs)
    p, q = _ode_tidy(a[2] / a[3]), _ode_tidy(a[1] / a[3])
    I = _ode_tidy(simplify(q - p^2 / 4 - diff(p, x) / 2))
    w = _ode_tidy(exp(-_integrate(p, x) / 2))
    _hasfn(w, :Integral) && return nothing
    if !has(I, x)
        S = _ode_constcoeff(Sym[I, ZERO, ONE], _ode_tidy(g / (a[3] * w)), x, Cs)
        return (:explicit, _ode_tidy(expand(w * S)))
    end
    # v'' + I(x) v = 0 with I(1/t)/t⁴ = K a constant: v = x u(1/x), u'' + K u = 0 in t = 1/x
    # (v'' + v/x⁴ = 0, from the Riccati y' = y² + x⁻⁴; SymPy #5348)
    iszero(g) || return nothing
    t = Sym(:_ode_t)
    K = _ode_tidy(simplify(subs(I, x => 1 / t) / t^4))
    has(K, t) && return nothing
    U = _ode_constcoeff(Sym[K, ZERO, ONE], ZERO, t, Cs)
    (:explicit, _ode_tidy(expand(w * x * subs(U, t => 1 / x))))
end

## hypergeometric equations: Kummer's, Gauss's, Whittaker's

# a₂ y'' + a₁ y' + a₀ y = 0 with, up to a common factor, a₀ constant, a₁ linear and a₂
# linear (Kummer's equation z w'' + (b - z) w' - A w = 0 in z = -μ(x - x₀)), constant
# (Hermite's type, Kummer's in z = -k u²/2, u = x + β/γ) or quadratic with two roots
# (Gauss's t(1 - t) w'' + (c - (A + B + 1) t) w' - AB w = 0 in t = (x - r₁)/(r₂ - r₁)).
# Two solutions in ₁F₁ or ₂F₁ for c not an integer, a terminating one a polynomial
# (Laguerre, Legendre, Hermite, Chebyshev); a polynomial solution first, the second from
# it by reduction of order when that is elementary (P₂ and Q₂ for Legendre's equation),
# else the hypergeometric pair; for c an integer, reduction of order only (an
# unevaluated integral; Kummer's U and Legendre's Q not here)
function _ode_hypergeometric(a::Vector{Sym}, x::Sym, Cs)
    m = _ode_hyper_match(a, x)
    m === nothing && return nothing
    c, sols = m                                    # sols: (prefactor, as, bs, z) twice
    fallback = nothing
    for (pre, as, bs, z) in sols
        P = _ode_hyper_poly(as, bs, z)
        P === nothing && continue
        y1 = _ode_tidy(expand(pre * P))
        iszero(y1) && continue
        # (monic, as the polynomial guess of reduction of order gives it)
        q = try Poly{Sym}(y1, [x]) catch; nothing end
        q === nothing || (y1 = _ode_tidy(expand(y1 / coeff(y1, x, degree(q, x)))))
        r = _ode_reduction_of_order(a, ZERO, x, Cs; y1 = y1)
        r === nothing && continue
        _hasfn(r[2], :Integral) || return r
        fallback === nothing && (fallback = r)
    end
    _ode_isint(c) && return fallback
    F = [_ode_tidy(pre * something(_ode_hyper_poly(as, bs, z), _ode_hyper_fn(as, bs, z))) for (pre, as, bs, z) in sols]
    (:explicit, Cs[1] * F[1] + Cs[2] * F[2])
end

_ode_isint(c::Sym) = c.kind == NUMBER && _isint(c.num)

# (c, [(pre₁, as₁, bs₁, z), (pre₂, as₂, bs₂, z)]) for the forms above, or nothing
function _ode_hyper_match(a::Vector{Sym}, x::Sym)
    a0, a1, a2 = a
    iszero(a0) && return nothing
    n1, d1 = numer_denom(_ode_tidy(cancel(a1 / a2)))
    n0, d0 = numer_denom(_ode_tidy(cancel(a0 / a2)))
    A2 = _ode_tidy(lcm(d1, d0))
    A1, A0 = _ode_tidy(cancel(n1 * A2 / d1)), _ode_tidy(cancel(n0 * A2 / d0))
    polys = try [Poly{Sym}(expand(e), [x]) for e in (A0, A1, A2)] catch; return nothing end
    d = [degree(p, x) for p in polys]
    (d[1] == 0 && d[2] == 1 && d[3] <= 2) || return nothing
    A0, A1, A2 = expand(A0), expand(A1), expand(A2)
    any(e -> any(k -> has(coeff(e, x, k), x), 0:2), (A0, A1, A2)) && return nothing
    γ, β = coeff(A1, x, 1), coeff(A1, x, 0)
    if d[3] == 0                                   # Hermite's type
        α = A2
        u = _ode_tidy(x + β / γ)
        k, dd = _ode_tidy(γ / α), _ode_tidy(A0 / α)
        z = _ode_tidy(-k * u^2 / 2)
        A = _ode_tidy(dd / (2k))
        return (Sym(1 // 2), [(ONE, Sym[A], Sym[Sym(1 // 2)], z), (u, Sym[_ode_tidy(A + 1 // 2)], Sym[Sym(3 // 2)], z)])
    elseif d[3] == 1                               # Kummer's
        α = coeff(A2, x, 1)
        x0 = _ode_tidy(-coeff(A2, x, 0) / α)
        b = _ode_tidy((β + γ * x0) / α)
        μ = _ode_tidy(γ / α)
        z = _ode_tidy(-μ * (x - x0))
        A = _ode_tidy(A0 / (α * μ))
        return (b, [(ONE, Sym[A], Sym[b], z),
                    (_ode_tidy((x - x0)^(1 - b)), Sym[_ode_tidy(A - b + 1)], Sym[_ode_tidy(2 - b)], z)])
    end
    α = coeff(A2, x, 2)                            # Gauss's
    rs = try _solve_generic(A2 ~ 0, x) catch err; err isa InterruptException && rethrow(); return nothing end
    (rs isa AbstractVector && !(rs isa Cases) && length(rs) == 2) || return nothing
    r1, r2 = rs
    _eq(r1, r2) && return nothing
    # (a root 0 first, Gauss's own t = x; else the larger: Legendre's t = (1 - x)/2)
    lt = try _evalc(r1 - r2) catch; ComplexF64(0) end
    if iszero(r2) || (!iszero(r1) && imag(lt) == 0 && real(lt) < 0)
        r1, r2 = r2, r1
    end
    h = _ode_tidy(r2 - r1)
    t = _ode_tidy((x - r1) / h)
    c = _ode_tidy(-subs(A1, x => r1) / (α * h))
    sm = _ode_tidy(γ / α)                          # A + B + 1
    AB = _ode_tidy(A0 / α)
    disc = _ode_tidy(factor(expand((sm - 1)^2 - 4AB)))
    # (a square's base: (b - a)² gives ₂F₁(a, b; c; x) itself)
    sq = disc.kind == POW && _eq(disc.args[2], Sym(2)) ? disc.args[1] : _ode_tidy(sqrt(disc))
    A, B = _ode_tidy((sm - 1 + sq) / 2), _ode_tidy((sm - 1 - sq) / 2)
    string(A) > string(B) && ((A, B) = (B, A))     # (₂F₁(a, b; …), not (b, a))
    (c, [(ONE, Sym[A, B], Sym[c], t),
         (_ode_tidy((x - r1)^(1 - c)), Sym[_ode_tidy(A - c + 1), _ode_tidy(B - c + 1)], Sym[_ode_tidy(2 - c)], t)])
end

# pFq(as; bs; z) as a polynomial when it terminates (a numerator parameter -m, m ≥ 0, no
# denominator parameter in -m+1, …, 0), else nothing
function _ode_hyper_poly(as::Vector{Sym}, bs::Vector{Sym}, z::Sym)
    ms = [-_toint(q.num) for q in as if _ode_isint(q) && q.num <= N0]
    isempty(ms) && return nothing
    m = minimum(ms)
    any(q -> _ode_isint(q) && q.num <= N0 && -_toint(q.num) < m, bs) && return nothing
    term, total = ONE, ONE
    for k in 0:(m - 1)
        term = term * prod(q + k for q in as) / (prod(q + k for q in bs) * (k + 1)) * z
        total += term
    end
    _ode_tidy(expand(total))
end

# ₁F₁ or ₂F₁; nothing for a denominator parameter a nonpositive integer
_ode_hyper_fn(as::Vector{Sym}, bs::Vector{Sym}, z::Sym) =
    apply_function(length(as) == 1 ? :_₁F₁ : :_₂F₁, Sym[as..., bs..., z])

# v'' + I v = 0, I = A + B/x + D/x² (A, B ≠ 0), y = w v: Whittaker's equation in z = k x,
# k = 2√(-A), κ = B/k, μ = √(1/4 - D); M_{κ,±μ}(z) = e^(-z/2) z^(1/2 ± μ) ₁F₁(1/2 ± μ - κ;
# 1 ± 2μ; z), independent for 2μ not an integer; else a terminating one and reduction of
# order (the hydrogen atom's radial equation)
function _ode_whittaker(a::Vector{Sym}, I::Sym, w::Sym, x::Sym, Cs)
    J = expand(_ode_tidy(x^2 * I))
    P = try Poly{Sym}(J, [x]) catch; return nothing end
    degree(P, x) == 2 || return nothing
    D, B, A = coeff(J, x, 0), coeff(J, x, 1), coeff(J, x, 2)
    (iszero(B) || any(e -> has(e, x), (A, B, D))) && return nothing
    # (A > 0: an imaginary argument, Coulomb wave functions; not here)
    (A.kind == NUMBER && A.num > N0) && return nothing
    k = _ode_tidy(2sqrt(-A))
    κ = _ode_tidy(B / k)
    μ = _ode_tidy(sqrt(_ode_tidy(1 // 4 - D)))
    z = _ode_tidy(k * x)
    # (x^(1/2 ± μ) for z^(1/2 ± μ): the constant factor is the constants')
    sols = [(_ode_tidy(exp(-z / 2) * x^(1 // 2 + σ * μ)), Sym[_ode_tidy(1 // 2 + σ * μ - κ)], Sym[_ode_tidy(1 + 2σ * μ)], z) for σ in (1, -1)]
    fallback = nothing
    for (pre, as, bs, zz) in sols
        Q = _ode_hyper_poly(as, bs, zz)
        Q === nothing && continue
        y1 = _ode_tidy(expand(w * pre * Q))
        q = try Poly{Sym}(y1, [x]) catch; nothing end
        q === nothing || (y1 = _ode_tidy(expand(y1 / coeff(y1, x, degree(q, x)))))
        r = _ode_reduction_of_order(a, ZERO, x, Cs; y1 = y1)
        r === nothing && continue
        _hasfn(r[2], :Integral) || return r
        fallback === nothing && (fallback = r)
    end
    _ode_isint(_ode_tidy(2μ)) && return fallback
    F = [_ode_tidy(w * pre * something(_ode_hyper_poly(as, bs, zz), _ode_hyper_fn(as, bs, zz))) for (pre, as, bs, zz) in sols]
    (:explicit, Cs[1] * F[1] + Cs[2] * F[2])
end

# a₂y'' + a₁y' + a₀y = g with a homogeneous solution y₁ found (a polynomial of degree at
# most 4, or e^(±x)): y = y₁ v, w = v' then solves the first-order linear
# a₂ y₁ w' + (2a₂ y₁' + a₁ y₁) w = g, by its integrating factor μ = y₁² e^(∫a₁/a₂)
# (x²(2 - x)y'' + 2xy' - 2y = e^(-x)x²(2 - x)², y₁ = x; SymPy #23351). nothing when no
# y₁ is found or an integral is not.
function _ode_reduction_of_order(a::Vector{Sym}, g::Sym, x::Sym, Cs; y1 = _ode_homogeneous_guess(a, x))
    a0, a1, a2 = a
    y1 === nothing && return nothing
    μ = _ode_tidy(y1^2 * exp(_integrate(_ode_tidy(a1 / a2), x)))
    w = (_integrate(_ode_tidy(μ * g / (a2 * y1)), x) + Cs[1]) / μ
    v = _integrate(_ode_tidy(expand(w)), x) + Cs[2]
    (:explicit, _ode_tidy(expand(y1 * v)))
end

function _ode_homogeneous_guess(a::Vector{Sym}, x::Sym)
    L(y) = _ode_tidy(a[3] * diff(y, x, 2) + a[2] * diff(y, x) + a[1] * y)
    for y in (exp(x), exp(-x))
        iszero(L(y)) && return y
    end
    for d in 0:4
        cs = [Sym(Symbol("_ode_c", i)) for i in 0:(d - 1)]
        y = x^d + _add_many(c * x^(i - 1) for (i, c) in enumerate(cs))
        n = numer_denom(cancel(L(y)))[1]
        P = try Poly{Sym}(expand(n), [x]) catch; continue end
        eqs = Relation[Relation(:eq, Sym(c), ZERO) for c in coefficients(P)]
        if isempty(cs)
            all(e -> iszero(e.lhs), eqs) && return y
            continue
        end
        sols = try _solve_generic(eqs, cs) catch err; err isa ArgumentError || rethrow(); continue end
        isempty(sols) && continue
        s = sols[1]
        return expand(subs(y, (c => (_eq(get(s, c, c), c) ? ZERO : s[c]) for c in cs)...))
    end
    nothing
end

_ode_coeff(q::Sym, r::Sym, k::Int) = (d = diff(q, r, k); subs(d, r => ZERO) / factorial(big(k)))

# Σ aₖ y⁽ᵏ⁾ = g an exact derivative, d/dx Σ bₖ y⁽ᵏ⁾ (Σ (-1)ᵏ aₖ⁽ᵏ⁾ = 0): once integrated,
# Σ bₖ y⁽ᵏ⁾ = ∫g + C, with b_{n-1} = aₙ and b_{k-1} = aₖ - bₖ', of order n - 1 (the beam
# equation (E I(x) u'')'' = 0, I a cubic in x; SymPy #25479). nothing when not exact.
function _ode_exact_linear(P::_ODE, a::Vector{Sym}, g::Sym, Cs)
    n, x = P.n, P.x
    n >= 2 || return nothing
    iszero(_ode_tidy(sum((-1)^k * diff(a[k + 1], x, k) for k in 0:n))) || return nothing
    b = Vector{Sym}(undef, n)                      # b[k + 1] = bₖ, k = 0 … n-1
    b[n] = a[n + 1]
    for k in (n - 1):-1:1
        b[k] = _ode_tidy(a[k + 1] - diff(b[k + 1], x))
    end
    G = _integrate(g, x) + Cs[end]
    F2 = sum(b[k + 1] * P.ys[k + 1] for k in 0:(n - 1)) - G
    _ode_solve(_ODE(F2, P.ys[1:n], x, P.yx, n - 1), Cs[1:(end - 1)])
end

# Σ aₖ y⁽ᵏ⁾ = g with constant aₖ: the homogeneous solutions from the characteristic roots
# (e^(αx) cos βx and e^(αx) sin βx for a conjugate pair), times x^j for a multiple root,
# and a particular solution
function _ode_constcoeff(a::Vector{Sym}, g::Sym, x::Sym, Cs)
    basis = _ode_basis(a, x)
    yh = sum(C * u for (C, u) in zip(Cs, basis))
    iszero(g) && return _ode_tidy(yh)
    yp = _ode_undetermined(a, g, x)
    yp === nothing && (yp = _ode_variation(a, g, x, basis))
    _ode_tidy(yh + yp)
end

# the characteristic roots with multiplicities
function _ode_roots(a::Vector{Sym})
    r = Sym(:_ode_r)
    p = sum(a[k + 1] * r^k for k in 0:(length(a) - 1))
    fs = _ode_factors(factor(p))
    out = Tuple{Sym,Int}[]
    for (b, e) in fs
        has(b, r) || continue
        m = e.kind == NUMBER && _isint(e.num) ? _toint(e.num) : return nothing
        rs = _solve_generic(b ~ 0, r)
        length(rs) == degree(Poly{Sym}(expand(b), [r]), r) || throw(ArgumentError("dsolve: roots of $b not found"))
        append!(out, ((ρ, m) for ρ in rs))
    end
    sort!(out; by = t -> string(t[1]))          # the same order on every Julia version
end

function _ode_basis(a::Vector{Sym}, x::Sym)
    roots = _ode_roots(a)
    A = _ASSUMING[]
    basis = Sym[]
    done = Set{Sym}()
    pairs = Tuple{Sym,Sym}[]
    for (ρ, m) in roots
        ρ in done && continue
        re, im_ = _ode_reim(ρ, A)
        if im_ !== nothing && !iszero(im_)
            # a conjugate pair, once
            β0 = _ode_tidy(abs(im_))
            β = A === nothing ? β0 : refine(β0; assume = A)
            # (constants compared by value: cos(8π/5) ± i sin(8π/5) is the pair of 2π/5; the
            # forms differ; SymPy #15594)
            same(u, v) = _eq(u, v) || (!_hassymbol(u) && !_hassymbol(v) &&
                                        (try isapprox(N(u), N(v); atol = 1e-12) catch; false end))
            any(p -> same(p[1], re) && same(p[2], β), pairs) && continue
            push!(done, ρ, conj(ρ))
            push!(pairs, (re, β))
            for j in 0:(m - 1)
                push!(basis, x^j * exp(re * x) * cos(β * x), x^j * exp(re * x) * sin(β * x))
            end
        else
            push!(done, ρ)
            append!(basis, (x^j * exp(ρ * x) for j in 0:(m - 1)))
        end
    end
    length(basis) == length(a) - 1 || throw(ArgumentError("dsolve: the characteristic roots were not all found"))
    basis
end

# the real and imaginary parts of a root, when it has numbers only (decidable), or when
# the assumptions decide them: sqrt(u) with u < 0 is i sqrt(-u), and the parts are then
# real
function _ode_reim(ρ::Sym, A = nothing)
    isempty(free_symbols(ρ)) && return _ode_tidy(real(ρ)), _ode_tidy(imag(ρ))
    A === nothing && return ρ, nothing
    r = expand(_ode_isqrt(ρ, A))
    re = subs(r, IM => ZERO)
    im_ = expand((r - re) / IM)
    has(im_, IM) && return ρ, nothing
    _isreal(re, A) === true && _isreal(im_, A) === true || return ρ, nothing
    _ode_tidy(re), _ode_tidy(im_)
end
function _ode_isqrt(e::Sym, A)
    isempty(e.args) && return e
    # u^(±1/2) with u < 0: (i √(-u))^(±1) (1/√(-k) in a system's eigenvectors)
    half(b, p) = (_eq(p, Sym(1 // 2)) || _eq(p, Sym(-1 // 2))) && _signs(b, A) === _NEG
    if e.kind == POW && half(e.args[1], e.args[2])
        return (IM * sqrt(-e.args[1]))^(2 * e.args[2])
    elseif e.kind == MUL
        return Sym(e.num) * prod((half(b, p) ? (IM * sqrt(-b))^(2p) : _ode_isqrt(b, A)^p
                                  for (b, p) in zip(e.args, e.exps)); init = ONE)
    end
    _rebuild_node(e, Sym[_ode_isqrt(a, A) for a in e.args])
end

# the multiplicity of ρ as a characteristic root
function _ode_multiplicity(a::Vector{Sym}, ρ::Sym)
    r = Sym(:_ode_r)
    p = sum(a[k + 1] * r^k for k in 0:(length(a) - 1))
    s = 0
    while s < length(a) && iszero(_ode_tidy(subs(p, r => ρ)))
        s += 1
        p = diff(p, r)
    end
    s
end

# undetermined coefficients: g a sum of c xᵐ e^(αx) cos(βx) (or sin); nothing otherwise
function _ode_undetermined(a::Vector{Sym}, g::Sym, x::Sym)
    g = expand(g)
    terms = g.kind == ADD ? Sym[Sym(c) * t for (c, t) in zip(g.coefs, g.args)] : Sym[g]
    g.kind == ADD && !iszero(g.num) && push!(terms, Sym(g.num))
    groups = Dict{Tuple{Sym,Sym},Tuple{Int,Vector{Sym}}}()      # (α, β) => (degree, terms)
    for t in terms
        f = _ode_term_form(t, x)
        f === nothing && return nothing
        m, α, β, u = f
        d, ts = get(groups, (α, β), (0, Sym[]))
        groups[(α, β)] = (max(d, m), push!(ts, u))
    end
    yp = ZERO
    for ((α, β), (m, ts)) in groups
        s = _ode_multiplicity(a, iszero(β) ? α : α + IM * β)
        A = [Sym(Symbol("_ode_A", j)) for j in 0:m]
        B = [Sym(Symbol("_ode_B", j)) for j in 0:m]
        P1 = sum(A[j + 1] * x^j for j in 0:m)
        P2 = sum(B[j + 1] * x^j for j in 0:m)
        trial = iszero(β) ? x^s * exp(α * x) * P1 : x^s * exp(α * x) * (P1 * cos(β * x) + P2 * sin(β * x))
        unknowns = iszero(β) ? A : vcat(A, B)
        R = sum(a[k + 1] * diff(trial, x, k) for k in 0:(length(a) - 1)) - sum(ts)
        R = expand(_explog(R * exp(-α * x)))
        cv, sv = Sym(:_ode_cv), Sym(:_ode_sv)
        iszero(β) || (R = expand(subs(R, cos(β * x) => cv, sin(β * x) => sv)))
        vars = iszero(β) ? [x] : [x, cv, sv]
        Q = try Poly{Sym}(R, vars) catch; return nothing end
        any(c -> has(c, x), coefficients(Q)) && return nothing
        eqs = [c ~ 0 for c in coefficients(Q)]
        sol = _solve_generic(eqs, unknowns)
        isempty(sol) && return nothing
        yp += subs(trial, (u => get(sol[1], u, ZERO) for u in unknowns)...)
    end
    yp
end

# t = c xᵐ e^(αx) cos(βx + φ) (or sin, or neither) as (m, α, β, t), φ free of x; the
# phase is split off (cos(βx + φ) = cos φ cos βx - sin φ sin βx); nothing otherwise
_ode_factors(t::Sym) = t.kind == MUL ? [(b, p) for (b, p) in zip(t.args, t.exps)] :
    t.kind == POW ? [(t.args[1], t.args[2])] : [(t, ONE)]
function _ode_term_form(t::Sym, x::Sym)
    fs = _ode_factors(t)
    m, α, β = 0, ZERO, ZERO
    trig = false
    u = t.kind == MUL ? Sym(t.num) : ONE
    for (b, p) in fs
        if !has(b, x) && !has(p, x)
            u *= b^p
        elseif _eq(b, x) && p.kind == NUMBER && _isint(p.num) && p.num > N0
            m += _toint(p.num)
            u *= b^p
        elseif _eq(b, E) && _ode_islinear(p, x)
            α += diff(p, x)
            u *= b^p
        elseif b.kind == FN && b.name in (:sin, :cos) && _eq(p, ONE) && !trig && _ode_islinear(b.args[1], x)
            trig = true
            β = diff(b.args[1], x)
            φ = expand(b.args[1] - β * x)
            if iszero(φ)
                u *= b
            else
                s, c = sin(β * x), cos(β * x)
                u *= b.name === :sin ? s * cos(φ) + c * sin(φ) : c * cos(φ) - s * sin(φ)
            end
        else
            return nothing
        end
    end
    m, expand(α), expand(β), u
end
_ode_islinear(p::Sym, x::Sym) = (d = diff(p, x); has(p, x) && !has(d, x))

# variation of parameters: u'ᵢ = Wᵢ/W (Cramer), yₚ = Σ uᵢ yᵢ
function _ode_variation(a::Vector{Sym}, g::Sym, x::Sym, basis::Vector{Sym})
    n = length(basis)
    W = [diff(basis[j], x, i) for i in 0:(n - 1), j in 1:n]
    w = _ode_tidy(LinearAlgebra.det(W))
    rhs = [i == n ? g / a[end] : ZERO for i in 1:n]
    yp = ZERO
    for j in 1:n
        Wj = copy(W)
        Wj[:, j] = rhs
        uj = _ode_tidy(LinearAlgebra.det(Wj) / w)
        yp += _integrate(uj, x) * basis[j]
    end
    yp
end

## first order, nonlinear in y′: F(x, y, p) = 0, p = y′

"""
    SymJ.ParametricSolution

A solution of a first-order equation in a parameter `p`, the slope `y′` along the curve:
`x = X(p)`, `y = Y(p)`. [`SymJ.dsolve`](@ref) gives one when `p` cannot be eliminated:
`y = 2x y′ + y′²` is `{x = C1/p^2 - 2p/3, y(x) = 2C1/p - p^2/3; p}`. The fields are `x`
and `y` (the expressions `X` and `Y`), `p`, and `vars` (`x` and `y(x)`). `subs`
substitutes into both expressions; `lambdify(s)` is a function of `p` and then of the
other free symbols (sorted), returning `(X, Y)`.

Not exported.
"""
struct ParametricSolution
    x::Sym
    y::Sym
    p::Sym
    vars::Tuple{Sym,Sym}
end
Base.:(==)(a::ParametricSolution, b::ParametricSolution) =
    a.x == b.x && a.y == b.y && a.p == b.p && a.vars == b.vars
Base.hash(s::ParametricSolution, h::UInt) = hash((s.x, s.y, s.p, s.vars), hash(:ParametricSolution, h))
Base.show(io::IO, s::ParametricSolution) =
    print(io, "{", s.vars[1], " = ", s.x, ", ", s.vars[2], " = ", s.y, "; ", s.p, "}")
subs(s::ParametricSolution, ps::Pair...) = ParametricSolution(subs(s.x, ps...), subs(s.y, ps...), s.p, s.vars)

# no initial conditions, F nonlinear in p: the general solution (Clairaut's lines; the
# branches of p when they solve; d'Alembert's equation, x = h(p), parametric when p
# cannot be eliminated), then the singular solutions, a vector; nothing when no method
function _ode_nonlinear_p(eq::Relation, yx::Sym)
    P = try _ode_parse(eq, yx) catch err; err isa ArgumentError || rethrow(); return nothing end
    P.n == 1 || return nothing
    Y0, Y1 = P.ys
    has(diff(P.F, Y1), Y1) || return nothing
    Cs = _ode_constants(1, eq)
    used = Set(v.name for v in free_symbols(eq.lhs - eq.rhs))
    pv = Sym(first(nm for nm in (Symbol("p", i == 0 ? "" : string(i)) for i in 0:99) if !(nm in used || nm === Cs[1].name)))
    general = Any[]
    lines = Sym[]                                  # p₀ x + f(p₀): d'Alembert's p₀ = g(p₀)
    r = _ode_clairaut(P, Cs)
    if r !== nothing && _ode_verified(P, r..., Cs)
        push!(general, yx ~ expand(r[2]))
    end
    fallback = Ref{Union{Nothing,Vector{Relation}}}(nothing)
    # the branches of p: first when F is quadratic in p (or not a polynomial in it), after
    # the parametric methods for higher degrees (Cardano's roots: slow, and large)
    Fp = try Poly{Sym}(expand(P.F), [Y1]) catch; nothing end
    quadratic = Fp === nothing || degree(Fp, Y1) <= 2
    function branches!()
        isempty(general) || return
        fs = _ode_derivative_roots(eq, yx)
        fs === nothing && return
        rs = try _dsolve_factors(fs, yx) catch err; err isa ArgumentError || rethrow(); nothing end
        rs === nothing && return
        any(q -> _hasfn(q.lhs - q.rhs, :Integral), rs) ? (fallback[] = rs) : append!(general, rs)
    end
    quadratic && branches!()
    if isempty(general)
        r = _ode_lagrange(P, Cs, pv)
        if r !== nothing
            X, Y, ls = r
            append!(lines, ls)
            append!(general, _ode_eliminate_p(P, X, Y, pv, Cs))
        end
    end
    if isempty(general)
        r = _ode_solved_for_x(P, Cs, pv)
        r === nothing || append!(general, _ode_eliminate_p(P, r..., pv, Cs))
    end
    quadratic || branches!()
    if isempty(general)
        fallback[] === nothing && return nothing
        append!(general, fallback[])
    end
    for s in _ode_singular(P, Cs, general, lines)
        push!(general, yx ~ s)
    end
    general
end

# the explicit solutions among rs through y(a) = b, C fixed by it
function _ode_fit_point(rs, P::_ODE, C::Sym, a::Sym, b::Sym)
    out = Relation[]
    for r in rs
        (r isa Relation && _eq(r.lhs, P.yx)) || continue
        S = r.rhs
        vs = if has(S, C)
            v = try _solve_generic(subs(S, P.x => a) ~ b, C) catch err; err isa InterruptException && rethrow(); Sym[] end
            v isa AbstractVector && !(v isa Cases) ? [_ode_tidy(subs(S, C => c)) for c in v if !has(c, P.x)] : Sym[]
        else
            iszero(_ode_tidy(subs(S, P.x => a) - b)) ? [S] : Sym[]
        end
        for t in vs
            any(q -> iszero(_ode_tidy(q.rhs - t)), out) || push!(out, P.yx ~ t)
        end
    end
    out
end

# F = 0 as y = G(x, p) (F linear in y), else nothing
function _ode_solved_for_y(P::_ODE)
    Y0 = P.ys[1]
    d = diff(P.F, Y0)
    (iszero(d) || has(d, Y0)) && return nothing
    _ode_tidy(-subs(P.F, Y0 => ZERO) / d)
end

# y = x p + f(p) (Clairaut): the lines y = C x + f(C)
function _ode_clairaut(P::_ODE, Cs)
    P.n == 1 || return nothing
    Y1, x = P.ys[2], P.x
    has(diff(P.F, Y1), Y1) || return nothing
    G = _ode_solved_for_y(P)
    G === nothing && return nothing
    h = _ode_tidy(G - x * Y1)
    (has(h, x) || has(h, P.ys[1])) && return nothing
    (:explicit, _ode_tidy(Cs[1] * x + subs(h, Y1 => Cs[1])))
end

# y = x g(p) + f(p) (d'Alembert, Lagrange), g ≢ p: differentiated, (p - g) dx/dp = x g′ +
# f′, linear in x(p). (X, Y, lines): x = X(p), y = X g + f, and the lines y = p₀ x + f(p₀)
# for the constant roots of p = g(p) (y = 2xp + p²: x = C/p² - 2p/3, and y = 0)
function _ode_lagrange(P::_ODE, Cs, p::Sym)
    Y1, x = P.ys[2], P.x
    G = _ode_solved_for_y(P)
    G === nothing && return nothing
    g = _ode_tidy(diff(G, x))
    (has(g, x) || has(g, P.ys[1])) && return nothing
    f = _ode_tidy(G - g * x)
    has(f, x) && return nothing
    iszero(_ode_tidy(g - Y1)) && return nothing
    gp, fp = subs(g, Y1 => p), subs(f, Y1 => p)
    U = [Sym(:_ode_u0), Sym(:_ode_u1)]
    F2 = (p - gp) * U[2] - diff(gp, p) * U[1] - diff(fp, p)
    sol = _ode_linear(_ODE(F2, U, p, P.yx, 1), Cs[1:1])
    sol === nothing && return nothing
    X = _ode_tidy(sol[2])
    lines = Sym[]
    p0s = try _solve_generic(_ode_tidy(p - gp) ~ 0, p) catch err; err isa InterruptException && rethrow(); Sym[] end
    for p0 in (p0s isa AbstractVector ? p0s : Sym[])
        has(p0, p) || push!(lines, _ode_tidy(p0 * x + subs(fp, p => p0)))
    end
    X, _ode_tidy(X * gp + fp), lines
end

# x = h(p), y absent: dy = p dx, y = ∫ p h′(p) dp + C
function _ode_solved_for_x(P::_ODE, Cs, p::Sym)
    Y0, Y1, x = P.ys[1], P.ys[2], P.x
    has(P.F, Y0) && return nothing
    d = diff(P.F, x)
    (iszero(d) || has(d, x)) && return nothing
    h = _ode_tidy(subs(-subs(P.F, x => ZERO) / d, Y1 => p))
    has(h, x) && return nothing
    h, _ode_tidy(_integrate(_ode_tidy(p * diff(h, p)), p) + Cs[1])
end

# x = X(p), y = Y(p): p from x = X(p) when that is small (each root a solution y(x)),
# else the parametric solution
function _ode_eliminate_p(P::_ODE, X::Sym, Y::Sym, p::Sym, Cs)
    x, yx = P.x, P.yx
    # (not by Cardano's formula: x = X(p) of degree ≥ 3 in p stays parametric)
    nX = numer_denom(_ode_tidy(X - x))[1]
    PX = try Poly{Sym}(expand(nX), [p]) catch; nothing end
    rs = PX !== nothing && degree(PX, p) > 2 ? Sym[] :
         (try _solve_generic(X ~ x, p) catch err; err isa InterruptException && rethrow(); Sym[] end)
    if rs isa AbstractVector && !(rs isa Cases) && !isempty(rs) && all(r -> !has(r, p), rs)
        # (kept when no larger than the parametric form)
        out = Any[]
        for r in rs
            S = _ode_absorb(_ode_tidy(subs(Y, p => r)), Cs, x)
            _nodes(S) <= _nodes(X) + _nodes(Y) || break
            _ode_verified(P, :explicit, S, Cs) && push!(out, yx ~ S)
        end
        length(out) == length(rs) && return out
    end
    _ode_param_verified(P, X, Y, p) || return Any[]
    Any[ParametricSolution(X, Y, p, (x, yx))]
end

# F(X, Y, Y′/X′) = 0
function _ode_param_verified(P::_ODE, X::Sym, Y::Sym, p::Sym)::Bool
    Xp = diff(X, p)
    iszero(Xp) && return false
    r = subs(P.F, P.x => X, P.ys[1] => Y, P.ys[2] => _ode_tidy(diff(Y, p) / Xp))
    z = try simplify(r) catch; r end
    iszero(z) || _ode_numzero(r, free_symbols(r)) !== false
end

# singular solutions: y = s(x) from F = 0 and F_p = 0 (p eliminated), and the lines given,
# that solve the equation and are not in the general solutions (y′² + y² = 1: y = ±1)
function _ode_singular(P::_ODE, Cs, general, lines::Vector{Sym})
    Y0, Y1, x = P.ys[1], P.ys[2], P.x
    cands = copy(lines)
    Fp = _ode_tidy(diff(P.F, Y1))
    ps = try _solve_generic(Fp ~ 0, Y1) catch err; err isa InterruptException && rethrow(); Sym[] end
    for pv in (ps isa AbstractVector && !(ps isa Cases) ? ps : Sym[])
        has(pv, Y1) && continue
        G = _ode_tidy(subs(P.F, Y1 => pv))
        has(G, Y0) || continue
        ys = try _solve_generic(G ~ 0, Y0) catch err; err isa InterruptException && rethrow(); continue end
        ys isa AbstractVector && !(ys isa Cases) && append!(cands, ys)
    end
    out = Sym[]
    for s in cands
        ok = try _ode_singular_ok(P, Cs, general, _ode_tidy(s), out) catch err; err isa InterruptException && rethrow(); false end
        ok && push!(out, _ode_tidy(s))
    end
    out
end

# s a solution of P, free of y and the constants, new, and in no general solution (an
# evaluation error, 0^(-1/2) in an unevaluated integral at y = 1, is a no)
function _ode_singular_ok(P::_ODE, Cs, general, s::Sym, out)
    Y0 = P.ys[1]
    for _ in 1:1
        (has(s, Y0) || any(c -> has(s, c), Cs) || any(t -> _eq(t, s), out)) && return false
        r = _ode_residual(P, :explicit, s)
        z = try simplify(r) catch; r end
        (iszero(z) || _ode_numzero(r, free_symbols(r)) === true) || return false
        any(q -> _ode_in_family(s, q, P, Cs), general) && return false
    end
    true
end

# is y = s one of the solutions q for a constant value (y = 0 of y = C eˣ)?
function _ode_in_family(s::Sym, q, P::_ODE, Cs)
    q isa Relation || return false
    x, C = P.x, Cs[1]
    if _eq(q.lhs, P.yx)
        has(q.rhs, C) || return _eq(_ode_tidy(q.rhs - s), ZERO)
        vs = try _solve_generic(q.rhs ~ s, C) catch err; err isa InterruptException && rethrow(); return false end
        return vs isa AbstractVector && any(v -> !has(v, x), vs)
    end
    φ = _ode_tidy(subs(q.lhs - q.rhs, P.yx => s))
    !has(φ, x)
end

## first order: y' = f(x, y)

function _ode_first_order(P::_ODE, Cs)
    P.n == 1 || return nothing
    Y0, Y1 = P.ys
    x = P.x
    a = diff(P.F, Y1)
    f = has(a, Y1) ? (fs = _solve_generic(P.F ~ 0, Y1); length(fs) == 1 ? fs[1] : return nothing) : -subs(P.F, Y1 => ZERO) / a
    f = _ode_tidy(f)
    C = Cs[1]
    fallback = nothing             # a solution with an unevaluated integral, if no other
    for m in (_ode_separable, _ode_bernoulli, _ode_exact, _ode_homogeneous, _ode_linear_arg, _ode_riccati, _ode_abel, _ode_inverse, _ode_lie, _ode_scaling)
        r = try m(P, f, a, C) catch err; err isa InterruptException && rethrow(); nothing end
        r === nothing && continue
        r = _ode_explicit(r, Y0, C)
        _hasfn(r[2], :Integral) || return r
        fallback === nothing && (fallback = r)
    end
    fallback
end

# φ = C solved for y when that has one solution
function _ode_explicit(r, Y0::Sym, C::Sym)
    kind, S = r
    kind === :explicit && return r
    ys = try _solve_generic(S ~ C, Y0) catch; Sym[] end
    length(ys) == 1 && return (:explicit, _ode_absorb(_ode_tidy(ys[1]), [C]))
    r
end

# f = g(x) h(y): ∫ dy/h = ∫ g dx + C
function _ode_separable(P::_ODE, f::Sym, a::Sym, C::Sym)
    Y0, x = P.ys[1], P.x
    g, h = _ode_split(f, x, Y0)
    g === nothing && return nothing
    (:implicit, _ode_tidy(_integrate(_ode_tidy(1 / h), Y0) - _integrate(g, x)))
end

# f as g(x) h(y), or (nothing, nothing)
function _ode_split(f::Sym, x::Sym, Y::Sym)
    has(f, Y) || return f, ONE
    has(f, x) || return ONE, f
    fa = try factor(f) catch; f end
    fs = _ode_factors(fa)
    g, h = fa.kind == MUL ? Sym(fa.num) : ONE, ONE
    for (b, p) in fs
        if _eq(b, E)                         # e^(u(x) + v(y))
            u = expand(p)
            parts = u.kind == ADD ? [Sym(c) * t for (c, t) in zip(u.coefs, u.args)] : [u]
            u.kind == ADD && (g *= exp(Sym(u.num)))
            for q in parts
                has(q, x) && has(q, Y) && return nothing, nothing
                has(q, Y) ? (h *= exp(q)) : (g *= exp(q))
            end
            continue
        end
        hx, hy = has(b, x) || has(p, x), has(b, Y) || has(p, Y)
        hx && hy && return nothing, nothing
        hy ? (h *= b^p) : (g *= b^p)
    end
    g, h
end

# y' + p(x) y = q(x) yⁿ: v = y^(1 - n) is linear, v' + (1 - n) p v = (1 - n) q
function _ode_bernoulli(P::_ODE, f::Sym, a::Sym, C::Sym)
    Y0, x = P.ys[1], P.x
    e = expand(f)
    terms = e.kind == ADD ? [Sym(c) * t for (c, t) in zip(e.coefs, e.args)] : [e]
    e.kind == ADD && !iszero(e.num) && return nothing
    byexp = Dict{Sym,Sym}()
    for t in terms
        k = _ode_ypower(t, Y0)
        k === nothing && return nothing
        c, n = k
        byexp[n] = get(byexp, n, ZERO) + c
    end
    ks = collect(keys(byexp))
    (length(ks) == 2 && ONE in ks) || return nothing
    n = only(filter(k -> k != ONE, ks))
    iszero(n) && return nothing
    p, q = -byexp[ONE], byexp[n]
    any(c -> has(c, Y0), (p, q)) && return nothing
    Q = _ODE(P.ys[2] + (1 - n) * p * Y0 - (1 - n) * q, P.ys, x, P.yx, 1)
    sol = _ode_linear(Q, [C])
    sol === nothing && return nothing
    (:explicit, _ode_tidy(sol[2]^(1 / (1 - n))))
end

# t = c(x) yⁿ as (c, n), n free of x and y
function _ode_ypower(t::Sym, Y::Sym)
    has(t, Y) || return (t, ZERO)
    _eq(t, Y) && return (ONE, ONE)
    t.kind == POW && _eq(t.args[1], Y) && !has(t.args[2], Y) && return (ONE, t.args[2])
    t.kind == MUL || return nothing
    c, n = Sym(t.num), ZERO
    for (b, p) in zip(t.args, t.exps)
        if _eq(b, Y) && !has(p, Y)
            n += p
        elseif has(b, Y) || has(p, Y)
            return nothing
        else
            c *= b^p
        end
    end
    c, n
end

# M + N y' = 0 with M_y = N_x (after an integrating factor μ(x) or μ(y)): φ = ∫M dx + h(y)
function _ode_exact(P::_ODE, f::Sym, a::Sym, C::Sym)
    Y0, Y1, x = P.ys[1], P.ys[2], P.x
    N, M = a, subs(P.F, Y1 => ZERO)
    has(N, Y1) && return nothing
    if !iszero(_ode_tidy(diff(M, Y0) - diff(N, x)))
        d = diff(M, Y0) - diff(N, x)
        q = _ode_tidy(d / N)
        if !has(q, Y0)
            μ = _ode_tidy(exp(_integrate(q, x)))
        else
            q = _ode_tidy(-d / M)
            has(q, x) && return nothing
            μ = _ode_tidy(exp(_integrate(q, Y0)))
        end
        M, N = _ode_tidy(μ * M), _ode_tidy(μ * N)
        iszero(_ode_tidy(diff(M, Y0) - diff(N, x))) || return nothing
    end
    I = _integrate(M, x)
    hp = _ode_tidy(N - diff(I, Y0))
    has(hp, x) && return nothing
    (:implicit, _ode_tidy(I + _integrate(hp, Y0)))
end

# f(x, y) = F(r x + y) (f_x = r f_y, r a constant): u = r x + y has u′ = r + F(u),
# separable: ∫ du/(r + F(u)) = x + C (y′ = sin(x + y); y′ = (x + y)² is tan(x + C) - x)
function _ode_linear_arg(P::_ODE, f::Sym, a::Sym, C::Sym)
    Y0, x = P.ys[1], P.x
    (has(f, x) && has(f, Y0)) || return nothing
    fy = diff(f, Y0)
    iszero(fy) && return nothing
    r = _ode_tidy(simplify(diff(f, x) / fy))
    (has(r, x) || has(r, Y0)) && return nothing
    u = Sym(:_ode_u)
    Fu = _ode_tidy(subs(f, Y0 => u - r * x))
    has(Fu, x) && return nothing
    d = _ode_tidy(r + Fu)
    iszero(d) && return (:explicit, C - r * x)
    I = _integrate(_ode_tidy(1 / d), u)
    _hasfn(I, :Integral) && return nothing           # (an Integral's variable stays a symbol)
    (:implicit, _ode_tidy(subs(I, u => r * x + Y0) - x))
end

# f(x, y) = F(y/x): y = v x, x v' + v = F(v) is separable, ∫ dv/(F(v) - v) = log(x) + C
function _ode_homogeneous(P::_ODE, f::Sym, a::Sym, C::Sym)
    Y0, x = P.ys[1], P.x
    v = Sym(:_ode_v)
    Fv = _ode_tidy(subs(f, Y0 => v * x))
    # (radicals of x² w(v) taken apart under the assumptions: √(x² + x²v²) = x√(1 + v²)
    # for x > 0; Kamke 1.113, a√(x² + y²) + xy' - y = 0; SymPy #31017)
    if has(Fv, x) && _ASSUMING[] !== nothing
        Fv = try _ode_tidy(simplify(Fv; assume = _ASSUMING[])) catch err; err isa ArgumentError || rethrow(); Fv end
    end
    has(Fv, x) && return nothing
    d = _ode_tidy(Fv - v)
    iszero(d) && return nothing
    I = _ode_antider_to(P, _ode_tidy(1 / d), v, Y0 / x, :v)
    I === nothing ? nothing : (:implicit, _hasfn(I, :Integral) ? I - log(x) : _ode_tidy(I - log(x)))
end

# G(upper) for an antiderivative G of g in v; without a closed form, the definite
# Integral(g, (u, p, upper)) from a point p where g is finite, the variable u named `name`
# (unless the equation has that name). nothing if there is no such point.
function _ode_antider_to(P::_ODE, g::Sym, v::Sym, upper::Sym, name::Symbol)
    G = _integrate(g, v)
    _hasfn(G, :Integral) || return _ode_tidy(subs(G, v => upper))
    u0 = Sym(name)
    u = any(z -> _eq(z, u0), free_symbols(P.F)) ? Sym(Symbol(:_ode_, name)) : u0
    # (the lower limit where g is finite; parameters, as dsolve's constants, at sample values)
    ps = [q => Sym(_SAMPLE_VALUES[mod1(i, length(_SAMPLE_VALUES))]) for (i, q) in enumerate(_sort_by_name!(collect(free_symbols(g)))) if !_eq(q, v)]
    for p in (ZERO, ONE, Sym(2), -ONE)
        val = try _evalc(subs(subs(g, v => p), ps...)) catch; continue end
        (val isa Number && isfinite(val)) || continue
        return _mkfn_node(:Integral, Sym[subs(g, v => u), u, p, upper])
    end
    nothing
end

# f(λx, λᵏy) = λ^(k-1) f(x, y) for a constant k ≠ 1 (generalized homogeneous: the scaling
# symmetry ξ = x, η = k y): u = y/xᵏ has x u' = F(u) - k u, F(u) = x^(1-k) f(x, u xᵏ),
# separable: ∫ du/(F(u) - k u) = log(x) + C (y′ = y⁴ + x^(-4/3), a Chini equation, has
# k = -1/3; y′ = y(1 + sin(x²y))/x has k = -2). k from x f_x + k y f_y = (k - 1) f.
function _ode_scaling(P::_ODE, f::Sym, a::Sym, C::Sym)
    Y0, x = P.ys[1], P.x
    (has(f, x) && has(f, Y0)) || return nothing
    _nodes(f) > 200 && return nothing
    den = _ode_tidy(Y0 * diff(f, Y0) - f)
    iszero(den) && return nothing
    k = _ode_tidy(simplify(-(x * diff(f, x) + f) / den))
    (has(k, x) || has(k, Y0) || isone(k) || iszero(k)) && return nothing
    u = Sym(:_ode_u)
    Fu = _ode_tidy(x^(1 - k) * subs(f, Y0 => u * x^k))
    has(Fu, x) && (Fu = _ode_tidy(simplify(Fu)))
    has(Fu, x) && return nothing
    d = _ode_tidy(Fu - k * u)
    iszero(d) && return nothing
    I = _ode_antider_to(P, _ode_tidy(1 / d), u, _ode_tidy(Y0 / x^k), :u)
    I === nothing ? nothing : (:implicit, _hasfn(I, :Integral) ? I - log(x) : _ode_tidy(I - log(x)))
end

# The equation for x(y), dx/dy = 1/f, by the methods for y(x) that need its form (Riccati,
# Abel): y′ = 1/(x² + y) is the Riccati equation x′ = x² + y, in Airy functions. The
# solution x = X(y, C) solved for C.
function _ode_inverse(P::_ODE, f::Sym, a::Sym, C::Sym)
    Y0, x = P.ys[1], P.x
    (has(f, x) && has(f, Y0)) || return nothing
    t, X0, X1 = Sym(:_ode_t), Sym(:_ode_X0), Sym(:_ode_X1)
    g = _ode_tidy(1 / subs(f, x => X0, Y0 => t))
    P2 = _ODE(X1 - g, [X0, X1], t, P.yx, 1)
    for m in (_ode_riccati, _ode_abel)
        r = try m(P2, g, ONE, C) catch err; err isa InterruptException && rethrow(); nothing end
        r === nothing && continue
        kind, S = r
        S = _ode_tidy(subs(S, X0 => x, t => Y0))
        kind === :implicit && return (:implicit, S)
        cs = try _solve_generic(S ~ x, C) catch; Sym[] end
        length(cs) == 1 && return (:implicit, _ode_tidy(cs[1]))
    end
    nothing
end

## Lie symmetries: y' = f(x, y)

"""
    SymJ.infinitesimals(eq, y(x); degree = 2, heuristic = :all)

Infinitesimals `(ξ, η)` of Lie point symmetries of the first-order equation `eq`: the
flow `x ↦ x + ε ξ(x, y)`, `y ↦ y + ε η(x, y)` maps solutions to solutions, that is
`η_x + (η_y - ξ_x) f - ξ_y f² - ξ f_x - η f_y = 0` for `y' = f(x, y)`. Found by SymPy's
heuristics, each also applied to the equation for `x(y)`, every candidate checked against
the determining equation, the trivial ones (`η = f ξ`) left out:

- `:abaco1_simple`: one of `ξ`, `η` zero, the other a function of `x` or of `y` alone,
  or a power times one (`ξ = xᵏ B(y)`: an equation linear or Bernoulli in `x(y)`);
- `:abaco1_product`: one zero, the other `F(x) G(y)`;
- `:bivariate`: polynomials in `x` and `y` of total degree at most `degree`;
- `:chi`: `η - f ξ` a polynomial of degree at most `degree + 1`;
- `:function_sum`: one zero, the other `F(x) + G(y)`;
- `:abaco2_similar`, `:abaco2_unique_unknown`, `:abaco2_unique_general`: `ξ` a
  function of `x`, `η` of `x` or `y`, from patterns in `f` (`f = A(x) + B(x) e^(y/C)`;
  powers of expressions in `x` and `y`; invariants of `f`).

With `heuristic`, that one alone. A vector of pairs, in `x` and `y(x)`;
empty when none is found. [`SymJ.dsolve`](@ref) uses one when its other first-order
methods fail: `1/(η - f ξ)` is an integrating factor, else canonical coordinates `r`, `s`
(`ξ r_x + η r_y = 0`, `ξ s_x + η s_y = 1`) make the equation `ds/dr = F(r)`.

Not exported.

```julia
@syms x y()
SymJ.infinitesimals(y'(x) ~ (y(x)^3 + x^2*y(x) - x - y(x)) / (x*y(x)^2 + x^3 + y(x) - x), y(x))
# [(-y(x), x)]: rotations
```
"""
function infinitesimals(eq::Relation, yx::Sym; degree::Integer = 2, heuristic::Symbol = :all)
    heuristic in (:all, _LIE_HEURISTICS...) ||
        throw(ArgumentError("infinitesimals: heuristic is :all or one of $(join(_LIE_HEURISTICS, ", ")), not $heuristic"))
    P = _ode_parse(eq, yx)
    P.n == 1 || throw(ArgumentError("infinitesimals: a first-order equation, y' = f(x, y)"))
    Y0, Y1 = P.ys
    a = diff(P.F, Y1)
    has(a, Y1) && throw(ArgumentError("infinitesimals: an equation solved for y', y' = f(x, y)"))
    f = _ode_tidy(-subs(P.F, Y1 => ZERO) / a)
    out = Tuple{Sym,Sym}[]
    for (_, gen) in _lie_generators(f, P.x, Y0, degree; only = heuristic)
        for (ξ, η) in gen()
            q = (subs(ξ, Y0 => yx), subs(η, Y0 => yx))
            any(r -> _eq(r[1], q[1]) && _eq(r[2], q[2]), out) || push!(out, q)
        end
    end
    out
end

# SymPy's heuristics, in the order tried (bivariate: the polynomial ansatz)
const _LIE_HEURISTICS = (:abaco1_simple, :abaco1_product, :bivariate, :chi, :function_sum, :abaco2_similar,
                         :abaco2_unique_unknown, :abaco2_unique_general)

# (name, () -> candidates) for each heuristic; the inverse forms (the equation for x(y),
# 1/f with x and y exchanged, its infinitesimals exchanged back) within each
function _lie_generators(f::Sym, x::Sym, Y::Sym, degree::Int = 2; only::Symbol = :all)
    finv = () -> _ode_tidy(_lie_swap(1 / f, x, Y))
    both(H) = () -> begin
        out = Tuple{Sym,Sym}[]
        append!(out, _lie_try(H, f, x, Y))
        for (ξ, η) in _lie_try(H, finv(), x, Y)
            push!(out, (_lie_swap(η, x, Y), _lie_swap(ξ, x, Y)))
        end
        _lie_verified(out, f, x, Y)
    end
    gens = Pair{Symbol,Function}[
        :abaco1_simple => () -> _lie_simple(f, x, Y),
        :abaco1_product => both(_lie_product),
        :bivariate => () -> Tuple{Sym,Sym}[q for d in 1:degree for q in _lie_polynomial(f, x, Y, d)],
        :chi => () -> _lie_verified(_lie_try((g, x, Y) -> _lie_chi(g, x, Y, degree + 1), f, x, Y), f, x, Y),
        :function_sum => both(_lie_fsum),
        :abaco2_similar => both(_lie_similar),
        :abaco2_unique_unknown => () -> _lie_verified(_lie_try(_lie_unknown, f, x, Y), f, x, Y),
        :abaco2_unique_general => () -> _lie_verified(_lie_try(_lie_general, f, x, Y), f, x, Y)]
    only === :all ? gens : filter(g -> g.first === only, gens)
end

# e with x and y exchanged
_lie_swap(e::Sym, x::Sym, Y::Sym) = (t = Sym(:_lie_t); subs(subs(subs(e, x => t), Y => x), t => Y))

# a heuristic's candidates, none when it fails on the way (an integral it cannot do, a
# division by zero)
function _lie_try(H, f::Sym, x::Sym, Y::Sym)
    try
        H(f, x, Y)
    catch err
        err isa Union{ArgumentError,DivisionByZero,DomainError,MethodError} || rethrow()
        Tuple{Sym,Sym}[]
    end
end

# the candidates that satisfy the determining equation and are not trivial (η ≢ f ξ)
function _lie_verified(cands, f::Sym, x::Sym, Y::Sym)
    out = Tuple{Sym,Sym}[]
    for (ξ0, η0) in cands
        (ξ0 === nothing || η0 === nothing) && continue
        ξ, η = _ode_tidy(ξ0), _ode_tidy(η0)
        (_hasfn(ξ, :Integral) || _hasfn(η, :Integral)) && continue
        iszero(_ode_tidy(η - f * ξ)) && continue
        ok = try iszero(_lie_determining(ξ, η, f, x, Y)) catch err; err isa InterruptException && rethrow(); false end
        ok && !any(p -> _eq(p[1], ξ) && _eq(p[2], η), out) && push!(out, (ξ, η))
    end
    out
end

# exp(∫ r dv), or nothing (r depends on the other variable, or no closed form)
function _lie_quad(r::Sym, v::Sym, other::Sym)
    has(r, other) && return nothing
    I = _integrate(r, v)
    _hasfn(I, :Integral) ? nothing : _ode_tidy(exp(I))
end

# abaco1_product: η = 0, ξ = F(x) G(y) when ∂x∂y log f / f² = F(x) × (a function of y);
# G = exp(∫ F ∂x(1/(F f)) dy) (Cheb-Terrab and Roche, Symmetries and first order ODE
# patterns, pp. 7–8)
function _lie_product(f::Sym, x::Sym, Y::Sym)
    s = _ode_tidy(simplify(diff(diff(log(f), Y), x) / f^2))
    iszero(s) && return Tuple{Sym,Sym}[]
    F, _ = _ode_split(s, x, Y)
    F === nothing && return Tuple{Sym,Sym}[]
    gy = _ode_tidy(simplify(F * diff(1 / (F * f), x)))
    G = _lie_quad(gy, Y, x)
    G === nothing ? Tuple{Sym,Sym}[] : [(_ode_tidy(F * G), ZERO)]
end

# function_sum: η = 0, ξ = F(x) + G(y) when ∂y[1/(f ∂²x(1/f))] separates as
# G'(y) × (something in x); F'' = 1/(k × that), F = F''/(f ∂²x(1/f)) - k G, k fixed by F
# having that F'' (Cheb-Terrab and Roche, pp. 7–8)
function _lie_fsum(f::Sym, x::Sym, Y::Sym)
    d2 = diff(1 / f, x, 2)
    _nodes(d2) > 200 && return Tuple{Sym,Sym}[]       # (as in _lie_similar)
    fac = _ode_tidy(simplify(f * d2))
    iszero(fac) && return Tuple{Sym,Sym}[]
    sx, sy = _ode_split(_ode_tidy(simplify(diff(1 / fac, Y))), x, Y)
    (sx === nothing || !has(sx, x) || !has(sy, Y)) && return Tuple{Sym,Sym}[]
    k = Sym(:_lie_k)
    I = _integrate(sy, Y)
    _hasfn(I, :Integral) && return Tuple{Sym,Sym}[]
    gy = k * I
    fdd = 1 / (k * sx)
    fx = _ode_tidy(simplify(fdd / fac - gy))
    iszero(fx) && return Tuple{Sym,Sym}[]
    check = _ode_tidy(simplify(diff(fx, x, 2) - fdd))
    kv = if iszero(check)
        ONE
    else
        ks = try _solve_generic(numer_denom(check)[1] ~ 0, k) catch err; err isa ArgumentError || rethrow(); Sym[] end
        ks = ks isa AbstractVector ? [v for v in ks if !has(v, x) && !has(v, Y) && !iszero(v)] : Sym[]
        isempty(ks) && return Tuple{Sym,Sym}[]
        ks[1]
    end
    [(_ode_tidy(subs(fx + gy, k => kv)), ZERO)]
end

# abaco2_similar: ξ = τ(x), η = g(x) when f_y/f_yy is a constant C and f = A(x) +
# B(x) e^(y/C) (τ = e^(-∫A/C)/B, g = A τ), or else γ = ∂x(f_y/f_yy)/∂y(f_y/f_yy) is a
# function of x and (γ f_y - γ' - f_x)/(f + γ) = G(x) (τ = e^∫G, g = -γ τ)
# (Cheb-Terrab and Roche, pp. 10–12)
function _lie_similar(f::Sym, x::Sym, Y::Sym)
    fy, fyy = diff(f, Y), diff(f, Y, 2)
    # (not for large derivatives: cancelling those of -tan(√(x² + y²) + atan(x/y)) took
    # minutes)
    _nodes(fy) + _nodes(fyy) > 150 && return Tuple{Sym,Sym}[]
    iszero(_ode_tidy(fyy)) && return Tuple{Sym,Sym}[]
    fac = _ode_tidy(cancel(fy / fyy))
    if !has(fac, x) && !has(fac, Y)
        Cc = fac
        B = _ode_tidy(simplify(fy * Cc * exp(-Y / Cc)))
        has(B, Y) && return Tuple{Sym,Sym}[]
        A = _ode_tidy(simplify(f - B * exp(Y / Cc)))
        has(A, Y) && return Tuple{Sym,Sym}[]
        I = _integrate(_ode_tidy(A / Cc), x)
        _hasfn(I, :Integral) && return Tuple{Sym,Sym}[]
        τ = _ode_tidy(exp(-I) / B)
        return [(τ, _ode_tidy(A * τ))]
    end
    γ = _ode_tidy(cancel(diff(fac, x) / diff(fac, Y)))
    has(γ, Y) && return Tuple{Sym,Sym}[]
    G = _ode_tidy(cancel((γ * fy - diff(γ, x) - diff(f, x)) / (f + γ)))
    τ = _lie_quad(G, x, Y)
    τ === nothing ? Tuple{Sym,Sym}[] : [(τ, _ode_tidy(-τ * γ))]
end

# abaco2_unique_unknown: for each non-integer power u of an expression in x and y in f,
# R = u_y/u_x; symmetries tangent to u's level sets: (1, -1/R), (-R, 1), and with R =
# X(x) Y(y), (X, -1/Y) and (-Y, 1/X) (Cheb-Terrab and Roche, pp. 10–12)
function _lie_unknown(f::Sym, x::Sym, Y::Sym)
    us = Sym[]
    _replace_walk(f) do t
        if t.kind == POW && has(t.args[1], x) && has(t.args[1], Y) && !(t.args[2].kind == NUMBER && _isint(t.args[2].num))
            any(u -> _eq(u, t), us) || push!(us, t)
        elseif t.kind == MUL
            for (b, e) in zip(t.args, t.exps)
                if has(b, x) && has(b, Y) && !(e.kind == NUMBER && _isint(e.num))
                    u = b^e
                    any(v -> _eq(v, u), us) || push!(us, u)
                end
            end
        end
        nothing
    end
    out = Tuple{Sym,Sym}[]
    for u in us
        ux = diff(u, x)
        iszero(ux) && continue
        R = _ode_tidy(cancel(diff(u, Y) / ux))
        iszero(R) && continue
        push!(out, (ONE, _ode_tidy(-1 / R)), (_ode_tidy(-R), ONE))
        X, Yp = _ode_split(R, x, Y)
        X === nothing || push!(out, (X, _ode_tidy(-1 / Yp)), (_ode_tidy(-Yp), 1 / X))
    end
    out
end

# abaco2_unique_general: ξ = ξ(x)… η = η(y) found with no assumption on f, from the
# invariants A = f_xy, B = f_yy + f_y², C = f_xx - f_x² (Cheb-Terrab and Roche, pp. 10–12,
# as SymPy has it)
function _lie_general(f::Sym, x::Sym, Y::Sym)
    # (f rational and small only: simplifying the invariants of y' = y²/(sin(y - x) - x² +
    # 2xy) took 20 minutes; for a rational f, cancel suffices)
    n, d = numer_denom(cancel(together(f)))
    (_nodes(f) <= 40 && _ispoly_in_all(n) && _ispoly_in_all(d)) || return Tuple{Sym,Sym}[]
    t(e) = cancel(together(e))
    hx, hy = diff(f, x), diff(f, Y)
    A, B, C = t(diff(hx, Y)), t(diff(hy, Y) + hy^2), t(diff(hx, x) - hx^2)
    (iszero(A) || iszero(B) || iszero(C)) && return Tuple{Sym,Sym}[]
    Ax, Ay = diff(A, x), diff(A, Y)
    Axy, Axx, Ayy = diff(Ax, Y), diff(Ax, x), diff(Ay, Y)
    D = t((2Axy + hx * Ay - Ax * hy + (hx * hy + 2A) * A) * A - 3Ax * Ay)
    if iszero(D)
        E1 = t(3Ax^2 + ((hx^2 + 2C) * A - 2Axx) * A)
        iszero(E1) && return Tuple{Sym,Sym}[]
        iszero(t((2Ayy + (2B - hy^2) * A) * A - 3Ay^2)) || return Tuple{Sym,Sym}[]
        iszero(t(E1 * ((28Ax + 4hx * A) * A^3 - E1 * (hy * A + Ay)) - diff(E1, x) * 8A^4)) || return Tuple{Sym,Sym}[]
        e = _ode_tidy(cancel((4A^3 * (Ax - hx * A) + E1 * (hy * A - Ay)) / (2A * E1)))
        η = _lie_quad(e, Y, x)
        η === nothing && return Tuple{Sym,Sym}[]
        ξ = _ode_tidy(-4A^3 * η / E1)
        return has(ξ, Y) ? Tuple{Sym,Sym}[] : [(ξ, η)]
    end
    E1 = t((2Ayy + (2B - hy^2) * A) * A - 3Ay^2)
    iszero(E1) && return Tuple{Sym,Sym}[]
    iszero(t(4A^3 * D - D^2 + E1 * ((2Axx - (hx^2 + 2C) * A) * A - 3Ax^2))) || return Tuple{Sym,Sym}[]
    iszero(t(-(A * D) * diff(E1, Y) + ((diff(E1, x) - hy * D) * A + 3Ay * D + (A * hx - 3Ax) * E1) * E1)) ||
        return Tuple{Sym,Sym}[]
    e = _ode_tidy(cancel(((A * hx - Ax) * E1 - (Ay + A * hy) * D) / (2A * D)))
    η = _lie_quad(e, Y, x)
    η === nothing && return Tuple{Sym,Sym}[]
    ξ = _ode_tidy(-E1 * η / D)
    has(ξ, Y) ? Tuple{Sym,Sym}[] : [(ξ, η)]
end

# chi: χ = η - f ξ a polynomial in x and y of degree ≤ d with χ_x + f χ_y - f_y χ = 0
# (f rational); then (0, χ) is a symmetry, and 1/χ an integrating factor (Cheb-Terrab,
# Duarte and da Mota, Computer algebra solving of first order ODEs using symmetry
# methods, p. 8)
function _lie_chi(f::Sym, x::Sym, Y::Sym, d::Int)
    ms = Sym[x^i * Y^j for i in 0:d for j in 0:(d - i)]
    cs = [Sym(Symbol("_lie_c", k)) for k in eachindex(ms)]
    χ = _add_many(c * m for (c, m) in zip(cs, ms))
    E = diff(χ, x) + f * diff(χ, Y) - diff(f, Y) * χ
    n = numer_denom(cancel(together(E)))[1]
    Pn = try Poly{Sym}(expand(n), [x, Y]) catch; return Tuple{Sym,Sym}[] end
    eqs = Relation[Relation(:eq, c, ZERO) for c in coefficients(Pn) if !iszero(c)]
    (isempty(eqs) || any(e -> has(e.lhs, x) || has(e.lhs, Y), eqs)) && return Tuple{Sym,Sym}[]
    sols = try _solve_generic(eqs, cs) catch err; err isa ArgumentError || rethrow(); return Tuple{Sym,Sym}[] end
    (sols isa AbstractVector && !isempty(sols) && sols[1] isa AbstractDict) || return Tuple{Sym,Sym}[]
    s = sols[1]
    free = [c for c in cs if _eq(get(s, c, c), c)]
    out = Tuple{Sym,Sym}[]
    for c0 in free
        vals = [c => (_eq(c, c0) ? ONE : ZERO) for c in free]
        sub = [c => (_eq(get(s, c, c), c) ? (_eq(c, c0) ? ONE : ZERO) : subs(s[c], vals...)) for c in cs]
        χv = _ode_tidy(subs(χ, sub...))
        iszero(χv) || push!(out, (ZERO, χv))
    end
    sort!(out; by = q -> _nodes(q[2]))
end

# the determining equation η_x + (η_y - ξ_x) f - ξ_y f² - ξ f_x - η f_y = 0, simplified
_lie_determining(ξ, η, f, x, Y) = _ode_tidy(simplify(diff(η, x) + (diff(η, Y) - diff(ξ, x)) * f -
                                                     diff(ξ, Y) * f^2 - ξ * diff(f, x) - η * diff(f, Y)))

# infinitesimals with one of ξ, η zero, the other a quadrature (abaco1 in SymPy):
# ξ = 0: η(x) with η'/η = f_y, η(y) with η'/η = f_y/f, η = yᵏ A(x) with A'/A = f_y - k f/y
# (k = f_yy/∂_y(f/y) a constant); η = 0: ξ(x) with ξ'/ξ = -f_x/f, ξ(y) with ξ'/ξ = h_x
# (h = 1/f), ξ = xᵏ B(y) with B'/B = h_x - k h/x (k = h_xx/∂_x(h/x)): an equation linear or
# Bernoulli in x(y), y' = 1/(eʸ - x), has ξ = e^(-y)
function _lie_simple(f::Sym, x::Sym, Y::Sym)
    out = Tuple{Sym,Sym}[]
    q(e) = _ode_tidy(simplify(e))
    function quad(r, v)                       # exp(∫ r dv), or nothing
        (has(r, v === x ? Y : x)) && return nothing
        I = _integrate(r, v)
        _hasfn(I, :Integral) ? nothing : _ode_tidy(exp(I))
    end
    function add(ξ, η)
        (ξ === nothing || η === nothing) && return
        iszero(_ode_tidy(η - f * ξ)) && return
        iszero(_lie_determining(ξ, η, f, x, Y)) || return
        any(p -> _eq(p[1], ξ) && _eq(p[2], η), out) || push!(out, (ξ, η))
    end
    h = q(1 / f)
    fy, hx = q(diff(f, Y)), q(diff(h, x))
    try
        add(ZERO, quad(fy, x))
        add(ZERO, quad(q(fy / f), Y))
        add(quad(q(-diff(f, x) / f), x), ZERO)
        add(quad(hx, Y), ZERO)
        k = q(diff(f, Y, 2) / diff(f / Y, Y))
        if !has(k, x) && !has(k, Y)
            A = quad(q(fy - k * f / Y), x)
            A === nothing || add(ZERO, _ode_tidy(Y^k * A))
        end
        k = q(diff(h, x, 2) / diff(h / x, x))
        if !has(k, x) && !has(k, Y)
            B = quad(q(hx - k * h / x), Y)
            B === nothing || add(_ode_tidy(x^k * B), ZERO)
        end
    catch err
        err isa Union{ArgumentError,DivisionByZero,DomainError} || rethrow()
    end
    out
end

# polynomial infinitesimals of degree d: the determining equation's numerator, a
# polynomial in x and y, vanishes; its coefficients are linear in those of ξ and η. One
# pair for each free coefficient (set to 1, the others 0), η - f ξ ≢ 0, the simplest
# first
function _lie_polynomial(f::Sym, x::Sym, Y::Sym, d::Int)
    ms = Sym[x^i * Y^j for i in 0:d for j in 0:(d - i)]
    A = [Sym(Symbol("_lie_a", k)) for k in eachindex(ms)]
    B = [Sym(Symbol("_lie_b", k)) for k in eachindex(ms)]
    ξ, η = _add_many(c * m for (c, m) in zip(A, ms)), _add_many(c * m for (c, m) in zip(B, ms))
    fx, fy = diff(f, x), diff(f, Y)
    E = diff(η, x) + (diff(η, Y) - diff(ξ, x)) * f - diff(ξ, Y) * f^2 - ξ * fx - η * fy
    n = numer_denom(cancel(together(E)))[1]
    Pn = try Poly{Sym}(expand(n), [x, Y]) catch; return Tuple{Sym,Sym}[] end
    eqs = Relation[Relation(:eq, c, ZERO) for c in coefficients(Pn) if !iszero(c)]
    any(e -> has(e.lhs, x) || has(e.lhs, Y), eqs) && return Tuple{Sym,Sym}[]
    out = [q for q in _lie_basis(eqs, [A; B], ξ, η) if !iszero(_ode_tidy(q[2] - f * q[1]))]
    sort!(out; by = q -> _nodes(_ode_tidy(q[2] - f * q[1])))
end

# a symmetry (ξ, η) gives the integrating factor μ = 1/(η - f ξ) of dy - f dx: φ = ∫ M dx +
# h(y) with M = -f μ, N = μ (y' = (y³ + x²y - x - y)/(xy² + x³ + y - x), rotations ξ = -y,
# η = x: φ = atan(y/x) - (x² + y²)/2 … a constant)
#
# Else canonical coordinates (r, s) of the symmetry, where it is a translation of s: the
# equation is ds/dr = F(r), s - ∫ F dr = C, a definite integral from a point r₀ when ∫ F
# has no closed form (y' = y²/(sin(y - x) - x² + 2xy), ξ = η = y²: r = y - x, s = -1/y,
# -1/y - ∫ dr/(r² - sin r) = C). Elementary solutions first, from any symmetry.
function _ode_lie(P::_ODE, f::Sym, a::Sym, C::Sym)
    Y0, x = P.ys[1], P.x
    fallback = nothing
    for (_, gen) in _lie_generators(f, x, Y0)
        for (ξ, η) in gen()
            # (μ is an integrating factor of any symmetry the determining equation holds for;
            # a large integrand is not tried: integrating it can take minutes)
            μ = _ode_tidy(1 / (η - f * ξ))
            M, N = _ode_tidy(-f * μ), μ
            if _nodes(M) <= 300
                I = _integrate(M, x)
                hp = _ode_tidy(simplify(N - diff(I, Y0)))
                has(hp, x) || return (:implicit, _ode_tidy(I + _integrate(hp, Y0)))
            end
            r = try _lie_canonical_solution(P, f, ξ, η) catch err; err isa InterruptException && rethrow(); nothing end
            r === nothing && continue
            _hasfn(r[2], :Integral) || return r
            fallback === nothing && (fallback = r)
        end
    end
    fallback
end

# s - ∫ F(r) dr with (r, s) canonical coordinates of the symmetry (ξ, η), or nothing:
# ds/dr = (s_x + f s_y)/(r_x + f r_y) is a function of r alone
function _lie_canonical_solution(P::_ODE, f::Sym, ξ::Sym, η::Sym)
    Y, x = P.ys[1], P.x
    R = Sym(:_lie_R)
    rs = _lie_canonical(P, ξ, η, R)
    rs === nothing && return nothing
    r, s, branch = rs
    F = _ode_tidy((diff(s, x) + f * diff(s, Y)) / (diff(r, x) + f * diff(r, Y)))
    _nodes(F) > 300 && return nothing
    Fr = _lie_on_level(F, r, R, x, Y, branch)
    Fr === nothing && return nothing
    # (no antiderivative: ∫ from a point r₀ where F is finite, the variable named r)
    G = _ode_antider_to(P, Fr, R, r, :r)
    G === nothing ? nothing : (:implicit, _hasfn(G, :Integral) ? s - G : _ode_tidy(s - G))
end

# canonical coordinates (r, s, branch) of the symmetry (ξ, η), ξ r_x + η r_y = 0 and
# ξ s_x + η s_y = 1, or nothing: r a first integral of ξ y' = η by the elementary
# methods, s = ∫ dx/ξ on the level curve r = R (y solved for), or ∫ dy/η (x solved for);
# branch the solution y = y(x, R) (or x = x(y, R)) used, nothing when r is x or y
function _lie_canonical(P::_ODE, ξ::Sym, η::Sym, R::Sym)
    Y, Y1, x = P.ys[1], P.ys[2], P.x
    if iszero(ξ) || iszero(η)
        r, w, v = iszero(ξ) ? (x, η, Y) : (Y, ξ, x)
        s = _integrate(_ode_tidy(1 / w), v)
        return _hasfn(s, :Integral) ? nothing : (r, _ode_tidy(s), nothing)
    end
    C = Sym(:_lie_C)
    Q = _ODE(ξ * Y1 - η, P.ys, x, P.yx, 1)
    g = _ode_tidy(η / ξ)
    r = nothing
    for m in (_ode_separable, _ode_bernoulli, _ode_homogeneous, _ode_exact)
        q = try m(Q, g, ξ, C) catch err; err isa InterruptException && rethrow(); nothing end
        q === nothing && continue
        φ = q[2]
        if q[1] === :explicit
            cs = try _solve_generic(Y ~ φ, C) catch; Sym[] end
            (cs isa AbstractVector && !(cs isa Cases) && length(cs) == 1) || continue
            φ = cs[1]
        end
        (_hasfn(φ, :Integral) || !has(φ, Y) && !has(φ, x)) && continue
        r = _ode_tidy(φ)
        break
    end
    r === nothing && return nothing
    for (v, w, o) in ((Y, ξ, x), (x, η, Y))
        has(r, v) || continue
        vs = try _solve_generic(r ~ R, v) catch err; err isa InterruptException && rethrow(); Sym[] end
        (vs isa AbstractVector && !(vs isa Cases)) || continue
        for vr in vs
            has(vr, v) && continue
            h = _ode_tidy(1 / subs(w, v => vr))
            _nodes(h) > 200 && continue
            s = _integrate(h, o)
            _hasfn(s, :Integral) && continue
            s = _ode_tidy(subs(s, R => r))
            z = _ode_tidy(ξ * diff(s, x) + η * diff(s, Y) - 1)
            (iszero(z) || _ode_numzero(z, free_symbols(z)) === true) && return (r, s, v => vr)
        end
    end
    nothing
end

# F(x, y), a function of r(x, y) alone, as a function of R: on the level curve r = R
# (y, or x, solved for), at a point of the other variable, checked at another. The branch
# s came from first (rotations, s = -asin(x/√(x² + y²)) from y = √(2R - x²): on the
# other branch, y < 0, F has the opposite sign)
function _lie_on_level(F::Sym, r::Sym, R::Sym, x::Sym, Y::Sym, branch; extra::Vector{Sym} = Sym[])
    v, o = has(r, Y) ? (Y, x) : (x, Y)
    at = [R => Sym(3 // 2); [e => Sym(5 // 3) for e in extra]]
    vs = if _eq(r, v)
        [R]
    elseif branch !== nothing
        v, o = branch[1], _eq(branch[1], Y) ? x : Y
        [branch[2]]
    else
        q = try _solve_generic(r ~ R, v) catch err; err isa InterruptException && rethrow(); Sym[] end
        (q isa AbstractVector && !(q isa Cases)) ? q : Sym[]
    end
    for vr in vs
        has(vr, v) && continue
        Fv = _ode_tidy(subs(F, v => vr))
        has(Fv, o) || return Fv
        for o0 in (ZERO, ONE, Sym(2))
            Fval = try _ode_tidy(subs(Fv, o => o0)) catch err; err isa InterruptException && rethrow(); continue end
            val = try _evalc(subs(Fval, at...)) catch; continue end
            (val isa Number && isfinite(val)) || continue
            o1 = o0 + Sym(3 // 7)
            z = Fval - subs(Fv, o => o1)
            _ode_numzero(z, Sym[R; extra]) === true && return Fval
        end
    end
    nothing
end

## Lie symmetries of second-order equations: y'' = ω(x, y, y')

# A point symmetry (ξ, η) reduces the order: in its canonical coordinates (r, s) the
# equation does not contain s, so v = ds/dr satisfies a first-order equation
# v' = Ω(r, v); its solution v = g(r, C1) gives s - ∫ g dr = C2. (x²y'' = (y - xy')²/y
# ... ; y'' = y'/x + y³/x⁴ … scaling symmetries ξ = x, η = k y.)
function _ode_lie2(P::_ODE, Cs)
    P.n == 2 || return nothing
    Y0, Y1, Y2 = P.ys
    x = P.x
    a = diff(P.F, Y2)
    (iszero(a) || has(a, Y2)) && return nothing
    ω = _ode_tidy(-subs(P.F, Y2 => ZERO) / a)
    _nodes(ω) > 150 && return nothing
    tried = Tuple{Sym,Sym}[]
    # an answer with an unevaluated integral, or through lambertw (whose principal branch
    # gives part of the family only), if no other
    fallback = nothing
    for d in 1:2
        for (ξ, η) in _lie2_polynomial(ω, x, Y0, Y1, d)
            any(t -> _eq(t[1], ξ) && _eq(t[2], η), tried) && continue
            push!(tried, (ξ, η))
            partial = Ref(false)
            r = try _lie2_reduce(P, ω, ξ, η, Cs; partial) catch err; err isa InterruptException && rethrow(); nothing end
            r === nothing && continue
            (_lie2_unevaluated(r) || partial[]) || return r
            fallback === nothing && (fallback = r)
        end
    end
    fallback
end
_lie2_unevaluated(r) = r[1] === :several ? all(_lie2_unevaluated, r[2]) : _hasfn(r[2], :Integral)

# polynomial infinitesimals of degree d for y'' = ω: the determining equation
# η⁽²⁾ = ξ ω_x + η ω_y + η⁽¹⁾ ω_p, with η⁽¹⁾ = Dη - p Dξ, η⁽²⁾ = Dη⁽¹⁾ - ω Dξ and
# D = ∂x + p ∂y + ω ∂p. Its numerator is a polynomial in x, y, p and the other
# functions in it (taken as further variables, a sufficient condition: eʸ, log x); its
# coefficients are linear in those of ξ and η. One pair for each free coefficient.
function _lie2_polynomial(ω::Sym, x::Sym, Y::Sym, p::Sym, d::Int)
    ms = Sym[x^i * Y^j for i in 0:d for j in 0:(d - i)]
    A = [Sym(Symbol("_lie_a", k)) for k in eachindex(ms)]
    B = [Sym(Symbol("_lie_b", k)) for k in eachindex(ms)]
    ξ, η = _add_many(c * m for (c, m) in zip(A, ms)), _add_many(c * m for (c, m) in zip(B, ms))
    D(g) = diff(g, x) + p * diff(g, Y) + ω * diff(g, p)
    Dξ = D(ξ)
    η1 = D(η) - p * Dξ
    η2 = D(η1) - ω * Dξ
    E = η2 - ξ * diff(ω, x) - η * diff(ω, Y) - η1 * diff(ω, p)
    n = expand(numer_denom(cancel(together(E)))[1])
    ks = Sym[]
    n = _lie2_kernels!(ks, n, Sym[x, Y, p])
    K = [Sym(Symbol("_lie_k", i)) for i in eachindex(ks)]
    n = subs(n, (k => Kk for (k, Kk) in zip(ks, K))...)
    Pn = try Poly{Sym}(expand(n), [x, Y, p, K...]) catch; return Tuple{Sym,Sym}[] end
    eqs = Relation[Relation(:eq, c, ZERO) for c in coefficients(Pn) if !iszero(c)]
    any(e -> any(v -> has(e.lhs, v), [x, Y, p]), eqs) && return Tuple{Sym,Sym}[]
    _lie_basis(eqs, [A; B], ξ, η)
end

# the non-polynomial parts of e in vars (functions, non-integer powers), each once
function _lie2_kernels!(ks::Vector{Sym}, e::Sym, vars::Vector{Sym})
    any(v -> has(e, v), vars) || return e
    k = e.kind
    (k == SYMBOL || k == PARAMETER) && return e
    if k == ADD || k == MUL
        for q in arguments(e); _lie2_kernels!(ks, q, vars); end
        return e
    end
    if k == POW && e.args[2].kind == NUMBER && isinteger(e.args[2].num) && !_eq(e.args[1], E)
        _lie2_kernels!(ks, e.args[1], vars)
        return e
    end
    any(q -> _eq(q, e), ks) || push!(ks, e)
    e
end

# the solutions of the linear equations eqs in the coefficients cs, one pair (ξ, η) for
# each free coefficient (set to 1, the others 0), the nonzero ones
function _lie_basis(eqs, cs::Vector{Sym}, ξ::Sym, η::Sym)
    sols = isempty(eqs) ? [Dict{Sym,Sym}()] :
           (try _solve_generic(eqs, cs) catch err; err isa ArgumentError || rethrow(); return Tuple{Sym,Sym}[] end)
    (sols isa AbstractVector && !isempty(sols)) || return Tuple{Sym,Sym}[]
    s = sols[1]
    s isa AbstractDict || return Tuple{Sym,Sym}[]
    free = [c for c in cs if _eq(get(s, c, c), c)]
    out = Tuple{Sym,Sym}[]
    for c0 in free
        vals = [c => (_eq(c, c0) ? ONE : ZERO) for c in free]
        sub = [c => (_eq(get(s, c, c), c) ? (_eq(c, c0) ? ONE : ZERO) : subs(s[c], vals...)) for c in cs]
        ξv, ηv = _ode_tidy(subs(ξ, sub...)), _ode_tidy(subs(η, sub...))
        (iszero(ξv) && iszero(ηv)) && continue
        push!(out, (ξv, ηv))
    end
    out
end

# the order reduced by the symmetry (ξ, η): canonical coordinates (r, s), v = ds/dr =
# (s_x + s_y p)/(r_x + r_y p), v' = (v_x + v_y p + v_p ω)/(r_x + r_y p) = Ω(r, v);
# its solution v = g(r, C1) (or φ(r, v) = C1 with one solution for v), s - ∫ g dr = C2
function _lie2_reduce(P::_ODE, ω::Sym, ξ::Sym, η::Sym, Cs; partial::Ref{Bool} = Ref(false))
    Y0, Y1 = P.ys[1], P.ys[2]
    x = P.x
    R = Sym(:_lie_R)
    rs = _lie_canonical(P, ξ, η, R)
    rs === nothing && return nothing
    r, s, branch = rs
    den = _ode_tidy(diff(r, x) + diff(r, Y0) * Y1)
    iszero(den) && return nothing
    V = _ode_tidy((diff(s, x) + diff(s, Y0) * Y1) / den)
    W = _ode_tidy((diff(V, x) + diff(V, Y0) * Y1 + diff(V, Y1) * ω) / den)
    _nodes(W) > 400 && return nothing
    v = Sym(:_lie_v)
    pden = _ode_tidy(diff(s, Y0) - v * diff(r, Y0))
    iszero(pden) && return nothing
    pv = _ode_tidy((v * diff(r, x) - diff(s, x)) / pden)
    Wv = _ode_tidy(subs(W, Y1 => pv))
    Ω = _lie_on_level(Wv, r, R, x, Y0, branch; extra = Sym[v])
    Ω === nothing && return nothing
    V0, V1 = Sym(:_lie_V0), Sym(:_lie_V1)
    Q = _ODE(V1 - subs(Ω, v => V0), [V0, V1], R, P.yx, 1)
    sol = _ode_solve(Q, Cs[1:1])
    sol === nothing && return nothing
    kind, g = sol
    kind === :several && return nothing
    gs = if kind === :implicit
        # (several branches of v: y'' + y'/x + eʸ = 0 has v = ±1/√(2C1 - eʳ/2))
        q = try _solve_generic(g ~ Cs[1], V0) catch; Sym[] end
        (q isa AbstractVector && !(q isa Cases)) ? Sym[_ode_tidy(gi) for gi in q if !has(gi, V0)] : Sym[]
    else
        Sym[g]
    end
    out = Tuple{Symbol,Sym}[]
    unevaluated = Tuple{Symbol,Sym}[]
    viaW = Tuple{Symbol,Sym}[]
    for gi in gs
        # (in closed form, or a definite integral: y'' = y'/x + y³/x⁴ and Lane–Emden's n = 5
        # are elliptic; those go in `unevaluated`)
        G = _ode_antider_to(P, gi, R, r, :r)
        G === nothing && continue
        S = _ode_tidy(s - G)
        if _hasfn(G, :Integral)
            push!(unevaluated, (:implicit, S))
            continue
        end
        # (through lambertw: its principal branch, real for arguments ≥ -1/e only, gives
        # part of the family; x²y y'' = (y - xy')² by ξ = x was -C1 x e^(-C2 - e^C2/x - 1),
        # the e^(-c/x) with c > 0 only, once ∫ dR/(R - e^(-C1 - W(-e^(-C1-1)/R) - 1)) was
        # done)
        dest = _hasfn(gi, :lambertw) || _hasfn(G, :lambertw) ? viaW : out
        ys = try _solve_generic(S ~ Cs[2], Y0) catch; Sym[] end
        if ys isa AbstractVector && !(ys isa Cases) && length(ys) == 1 && !has(ys[1], Y0)
            push!(dest, (:explicit, _ode_absorb(_ode_tidy(ys[1]), Cs)))
        else
            push!(dest, (:implicit, S))
        end
    end
    # (branches in closed form when there are any: x²y y'' = (y - xy')² has one, and one
    # with an integral of a lambertw); else through lambertw, flagged so a symmetry with
    # no lambertw is preferred
    isempty(out) && !isempty(viaW) && (out = viaW; partial[] = true)
    isempty(out) && (out = unevaluated)
    isempty(out) ? nothing : length(out) == 1 ? out[1] : (:several, out)
end

## Abel: y' = f₃ y³ + f₂ y² + f₁ y + f₀ (first kind), (y + g) y' = f₂ y² + f₁ y + f₀ (second)

# The first kind in canonical form: y = E z - h (h = f₂/(3f₃), E = e^(∫p)) and ξ = ∫ f₃ E² dx
# give dz/dξ = z³ + Φ; with the invariant Φ constant, separable: ∫ dz/(z³ + Φ) = ξ + C
# (y' = y³ + y + e^(3x): z = e^(-x) y, ξ = e^(2x)/2, Φ = 1). The second kind through
# y + g = 1/u, an equation of the first kind in u.
function _ode_abel(P::_ODE, f::Sym, a::Sym, C::Sym)
    Y, x = P.ys[1], P.x
    n, d = numer_denom(_ode_tidy(f))
    if has(d, Y)
        # (y + g) y' = M(y), M quadratic: u = 1/(y + g)
        d1 = _ode_tidy(diff(d, Y))
        (has(d1, Y) || iszero(d1)) && return nothing
        g = _ode_tidy(subs(d, Y => ZERO) / d1)
        M = _ode_tidy(n / d1)
        u = Sym(:_ode_abel_u)
        # y' = -u'/u² - g': u' = -u² (M(1/u - g) u + g')
        F = _ode_tidy(expand(-u^2 * (subs(M, Y => 1 / u - g) * u + diff(g, x))))
        φ = _ode_abel1(F, x, u)
        φ === nothing && return nothing
        return (:implicit, _ode_tidy(subs(φ, u => 1 / (Y + g))))
    end
    φ = _ode_abel1(_ode_tidy(f), x, Y)
    φ === nothing ? nothing : (:implicit, φ)
end

# φ(x, y) = C for y' = F, F a cubic in y (nothing otherwise, or Φ not constant)
function _ode_abel1(F::Sym, x::Sym, Y::Sym)
    e = expand(F)
    c = [_ode_tidy(_ode_coeff(e, Y, k)) for k in 0:3]
    any(q -> has(q, Y), c) && return nothing
    iszero(c[4]) && return nothing
    iszero(_ode_tidy(e - sum(c[k + 1] * Y^k for k in 0:3))) || return nothing
    f0, f1, f2, f3 = c
    # (a cubic with neither constant nor linear term in the shifted variable is Bernoulli,
    # and separable cubics are done before)
    h = _ode_tidy(f2 / (3 * f3))
    p = _ode_tidy(f1 - f2^2 / (3 * f3))
    q = _ode_tidy(f0 - f1 * f2 / (3 * f3) + 2 * f2^3 / (27 * f3^2) + diff(h, x))
    E = _ode_tidy(exp(_integrate(p, x)))
    _hasfn(E, :Integral) && return nothing
    Φ = _ode_tidy(simplify(q / (f3 * E^3)))
    has(Φ, x) && return nothing
    ξ = _integrate(_ode_tidy(f3 * E^2), x)
    _hasfn(ξ, :Integral) && return nothing
    z = Sym(:_ode_abel_z)
    G = _integrate(_ode_tidy(1 / (z^3 + Φ)), z)
    _hasfn(G, :Integral) && return nothing
    _ode_tidy(subs(G, z => (Y + h) / E) - ξ)
end

## Riccati: y' = q₀ + q₁ y + q₂ y²

# y = -u'/(q₂ u) makes u'' - (q₁ + q₂'/q₂) u' + q₀ q₂ u = 0, linear, solved by the
# methods above (constant coefficients, Cauchy–Euler); u = C u₁ + u₂ gives y with one
# constant. Else a particular solution y₁ = c xᵏ or c eᵏˣ, and y = y₁ + 1/v with v linear:
# v' = -(q₁ + 2 q₂ y₁) v - q₂.
function _ode_riccati(P::_ODE, f::Sym, a::Sym, C::Sym)
    Y0, x = P.ys[1], P.x
    q2 = _ode_tidy(diff(f, Y0, 2) / 2)
    q1 = _ode_tidy(subs(diff(f, Y0), Y0 => ZERO))
    q0 = _ode_tidy(subs(f, Y0 => ZERO))
    (iszero(q2) || any(q -> has(q, Y0), (q0, q1, q2))) && return nothing
    iszero(_ode_tidy(f - q0 - q1 * Y0 - q2 * Y0^2)) || return nothing
    r = _ode_riccati_linear(P, q0, q1, q2, C)
    r === nothing || return r
    _ode_riccati_particular(P, q0, q1, q2, C)
end

function _ode_riccati_linear(P::_ODE, q0, q1, q2, C)
    x = P.x
    U = [Sym(Symbol("_ode_u", k)) for k in 0:2]
    G = U[3] - _ode_tidy(q1 + diff(q2, x) / q2) * U[2] + _ode_tidy(q0 * q2) * U[1]
    C2 = Sym(:_ode_C2)
    sol = _ode_linear(_ODE(G, U, x, P.yx, 2), [C, C2])
    sol === nothing && return nothing
    u = subs(sol[2], C2 => ONE)
    (has(u, C) && !_hasfn(u, :Integral)) || return nothing
    (:explicit, _ode_tidy(_bessel_lower(-diff(u, x) / (q2 * u))))
end

function _ode_riccati_particular(P::_ODE, q0, q1, q2, C)
    x, c = P.x, Sym(:_ode_c)
    # y₁ = -u'/(q₂ u) from a solution u = p(x) e^(∫ω) of the linear form u'' = r u, r a
    # polynomial (q₂ constant, q₁ = 0): y' = x² - 5 - y² has y₁ = -x + 4x/(2x² - 1)
    # (Kovacic's first case; SymPy #31017)
    if iszero(q1) && !has(q2, x)
        u = _ode_kovacic_poly(_ode_tidy(-q0 * q2), x)
        if u !== nothing
            y1v = _ode_tidy(-diff(u, x) / (q2 * u))
            if iszero(_ode_tidy(diff(y1v, x) - q0 - q2 * y1v^2))
                p = _ode_tidy(2q2 * y1v)
                μ = _ode_tidy(exp(_integrate(p, x)))
                v = _ode_tidy((_integrate(_ode_tidy(-μ * q2), x) + C) / μ)
                return (:explicit, _ode_tidy(y1v + 1 / v))
            end
        end
    end
    for y1 in (c, c * x, c / x, c * x^2, c / x^2, c * exp(x), c * exp(-x), c * exp(2x), c * exp(-2x))
        res = _ode_tidy(diff(y1, x) - q0 - q1 * y1 - q2 * y1^2)
        n, _ = numer_denom(res)
        has(n, c) || continue
        cs = try _solve_generic(expand(n) ~ 0, c) catch; continue end
        for cv in cs
            has(cv, x) && continue                    # c must be a constant
            y1v = _ode_tidy(subs(y1, c => cv))
            iszero(y1v) && continue
            iszero(_ode_tidy(subs(res, c => cv))) || continue
            # v' + (q₁ + 2 q₂ y₁) v = -q₂
            p = _ode_tidy(q1 + 2q2 * y1v)
            μ = _ode_tidy(exp(_integrate(p, x)))
            v = _ode_tidy((_integrate(_ode_tidy(-μ * q2), x) + C) / μ)
            return (:explicit, _ode_tidy(y1v + 1 / v))
        end
    end
    nothing
end

# a solution u = p(x) e^(∫ω) of u'' = r u, r a polynomial of even degree 2n ≥ 2, p and ω
# polynomials: ω the polynomial part of ±√r, then p'' + 2ω p' + (ω' + ω² - r) p = 0, whose
# leading terms fix p's degree (u'' = (x² - 5)u: ω = -x, p = x² - 1/2). nothing if none
function _ode_kovacic_poly(r::Sym, x::Sym)
    has(r, x) || return nothing
    rp = try Poly{Sym}(expand(r), [x]) catch err; err isa ArgumentError || rethrow(); return nothing end
    m = degree(rp, x)
    (m >= 2 && iseven(m)) || return nothing
    n = m ÷ 2
    re = expand(r)
    s = sqrt(coeff(re, x, m))
    cs = [Sym(Symbol("_ode_w", k)) for k in 0:(n - 1)]
    ω = s * x^n + _add_many(cs[k + 1] * x^k for k in 0:(n - 1))
    d2 = expand(ω^2 - re)
    eqs = Relation[Relation(:eq, coeff(d2, x, k), ZERO) for k in n:(2n - 1)]
    sol = try _solve_generic(eqs, cs) catch err; err isa ArgumentError || rethrow(); return nothing end
    (sol isa AbstractVector && !isempty(sol)) || return nothing
    ω = expand(subs(ω, (k => get(sol[1], k, ZERO) for k in cs)...))
    for sg in (1, -1)
        w = sg * ω
        R = expand(diff(w, x) + w^2 - re)
        d = if iszero(R)
            0
        else
            ρ = coeff(R, x, n - 1)
            dd = -ρ / (2sg * s)
            (dd.kind == NUMBER && isexact(dd.num) && _isint(dd.num) && dd.num >= N0 && dd.num <= 20) || continue
            _toint(dd.num)
        end
        bs = [Sym(Symbol("_ode_b", i)) for i in 0:(d - 1)]
        p = x^d + _add_many(b * x^(i - 1) for (i, b) in enumerate(bs))
        L = expand(diff(p, x, 2) + 2w * diff(p, x) + R * p)
        if !isempty(bs)
            Lp = try Poly{Sym}(L, [x]) catch err; err isa ArgumentError || rethrow(); continue end
            es = Relation[Relation(:eq, Sym(c), ZERO) for c in coefficients(Lp)]
            ps = try _solve_generic(es, bs) catch err; err isa ArgumentError || rethrow(); continue end
            (ps isa AbstractVector && !isempty(ps)) || continue
            p = expand(subs(p, (b => get(ps[1], b, ZERO) for b in bs)...))
        end
        u = p * exp(_integrate(w, x))
        iszero(_ode_tidy(diff(u, x, 2) - re * u)) && return u
    end
    nothing
end

## autonomous: y'' = f(y, y')

# p = y' as a function of s = y, y'' = p dp/ds: a first-order equation for p(s), then
# ∫ ds/p(s) = x + C₂, solved for y where that gives one solution; several branches of p
# (p = ±sqrt(…)) give a solution each (:several).
function _ode_autonomous(P::_ODE, Cs; implicit::Bool = false)
    bs = _ode_auto_branches(P, Cs; implicit)
    bs === nothing && return nothing
    length(bs) == 1 ? bs[1][1:2] : (:several, [b[1:2] for b in bs])
end

# the solutions, one for each branch p = gᵢ(y) of y': (kind, S, c), S explicit or φ = c.
# With conditions y(a) = v, y'(a) = w, C₁ is fixed first, from the relation between p
# and y at (v, w) (so ∫ dy/p is often elementary when the general one is not), the
# branches through (v, w) kept, and C₂ from y(a) = v
function _ode_auto_branches(P::_ODE, Cs; implicit::Bool = false, conds = nothing)
    P.n == 2 || return nothing
    Y0, Y1, Y2 = P.ys
    x = P.x
    (has(P.F, x) || !has(P.F, Y0)) && return nothing
    s, p0, p1 = Sym(:_ode_s), Sym(:_ode_p0), Sym(:_ode_p1)
    Q = _ODE(expand(subs(P.F, Y0 => s, Y1 => p0, Y2 => p0 * p1)), [p0, p1], s, P.yx, 1)
    sol = _ode_solve(Q, Cs[1:1])
    sol === nothing && return nothing
    kind, g = sol
    C1, C2 = Cs[1], Cs[2]
    if conds !== nothing
        i0, i1 = findfirst(c -> c[1] == 0, conds), findfirst(c -> c[1] == 1, conds)
        (i0 === nothing || i1 === nothing) && return nothing
        _, a, v = conds[i0]
        _, a1, w = conds[i1]
        _eq(a, a1) || return nothing
        c1s = kind === :explicit ? (try _solve_generic(subs(g, s => v) ~ w, C1) catch; Sym[] end) :
              Sym[_ode_tidy(subs(g, s => v, p0 => w))]
        length(c1s) == 1 || return nothing
        g = _ode_tidy(subs(g, C1 => c1s[1]))
        gs = kind === :explicit ? [g] : (try _solve_generic(g ~ c1s[1], p0) catch; Sym[] end)
        v0 = v
        gs = [gi for gi in gs if iszero(_ode_tidy(subs(gi, s => v0) - w))]
    else
        gs = kind === :explicit ? [g] : (try _solve_generic(g ~ C1, p0) catch; Sym[] end)
    end
    # y real: sqrt(exp(2y)) is exp(y)
    gs = [refine(_ode_tidy(gi); assume = Assumptions(s ∈ ℝ)) for gi in gs if !iszero(gi)]
    isempty(gs) && return nothing
    out = Tuple{Symbol,Sym,Sym}[]
    for gi in gs
        h = _ode_tidy(1 / gi)
        H = _ode_tidy(_integrate(h, s))
        if conds !== nothing && _hasfn(H, :Integral)
            # no antiderivative: ∫ᵥʸ dy/p = x - a, a definite integral
            u0 = Sym(P.yx.name)                      # the bound variable named as the function
            u = any(z -> _eq(z, u0), free_symbols(P.F)) ? Sym(:_ode_u) : u0
            push!(out, (:implicit, _mkfn_node(:Integral, Sym[subs(h, s => u), u, v, Y0]) - x, -a))
            continue
        end
        c2 = conds === nothing ? C2 : _ode_tidy(subs(H, s => v) - a)
        ys = implicit || _hasfn(H, :Integral) ? Sym[] : (try _solve_generic(H ~ x + c2, s) catch; Sym[] end)
        conds === nothing || (ys = let a = a, v = v; [yy for yy in ys if iszero(_ode_tidy(subs(yy, x => a) - v))] end)
        if length(ys) == 1
            push!(out, (:explicit, _ode_tidy(ys[1]), ZERO))
        else
            push!(out, (:implicit, _ode_tidy(subs(H, s => Y0) - x), c2))
        end
    end
    out
end

## initial conditions

# a condition as (order, point, value)
# c when the conditions are y(a) = c and y⁽ᵏ⁾(a) = 0 for 0 < k < n and the constant c
# satisfies the equation for every x; else nothing
function _ode_equilibrium(P::_ODE, conds)
    any(((o, _, _),) -> o == 0, conds) || return nothing
    # (a constant solution meets several value conditions only when they agree: a
    # boundary-value problem y(0) = 1, y(1) = 0 has none; SymPy #20547)
    vs = [v for (o, _, v) in conds if o == 0]
    all(v -> iszero(expand(v - vs[1])), vs) || return nothing
    c = vs[1]
    all(((o, _, v),) -> o == 0 || iszero(v), conds) || return nothing
    v = try subs(P.F, P.ys[1] => c, (P.ys[i] => ZERO for i in 2:length(P.ys))...) catch err
        _isdivzero(err) && return nothing
        rethrow()
    end
    (iszero(v) || iszero(cancel(v)) || (!_hassymbol(v) && _iszero_value(v))) ? c : nothing
end

function _ode_ic(p::Pair, P::_ODE)
    c = _ode_ic_parts(Sym(p.first))
    c !== nothing && c[1] === P.yx.name && return (c[2], c[3], Sym(p.second))
    throw(ArgumentError("dsolve: an initial condition is y(a) => v or y'(a) => v; got $(p)"))
end

# y(a) or y⁽ᵒ⁾(a) as (name, order, point), or nothing
function _ode_ic_parts(k::Sym)
    k.kind == FN && length(k.args) == 1 && k.name !== :Derivative && return (k.name, 0, k.args[1])
    (_isderivat(k) || (k.kind == FN && k.name === :Derivative && length(k.args) == 2)) || return nothing
    f, t = k.args[1], k.args[2]
    o = 1
    while f.kind == FN && f.name === :Derivative && length(f.args) == 2 && _eq(f.args[2], t)
        o += 1
        f = f.args[1]
    end
    f.kind == FN && length(f.args) == 1 && _eq(f.args[1], t) || return nothing
    # (Derivative(C(L), L), as subs writes y'(z) at z = L: the point is L itself; SymPy #20547)
    (f.name, o, length(k.args) >= 3 ? k.args[3] : t)
end

# An unevaluated antiderivative Integral(f, x) (an unknown forcing P(x)) taken as the
# definite integral from the conditions' point a: ∫ₐˣ f ds is 0 at x = a, which fixes the
# constants (substituting x = a into Integral(f, x) gave Integral(f(a), a); SymPy #27479)
function _from_point(S::Sym, x::Sym, a::Sym)
    _hasfn(S, :Integral) || return S
    k = Ref(0)                         # a dummy variable for each (nested ones differ)
    _replace_walk(S) do e
        (e.kind == FN && e.name === :Integral && length(e.args) == 2 && _eq(e.args[2], x)) || return nothing
        k[] += 1
        s = Sym(Symbol(x.name, "_s", k[] == 1 ? "" : string(k[])))
        _mkfn_node(:Integral, Sym[subs(e.args[1], x => s), s, a, x])
    end
end

# Integral(f, v, a, a) is 0
_empty_integrals(e::Sym) = _hasfn(e, :Integral) ? _replace_walk(e) do t
    _isdefint(t) && _eq(t.args[3], t.args[4]) ? ZERO : nothing
end : e

function _ode_ics(P::_ODE, kind::Symbol, S::Sym, Cs, conds)
    x, Y0 = P.x, P.ys[1]
    allequal(c[2] for c in conds) && (S = _from_point(S, x, conds[1][2]))
    if kind === :explicit
        Se = S
        eqs = [_ode_tidy(subs(diff(Se, x, o), x => a)) ~ v for (o, a, v) in conds]
        # a point where the general solution is singular (log 0 at x = ±1 for Legendre's
        # equation): its constants are not found by substituting; an error, not the general
        # solution with the conditions dropped (SymPy #15113)
        for (e, (o, a, _)) in zip(eqs, conds)
            _has_node(e.lhs, t -> (t.kind in (NUMBER, MUL, ADD) && isfloat(t.num) && !isfinite(Float64(t.num))) ||
                                  (t.kind == ADD && any(c -> isfloat(c) && !isfinite(Float64(c)), t.coefs))) &&
                throw(ArgumentError("dsolve: x = $a is a singular point of the general solution $S; give the conditions at a regular point"))
        end
        used = [C for C in Cs if has(Se, C)]
        # one constant: the equation's solve, which takes C in exp, tan, …; a system's
        # needs it polynomial
        sols = length(eqs) == 1 && length(used) == 1 ? [[used[1] => c] for c in _solve_generic(eqs[1], used[1])] :
               _solve_generic(eqs, used)
        isempty(sols) && throw(ArgumentError("dsolve: no solution satisfies the initial conditions"))
        T = [_ode_tidy(subs(Se, sol...)) for sol in sols]
        T = unique(T)
        length(T) == 1 || return (:several, T, ZERO)
        return (:explicit, T[1], ZERO)
    end
    # implicit φ(x, y) = C: the constants from y(a) = v and the derivatives at a (by
    # implicit differentiation); y solved for where one branch passes through (a, v)
    i0 = findfirst(c -> c[1] == 0, conds)
    i0 === nothing && throw(ArgumentError("dsolve: an implicit solution takes a condition y(a) => v"))
    _, a, v = conds[i0]
    all(c -> _eq(c[2], a), conds) || throw(ArgumentError("dsolve: the conditions for an implicit solution are at one point"))
    Ci = Cs[P.n]
    if P.n == 1
        c = _ode_tidy(subs(S, x => a, Y0 => v))
    else
        ds = _ode_implicit_derivs(P, S)
        eqs = [_ode_tidy(subs(S, x => a, Y0 => v)) ~ Ci;
               [_ode_tidy(subs(ds[o], x => a, Y0 => v)) ~ w for (o, _, w) in conds if o > 0]]
        Sc = S
        sols = _solve_generic(eqs, [C for C in Cs if has(Sc, C) || _eq(C, Ci)])
        length(sols) == 1 || throw(ArgumentError("dsolve: the initial conditions don't fix the constants"))
        S, c = _ode_tidy(subs(S, sols[1]...)), _ode_tidy(subs(Ci, sols[1]...))
    end
    ys = try _solve_generic(S ~ c, Y0) catch; Sym[] end
    good = [y for y in ys if (z = _ode_tidy(subs(y, x => a) - v); iszero(z) || _ode_numzero(z, Sym[]) === true)]
    length(good) == 1 && return (:explicit, _ode_tidy(good[1]), ZERO)
    (:implicit, S, c)
end

## systems: linear, constant coefficients
#
# The equations are put in normal form (each unknown's highest derivative solved for)
# and made a first-order system Z' = M Z + F(t), Z the unknowns and their lower
# derivatives. With M = P J P⁻¹ (Jordan form), the columns of P exp(J t) are solutions;
# a conjugate pair of complex columns is replaced by its real and imaginary parts. A
# particular solution is P exp(J t) ∫ exp(-J t) P⁻¹ F dt, the integrand taken to
# complex exponentials, where t^k e^(a t) integrates in closed form.

function dsolve(eqs::AbstractVector, yxs::AbstractVector, ics::Pair...; method::Symbol = :auto, assume = nothing)
    # facts about the parameters, as for one equation: eigenvalues they show complex give
    # cosines and sines (decided 2026-11-14)
    if assume !== nothing
        yxs0 = yxs
        return with(() -> dsolve(eqs, yxs0, ics...; method), _ASSUMING => _assumptions(assume))
    end
    method in (:auto, :laplace) || throw(ArgumentError("dsolve: method is :auto or :laplace, not $method"))
    all(e -> e isa Relation, eqs) || throw(ArgumentError("dsolve: give equations, `lhs ~ rhs`"))
    length(eqs) == length(yxs) || throw(ArgumentError("dsolve: give as many equations as unknowns"))
    yxs = Sym[Sym(y) for y in yxs]
    t = _odesys_var(yxs)
    Fs, Ys = _odesys_parse(eqs, yxs, t)
    # a differential-algebraic system: equations whose highest derivatives cancel in a
    # combination G = 0 replaced by G' = 0 (Luenberger's shuffle), G kept as a constraint
    Fr, cons = _odesys_index_reduce(Fs, Ys, t)
    M, F, Z, top = _odesys_first_order(Fr, Ys, t)
    N = length(Z)
    Cs = _ode_constants(N, eqs)
    dae = !isempty(cons) || any(Y -> length(Y) == 1, Ys)
    if method === :laplace || any(f -> _hasfn(f, :heaviside) || _hasfn(f, :dirac), F)
        dae && throw(ArgumentError("dsolve: Laplace transforms for a system with a derivative of each unknown and the highest derivatives solvable"))
        isempty(ics) || length(ics) == N || throw(ArgumentError("dsolve: give $N initial conditions, one for each unknown and order below its highest"))
        S = _odesys_laplace(M, F, Z, Ys, yxs, Cs, t, ics)
        _odesys_verified(Fs, Ys, S, t) || throw(ArgumentError("dsolve: the solution found does not satisfy the equations"))
        return [y ~ v for (y, v) in zip(yxs, S)]
    end
    Φ, Ψ, ΨinvF = _odesys_fundamental(M, F, t)
    yp = Ψ === nothing ? zeros(Sym, N) : _odesys_particular(Φ, Ψ, ΨinvF, F, t)
    sol = [_ode_tidy(sum(Φ[i, j] * Cs[j] for j in 1:N) + yp[i]) for i in 1:N]
    # (an unknown without derivatives: its value solved for with the highest derivatives)
    zsol = [z => v for (z, v) in zip(Z, sol)]
    S = [(k = findfirst(z -> _eq(z, Ys[j][1]), Z); k === nothing ? _ode_tidy(subs(top[j], zsol...)) : sol[k]) for j in eachindex(yxs)]
    Cs2 = Cs
    isempty(cons) || ((S, Cs2) = _odesys_constrain(S, cons, Ys, Cs, t))
    N2 = length(Cs2)
    _odesys_verified(Fs, Ys, S, t) || throw(ArgumentError("dsolve: the solution found does not satisfy the equations"))
    if !isempty(ics)
        # (a differential-algebraic system: at least N, the others consistent with them, as
        # I_C(0) = 0 with I_L(0) = 0 for I_C = I_L; SymPy #26717)
        (dae ? length(ics) >= N2 : length(ics) == N2) || throw(ArgumentError(dae ? "dsolve: give at least $N2 initial conditions (the constraints fix the others)" :
                                                "dsolve: give $N2 initial conditions, one for each unknown and order below its highest"))
        S = length(ics) > N2 ? _odesys_ics_over(S, yxs, Cs2, t, ics) : _odesys_ics(S, yxs, Cs2, t, ics)
    end
    [y ~ s for (y, s) in zip(yxs, S)]
end

# the independent variable, shared by the unknowns y(t), z(t), …
function _odesys_var(yxs)
    for y in yxs
        (y.kind == FN && length(y.args) == 1 && y.args[1].kind == SYMBOL) ||
            throw(ArgumentError("dsolve: each unknown is a function of one symbol, y(t); got $y"))
    end
    t = yxs[1].args[1]
    all(y -> _eq(y.args[1], t), yxs) || throw(ArgumentError("dsolve: the unknowns are functions of the same variable"))
    length(unique(y.name for y in yxs)) == length(yxs) || throw(ArgumentError("dsolve: the unknowns are different functions"))
    t
end

# _odesys_parse's: e = y⁽ᵒ⁾(t): o, else nothing
function _odesys_parse_order(t, e, y)
    _eq(e, y) && return 0
    (e.kind == FN && e.name === :Derivative && length(e.args) == 2 && _eq(e.args[2], t)) || return nothing
    o = _odesys_parse_order(t, e.args[1], y)
    o === nothing ? nothing : o + 1
end

# _odesys_parse's: the derivatives of the unknowns in e, recorded in ders
function _odesys_parse_walk(ders, yxs, t, e)
    if e.kind == FN
        for (j, y) in enumerate(yxs)
            o = _odesys_parse_order(t, e, y)
            o isa Int && (ders[j][e] = o; return)
        end
    end
    for a in e.args; _odesys_parse_walk(ders, yxs, t, a); end
    for a in e.exps; _odesys_parse_walk(ders, yxs, t, a); end
end

# the equations F = 0 in placeholders: Ys[j][k + 1] for the k-th derivative of unknown j
function _odesys_parse(eqs, yxs, t)
    ders = [Dict{Sym,Int}() for _ in yxs]
    Fs0 = Sym[lhs(eq) - rhs(eq) for eq in eqs]
    for e in Fs0; _odesys_parse_walk(ders, yxs, t, e); end
    ns = [isempty(d) ? 0 : maximum(values(d)) for d in ders]
    # (an unknown may appear without derivatives, an algebraic one, if another has some)
    all(iszero, ns) && throw(ArgumentError("dsolve: no derivative of an unknown in the equations"))
    for (j, y) in enumerate(yxs)
        ns[j] == 0 && !any(F -> _hasfn(F, y.name), Fs0) && throw(ArgumentError("dsolve: $y is not in the equations"))
    end
    Ys = [[Sym(Symbol("_ode_", yxs[j].name, "_", k)) for k in 0:ns[j]] for j in eachindex(yxs)]
    sb = [d => Ys[j][o + 1] for j in eachindex(yxs) for (d, o) in ders[j]]
    Fs = Sym[expand(subs(F, sb...)) for F in Fs0]
    for F in Fs, y in yxs
        _hasfn(F, y.name) && throw(ArgumentError("dsolve: $(y.name) appears other than as $y and its derivatives"))
    end
    Fs, Ys
end

# Z' = M Z + F: the highest derivatives solved for (the equations linear, with constant
# coefficients, and in normal form)
function _odesys_first_order(Fs, Ys, t)
    allY = reduce(vcat, Ys)
    for F in Fs, Y in allY
        c = diff(F, Y)
        (any(Z -> has(c, Z), allY) || has(c, t)) &&
            throw(ArgumentError("dsolve: a system is solved when linear with constant coefficients"))
    end
    m = length(Fs)
    tops = [Ys[j][end] for j in 1:m]
    B = Sym[diff(Fs[i], tops[j]) for i in 1:m, j in 1:m]
    R = Sym[expand(Fs[i] - sum(B[i, j] * tops[j] for j in 1:m)) for i in 1:m]
    iszero(_ode_tidy(LinearAlgebra.det(B))) &&
        throw(ArgumentError("dsolve: the highest derivatives can't be solved for (not in normal form)"))
    top = [expand(v) for v in -(inv(B) * R)]
    Z = reduce(vcat, [Y[1:(end - 1)] for Y in Ys]; init = Sym[])
    N = length(Z)
    M = zeros(Sym, N, N)
    F = zeros(Sym, N)
    row = 0
    for (j, Y) in enumerate(Ys)
        n = length(Y) - 1
        for k in 1:n
            row += 1
            if k < n                             # (y⁽ᵏ⁻¹⁾)' = y⁽ᵏ⁾
                M[row, findfirst(z -> _eq(z, Y[k + 1]), Z)] = ONE
            else                                 # (y⁽ⁿ⁻¹⁾)' = the solved y⁽ⁿ⁾
                for (c, z) in enumerate(Z)
                    M[row, c] = diff(top[j], z)
                end
                F[row] = _ode_tidy(subs(top[j], (z => ZERO for z in Z)...))
            end
        end
    end
    M, F, Z, top
end

# the equations with their highest derivatives solvable, and the constraints met on the
# way: while the matrix B of the highest derivatives' coefficients is singular, a left
# null vector w makes G = Σ wᵢ Fᵢ free of them; one Fᵢ (wᵢ ≠ 0) is replaced by G', of the
# same orders, and G = 0 kept for the constants (A' = B - B' + c, A = B' + A' + d: G =
# A - B - c - d; SymPy #9251). Unchanged when not linear with constant coefficients
# (_odesys_first_order says so).
function _odesys_index_reduce(Fs, Ys, t)
    allY = reduce(vcat, Ys)
    m = length(Fs)
    tops = [Ys[j][end] for j in 1:m]
    Fs = copy(Fs)
    cons = Sym[]
    for _ in 1:(length(allY) + m)
        B = Sym[_ode_tidy(diff(Fs[i], tops[j])) for i in 1:m, j in 1:m]
        any(c -> has(c, t) || any(Y -> has(c, Y), allY), B) && return Fs, cons
        iszero(_ode_tidy(LinearAlgebra.det(B))) || return Fs, cons
        W = LinearAlgebra.nullspace(permutedims(B))
        size(W, 2) >= 1 || return Fs, cons
        w = W[:, 1]
        G = _ode_tidy(expand(sum(w[i] * Fs[i] for i in 1:m)))
        iszero(G) && throw(ArgumentError("dsolve: the equations are dependent (a combination is 0 = 0)"))
        any(Y -> has(G, Y), allY) || throw(ArgumentError("dsolve: the equations are inconsistent ($G = 0)"))
        push!(cons, G)
        i = findlast(c -> !iszero(c), w)
        # G' along the solutions: the derivatives raised by one, none past the highest
        dG = diff(G, t) + _add_many(diff(G, Y[k]) * Y[k + 1] for Y in Ys for k in 1:(length(Y) - 1))
        Fs[i] = _ode_tidy(expand(dG))
    end
    throw(ArgumentError("dsolve: the highest derivatives can't be solved for (not in normal form)"))
end

# the constants fixed by the constraints G = 0: each G is constant along the solutions
# (G' = 0 is an equation), so G = 0 at t = 0 is enough; the others renamed C1, C2, …
function _odesys_constrain(S, cons, Ys, Cs, t)
    sb = [Ys[j][k + 1] => diff(S[j], t, k) for j in eachindex(Ys) for k in 0:(length(Ys[j]) - 1)]
    eqs = Relation[]
    for G in cons
        g0 = _ode_tidy(subs(_ode_tidy(subs(G, sb...)), t => ZERO))
        iszero(g0) || push!(eqs, g0 ~ 0)
    end
    isempty(eqs) && return S, Cs
    sols = _solve_generic(eqs, Cs)
    isempty(sols) && throw(ArgumentError("dsolve: the equations are inconsistent (no solution)"))
    S1 = [_ode_tidy(subs(v, sols[1]...)) for v in S]
    left = [c for c in Cs if any(v -> has(v, c), S1)]
    tmp = [Sym(Symbol("_odesys_C", i)) for i in eachindex(left)]
    S2 = [_ode_tidy(subs(_ode_tidy(subs(v, (l => u for (l, u) in zip(left, tmp))...)), (u => c for (u, c) in zip(tmp, Cs))...)) for v in S1]
    S2, Cs[1:length(left)]
end

# the real fundamental matrix Φ, and for the particular solution P exp(J t) and
# exp(-J t) P⁻¹ F (nothing when F = 0)
function _odesys_fundamental(M, F, t)
    # with parameters, eigenvalues that are roots of an irreducible cubic or more: their
    # formulas (Cardano's) in the parameters are too large to use (SymPy #21867)
    if any(_hassymbol, M) && size(M, 1) >= 3
        λs = Sym(:_odesys_lambda)
        fq = try factor(expand(charpoly(M, λs))) catch err; err isa ArgumentError || rethrow(); nothing end
        bs = fq === nothing ? Sym[] : fq.kind == MUL ? fq.args : fq.kind == POW ? [fq.args[1]] : [fq]
        deg(b) = (Pb = try Poly{Sym}(b, [λs]) catch; return 0 end; degree(Pb, λs))
        any(b -> has(b, λs) && deg(b) >= 3, bs) && throw(ArgumentError(
            "dsolve: the system's eigenvalues are roots of a polynomial of degree ≥ 3 in the parameters, whose closed forms are too large to use; substitute numbers for the parameters"))
    end
    P, J = jordan_form(M)
    A = _ASSUMING[]
    if A !== nothing                                  # (√(-k) = i√k for k > 0)
        P = map(e -> expand(_ode_isqrt(e, A)), P)
        J = map(e -> expand(_ode_isqrt(e, A)), J)
    end
    P = map(_ode_cartesian, P)
    # the eigenvalues as a + i b too: Cardano's roots carry 1/ω², whose parts substituting
    # i = 0 does not give (SymPy #21867)
    J = copy(J)
    for i in axes(J, 1)
        J[i, i] = _ode_cartesian(J[i, i])
    end
    N = size(M, 1)
    EJ, EJm = zeros(Sym, N, N), zeros(Sym, N, N)   # exp(J t), exp(-J t)
    i = 1
    while i <= N
        k = 1
        while i + k <= N && J[i + k - 1, i + k] == ONE
            k += 1
        end
        λ = J[i, i]
        for r in i:(i + k - 1), c in r:(i + k - 1)
            d = c - r
            EJ[r, c] = t^d / factorial(d) * exp(λ * t)
            EJm[r, c] = (-t)^d / factorial(d) * exp(-λ * t)
        end
        i += k
    end
    Ψ = P * EJ
    Φ = zeros(Sym, N, N)
    skip = Dict{Sym,Int}()
    col = 0
    for j in 1:N
        λ = J[j, j]
        if get(skip, λ, 0) > 0
            skip[λ] -= 1
            continue
        end
        # (the conjugate written differently: Cardano's roots with ω and with ω², equal in
        # value; SymPy #21867)
        if !_hassymbol(λ) && (w = try ComplexF64(SymJ.N(λ)) catch; nothing end) !== nothing  # (N is the size here)
            w0 = w
            k = findfirst(((c, n),) -> n > 0 && !_hassymbol(c) &&
                          (cv = try ComplexF64(SymJ.N(c)) catch; nothing end; cv !== nothing && abs(cv - w0) <= 1e-9 * max(1, abs(w0))), collect(skip))
            if k !== nothing
                c = collect(keys(skip))[k]
                skip[c] -= 1
                continue
            end
        end
        v = [expand(_ode_cis(Ψ[r, j])) for r in 1:N]
        re = [subs(e, IM => ZERO) for e in v]
        # a real eigenvalue written with i (a cubic's three real roots by Cardano's formula):
        # a real column as it is, not a complex pair (SymPy #21867)
        lreal = !_hassymbol(λ) && (wl = try SymJ.N(λ) catch; nothing end; wl isa Number && abs(imag(wl)) <= 1e-10 * max(1, abs(wl)))
        if lreal || all(r -> _eq(re[r], v[r]), 1:N)
            col += 1
            Φ[:, col] = [_ode_tidy(e) for e in v]
        else                                     # a complex column: its real and imaginary parts
            col + 2 <= N || throw(ArgumentError("dsolve: no real fundamental system found"))
            im_ = [expand((v[r] - re[r]) / IM) for r in 1:N]
            Φ[:, col + 1] = [_ode_tidy(e) for e in re]
            Φ[:, col + 2] = [_ode_tidy(e) for e in im_]
            col += 2
            c = subs(λ, IM => -IM)               # parameters taken to be real
            skip[c] = get(skip, c, 0) + 1
        end
    end
    col == N || throw(ArgumentError("dsolve: no real fundamental system found"))
    all(iszero, F) && return Φ, nothing, nothing
    Φ, Ψ, EJm * (inv(P) * F)
end

# a particular solution: Ψ ∫ v dt made real, when v is a sum of t^k e^(a t) terms;
# otherwise Φ ∫ Φ⁻¹ F dt with the real fundamental matrix, by _integrate
function _odesys_particular(Φ, Ψ, v, F, t)
    w = Sym[]
    for e in v
        r = _odesys_int(_ode_toexp(e), t)
        r === nothing && break
        push!(w, r)
    end
    if length(w) == length(v)
        return [_ode_tidy(expand(_ode_cis(expand(sum(Ψ[i, j] * w[j] for j in eachindex(w)))))) for i in 1:size(Ψ, 1)]
    end
    u = map(_ode_tidy, inv(Φ) * F)
    wu = [_integrate(e, t) for e in u]
    [_ode_tidy(sum(Φ[i, j] * wu[j] for j in eachindex(wu))) for i in 1:size(Φ, 1)]
end

# ∫ e dt for e a sum of cf t^k e^(a t) terms, or nothing
function _odesys_int(e::Sym, t::Sym)
    e = expand(e)
    terms = e.kind == ADD ? [(Sym(c), a) for (c, a) in zip(e.coefs, e.args)] : [(ONE, e)]
    out = e.kind == ADD ? Sym(e.num) * t : ZERO
    for (c, a) in terms
        r = _odesys_expoly_int(a, t)
        r === nothing && return nothing
        out += c * r
    end
    out
end

# ∫ cf t^k e^(a t) dt (cf, a free of t, k ≥ 0 an integer), or nothing
function _odesys_expoly_int(term::Sym, t::Sym)
    cf, k, a = ONE, 0, ZERO
    fs = term.kind == MUL ? collect(zip(term.args, term.exps)) : [(term, ONE)]
    term.kind == MUL && (cf = Sym(term.num))
    for (b, p) in fs
        if !has(b, t) && !has(p, t)
            cf *= b^p
        elseif _eq(b, t) && p.kind == NUMBER && _isint(p.num) && p.num >= N0
            k += _toint(p.num)
        elseif b === E && (d = diff(p, t); !has(d, t))
            iszero(subs(p, t => ZERO)) || (cf *= exp(subs(p, t => ZERO)))
            a += d
        elseif b.kind == POW && b.args[1] === E && _eq(p, ONE) && (d = diff(b.args[2], t); !has(d, t))
            a += d
        else
            return nothing
        end
    end
    iszero(a) && return cf * t^(k + 1) / (k + 1)
    # ∫ t^k e^(a t) = e^(a t) Σ_j (-1)^j k!/(k-j)! t^(k-j) / a^(j+1)
    k1, a1 = k, a
    cf * exp(a1 * t) * sum((-1)^j * Sym(factorial(big(k1)) // factorial(big(k1 - j))) * t^(k1 - j) / a1^(j + 1) for j in 0:k1)
end

# sin, cos, sinh, cosh as complex exponentials
function _ode_toexp(e::Sym)
    isempty(e.args) && return e
    e = _rebuild_node(e, Sym[_ode_toexp(a) for a in e.args])
    e.kind == MUL && return Sym(e.num) * prod((_ode_toexp(b)^_ode_toexp(p) for (b, p) in zip(e.args, e.exps)); init = ONE)
    (e.kind == FN && length(e.args) == 1) || return e
    u = e.args[1]
    e.name === :sin && return (exp(IM * u) - exp(-IM * u)) / (2IM)
    e.name === :cos && return (exp(IM * u) + exp(-IM * u)) / 2
    e.name === :sinh && return (exp(u) - exp(-u)) / 2
    e.name === :cosh && return (exp(u) + exp(-u)) / 2
    e
end

# a number with i as a + i b (no i in a denominator, as in 2/(i sqrt(3) - 1))
function _ode_cartesian(p::Sym)
    _eq(subs(p, IM => ZERO), p) && return p         # (parameters taken to be real)
    n, d = numer_denom(p)
    d̄ = subs(d, IM => -IM)                   # i appears as a number: its conjugate
    n, d = expand(n * d̄), expand(d * d̄)
    _eq(subs(d, IM => ZERO), d) || return p
    re = subs(n, IM => ZERO)
    _ode_tidy(re / d) + IM * _ode_tidy(expand((n - re) / IM) / d)
end

# exp(a + i b) as exp(a) (cos b + i sin b)
function _ode_cis(e::Sym)
    isempty(e.args) && return e
    if e.kind == POW && e.args[1] === E
        u = expand(_ode_cis(e.args[2]))
        re = subs(u, IM => ZERO)
        _eq(re, u) && return exp(u)
        b = expand((u - re) / IM)
        _eq(subs(b, IM => ZERO), b) || return exp(u)
        return exp(re) * (cos(b) + IM * sin(b))
    elseif e.kind == MUL
        return Sym(e.num) * prod((b === E ? _ode_cis(b^p) : _ode_cis(b)^_ode_cis(p) for (b, p) in zip(e.args, e.exps)); init = ONE)
    end
    _rebuild_node(e, Sym[_ode_cis(a) for a in e.args])
end

function _odesys_verified(Fs, Ys, S, t)
    for F in Fs
        r = subs(F, (Ys[j][k + 1] => diff(S[j], t, k) for j in eachindex(Ys) for k in 0:(length(Ys[j]) - 1))...)
        z = try simplify(r) catch; r end
        iszero(z) && continue
        ok = _ode_numzero(r, free_symbols(r))
        ok === false && return false
    end
    true
end

# the k-element subsets of eachindex(ics) from index from on (_odesys_ics_over's)
_odesys_ics_over_subsets(ics, k, from) = k == 0 ? [Int[]] : [vcat(i, r) for i in from:length(ics) for r in _odesys_ics_over_subsets(ics, k - 1, i + 1)]

# more initial conditions than constants (a differential-algebraic system): the
# constants from N of them, the others checked (solving all at once took √(-c₁l₁) as a
# fresh symbol, and consistent conditions looked inconsistent; SymPy #28390)
function _odesys_ics_over(S, yxs, Cs, t, ics)
    N = length(Cs)
    for sub in _odesys_ics_over_subsets(ics, N, 1)
        S2 = try _odesys_ics(S, yxs, Cs, t, ics[sub]) catch err; err isa ArgumentError || rethrow(); continue end
        ok = all(eachindex(ics)) do i
            i in sub && return true
            c = _ode_ic_parts(Sym(ics[i].first))
            j = findfirst(y -> y.name === c[1], yxs)
            r = subs(diff(S2[j], t, c[2]), t => c[3]) - Sym(ics[i].second)
            z = try simplify(r) catch; r end
            iszero(z) || _ode_numzero(r, free_symbols(r)) === true
        end
        ok && return S2
    end
    throw(ArgumentError("dsolve: no solution satisfies the initial conditions"))
end

function _odesys_ics(S, yxs, Cs, t, ics)
    eqs = Relation[]
    pts = [_ode_ic_parts(Sym(p.first)) for p in ics]
    if all(!isnothing, pts) && allequal(c[3] for c in pts)
        S = [_from_point(s, t, pts[1][3]) for s in S]
    end
    for p in ics
        c = _ode_ic_parts(Sym(p.first))
        j = c === nothing ? nothing : findfirst(y -> y.name === c[1], yxs)
        j === nothing && throw(ArgumentError("dsolve: an initial condition is y(a) => v or y'(a) => v for an unknown y; got $(p)"))
        push!(eqs, _ode_tidy(subs(diff(S[j], t, c[2]), t => c[3])) ~ Sym(p.second))
    end
    # radicals of parameter expressions (√((R1 RC - L)² - 4 L C …) of a circuit) as fresh
    # symbols while the constants are solved for: linear over rational functions, quickly;
    # each inversion over the radicals factored a 5-parameter radicand (SymPy #16125)
    rads = Sym[]
    for e in eqs
        _replace_walk(e.lhs) do u
            (u.kind == POW && _isfrac(u.args[2]) && _hassymbol(u.args[1]) && !any(r -> _eq(r, u), rads)) && push!(rads, u)
            nothing
        end
    end
    ws = [Sym(Symbol("_ode_rad", i)) for i in eachindex(rads)]
    back = [w => r for (w, r) in zip(ws, rads)]
    eqs2 = isempty(rads) ? eqs : [subs(e.lhs, (r => w for (r, w) in zip(rads, ws))...) ~ e.rhs for e in eqs]
    sols = _solve_generic(eqs2, Cs)
    isempty(sols) && throw(ArgumentError("dsolve: no solution satisfies the initial conditions"))
    length(sols) == 1 || throw(ArgumentError("dsolve: the initial conditions don't fix the constants"))
    sol = isempty(rads) ? sols[1] : Dict(k => subs(v, back...) for (k, v) in sols[1])
    [_ode_tidy(subs(s, sol...)) for s in S]
end

## series solutions

# The solution as a series in t = x - x₀, terms below tⁿ. At an ordinary point (the
# equation solved for y⁽ᵏ⁾ = f, f with a series at x₀ in the lower derivatives), the
# Taylor coefficients: y⁽ʲ⁾(x₀) = Cⱼ₊₁ (or an initial condition) for j < k, then cₘ from
# the coefficient of tᵐ⁻ᵏ in f(x₀ + t, y, …, y⁽ᵏ⁻¹⁾), which needs only c₀, …, cₘ₋₁. At a
# regular singular point of a second-order linear homogeneous equation, Frobenius.
function _ode_series(P::_ODE, Cs, N::Integer, x0, conds)
    N >= 1 || throw(ArgumentError("dsolve: series = n takes n ≥ 1 terms"))
    a = x0 === nothing ? (isempty(conds) ? ZERO : conds[1][2]) : Sym(x0)
    all(c -> _eq(c[2], a), conds) || throw(ArgumentError("dsolve: initial conditions for a series solution are at its point, $a"))
    isempty(conds) || length(conds) == P.n || throw(ArgumentError("dsolve: give $(P.n) initial condition$(P.n == 1 ? "" : "s"), one for each order"))
    t = Sym(:_ode_t)
    n, x = P.n, P.x
    Yn = P.ys[end]
    c = diff(P.F, Yn)
    f = if has(c, Yn)
        fs = _solve_generic(P.F ~ 0, Yn)
        length(fs) == 1 || throw(ArgumentError("dsolve: the highest derivative can't be solved for uniquely"))
        fs[1]
    else
        -subs(P.F, Yn => ZERO) / c
    end
    ft = subs(f, x => a + t)
    vals = Sym[Cs[k + 1] for k in 0:(n - 1)]
    for (o, _, v) in conds
        vals[o + 1] = v
    end
    cs = Sym[vals[k + 1] / factorial(big(k)) for k in 0:(min(n, N) - 1)]
    for m in n:(N - 1)
        S = sum(cs[j + 1] * t^j for j in 0:(m - 1))
        e = subs(ft, (P.ys[k + 1] => diff(S, t, k) for k in 0:(n - 1))...)
        ps = try _plain_ps(Base.invokelatest(SymJ.series, e, t, 0, m - n + 1)) catch; nothing end
        if ps === nothing || any(<(0), ps.e) || any(r -> !isinteger(r), ps.e)
            isempty(conds) || throw(ArgumentError("dsolve: $a is a singular point; no series solution with initial conditions"))
            return _ode_frobenius(P, Cs, N, a)
        end
        i = findfirst(==(m - n), ps.e)
        cm = i === nothing ? ZERO : ps.c[i]
        push!(cs, _ode_tidy(expand(cm * factorial(big(m - n)) / factorial(big(m)))))
    end
    St = expand(sum(cs[j + 1] * t^j for j in 0:(length(cs) - 1)))
    _ode_series_check(P, St, t, a, N - n) || throw(ArgumentError("dsolve: the series found does not satisfy the equation"))
    _ode_series_group(St, Cs, t, x - a)
end

# Σ C (its series) + the rest, when the series is linear in the constants
function _ode_series_group(St::Sym, Cs, t::Sym, back::Sym)
    used = [C for C in Cs if has(St, C)]
    lin = all(C -> iszero(diff(St, C, 2)) && all(D -> iszero(diff(diff(St, C), D)), used), used)
    lin || return subs(St, t => back)
    rest = subs(St, (C => ZERO for C in used)...)
    sum((C * subs(diff(St, C), t => back) for C in used); init = subs(rest, t => back))
end

# the residual of a truncated series is O(tᵐ) (m the terms checked)
function _ode_series_check(P::_ODE, St::Sym, t::Sym, a::Sym, m::Integer, shift = 0)
    m <= 0 && return true
    R = subs(P.F, P.x => a + t, (P.ys[k + 1] => diff(St, t, k) for k in 0:P.n)...)
    ps = try _plain_ps(Base.invokelatest(SymJ.series, R, t, 0, shift + m)) catch; return true end
    # (with floats, a coefficient that is a rounding residue is 0: 4.0 for 4; SymPy #22525)
    all(i -> ps.e[i] >= shift + m || iszero(simplify(ps.c[i])) ||
             (!_isexactex(ps.c[i]) && _ode_numzero(ps.c[i], free_symbols(ps.c[i])) === true), eachindex(ps.e))
end

# Frobenius at a regular singular point of a₂ y'' + a₁ y' + a₀ y = 0: t p = t a₁/a₂ and
# t² q = t² a₀/a₂ with series p₀ + p₁ t + …, q₀ + …; the indicial equation
# F(r) = r(r - 1) + p₀ r + q₀ = 0, and aₘ(r) F(r + m) = -Σₖ ((r + m - k) pₖ + qₖ) aₘ₋ₖ(r).
# Roots r₁ ≥ r₂: tʳ¹ Σ aₘ(r₁) tᵐ, and for the second solution tʳ² Σ aₘ(r₂) tᵐ when
# r₁ - r₂ is not an integer, else ∂/∂r of tʳ Σ aₘ(r) tᵐ (equal roots) or of
# (r - r₂) tʳ Σ aₘ(r) tᵐ (roots an integer apart) at r₂, which has the log(t) term.
function _ode_frobenius(P::_ODE, Cs, N::Integer, a::Sym)
    nope() = throw(ArgumentError("dsolve: $a is a singular point; a series there is found for a second-order linear homogeneous equation with a regular singular point"))
    P.n == 2 || nope()
    lc = _ode_linear_coefs(P)
    lc === nothing && nope()
    (A, g) = lc
    iszero(g) || nope()
    t, x = Sym(:_ode_t), P.x
    coefs(e) = begin
        ps = try _plain_ps(Base.invokelatest(SymJ.series, _ode_tidy(subs(e, x => a + t)), t, 0, N)) catch; nope() end
        all(r -> r >= 0 && isinteger(r), ps.e) || nope()        # an irregular singular point
        v = zeros(Sym, N)
        for (e_, c_) in zip(ps.e, ps.c)
            e_ < N && (v[Int(e_) + 1] = c_)
        end
        v
    end
    p = coefs(_ode_tidy(subs(t, t => x - a) * A[2] / A[3]))
    q = coefs(_ode_tidy((x - a)^2 * A[1] / A[3]))
    r = Sym(:_ode_r)
    F(ρ) = ρ * (ρ - 1) + p[1] * ρ + q[1]
    rs = _solve_generic(expand(F(r)) ~ 0, r)
    isempty(rs) && nope()
    all(ρ -> _eq(subs(ρ, IM => ZERO), ρ), rs) ||
        throw(ArgumentError("dsolve: the indicial roots at $a are complex; not done"))
    ra, rb = length(rs) == 1 ? (rs[1], rs[1]) : (rs[1], rs[2])
    d = _ode_tidy(ra - rb)
    if d.kind == NUMBER && d.num < N0
        ra, rb, d = rb, ra, -d
    end
    r1, r2 = ra, rb
    function coeffs(ρ)
        out = Sym[ONE]
        for m in 1:(N - 1)
            s = sum(((ρ + m - k) * p[k + 1] + q[k + 1]) * out[m - k + 1] for k in 1:m)
            push!(out, cancel(-s / F(ρ + m)))
        end
        out
    end
    T = x - a
    ser(ρ, cs) = sum(_ode_tidy(c_) * T^(ρ + m) for (m, c_) in zip(0:(N - 1), cs))
    y1 = ser(r1, [_ode_tidy(subs(c_, r => r1)) for c_ in coeffs(r)])
    if !(d.kind == NUMBER && _isint(d.num))
        y2 = ser(r2, [_ode_tidy(subs(c_, r => r2)) for c_ in coeffs(r)])
    elseif iszero(d)
        ar = coeffs(r)
        y2 = y1 * log(T) + ser(r1, [_ode_tidy(subs(cancel(diff(c_, r)), r => r1)) for c_ in ar])
    else
        br = [cancel((r - r2) * c_) for c_ in coeffs(r)]
        y2 = log(T) * ser(r2, [_ode_tidy(subs(c_, r => r2)) for c_ in br]) +
             ser(r2, [_ode_tidy(subs(cancel(diff(c_, r)), r => r2)) for c_ in br])
    end
    # each solution's residual, over a₂/t², is O(t^(r₂ + n)) (when r₂ is a number)
    if r2.kind == NUMBER
        for y in (y1, y2)
            R = _ode_residual(P, :explicit, y) * (x - a)^2 / A[3]
            ps = try _plain_ps(Base.invokelatest(SymJ.series, subs(R, x => a + t), t, 0, _jlnum(r2.num) + N)) catch; continue end
            all(i -> ps.e[i] >= _jlnum(r2.num) + N || iszero(simplify(ps.c[i])), eachindex(ps.e)) ||
                throw(ArgumentError("dsolve: the series found does not satisfy the equation"))
        end
    end
    Cs[1] * y1 + Cs[2] * y2
end

# Z' = M Z + F by Laplace transforms: Z(s) = (sI - M)⁻¹ (Z(a) + L{F}), Z(a) the initial
# conditions (constants for those not given), t shifted to their point a
function _odesys_laplace(M, F, Z, Ys, yxs, Cs, t, ics)
    N = length(Z)
    Z0 = Sym[Cs[i] for i in 1:N]
    a = ZERO
    for (k, p) in enumerate(ics)
        c = _ode_ic_parts(Sym(p.first))
        j = c === nothing ? nothing : findfirst(y -> y.name === c[1], yxs)
        j === nothing && throw(ArgumentError("dsolve: an initial condition is y(a) => v or y'(a) => v for an unknown y; got $(p)"))
        k == 1 && (a = c[3])
        _eq(c[3], a) || throw(ArgumentError("dsolve: the initial conditions are at one point"))
        i = findfirst(z -> _eq(z, Ys[j][c[2] + 1]), Z)
        i === nothing && throw(ArgumentError("dsolve: $(p.first) is not below the highest derivative of $(yxs[j])"))
        Z0[i] = Sym(p.second)
    end
    s = Sym(:_ode_s)
    a1 = a
    Fs = Sym[laplace_transform(subs(f, t => t + a1), t, s) for f in F]
    R = map(cancel, inv(s * Matrix{Sym}(LinearAlgebra.I, N, N) - M))
    Zs = R * (Z0 + Fs)
    [_ode_tidy(subs(inverse_laplace_transform(Zs[findfirst(z -> _eq(z, Ys[j][1]), Z)], s, t), t => t - a1)) for j in eachindex(yxs)]
end

