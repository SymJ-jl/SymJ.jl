# Polynomial systems: a lex Gröbner basis is triangular, and is solved by
# back-substitution from the last variable. At each level the polynomials whose largest
# variable is x_k, with the values found so far substituted, are equations in x_k
# alone: the one of least degree is solved (by `solve` for one equation) and its roots
# kept where the others vanish too. A level with no such polynomial is a free
# variable (infinitely many solutions), left symbolic (`solve` maps it to itself).
#
# The last variable's polynomial is factored first, and the basis recomputed with each
# irreducible factor: then the other polynomials are reduced modulo that factor, so the
# values substituted into them are as simple as they can be.
#
# Rational equations are solved through their numerators, and solutions where a
# denominator vanishes dropped. Floating point coefficients are converted to the exact
# rationals they stand for and the solutions converted back to floating point.

function _solve_nonlinear(eqs::Vector{<:Relation}, vars::Vector{Sym})
    # factors e^u, never 0, dropped from an equation that is a product ((x² + 2x - y²)e^x
    # = 0; SymPy #21908)
    stripped = Relation[_drop_exp_factors(e, vars) for e in eqs]
    any(i -> stripped[i] !== eqs[i], eachindex(eqs)) && return _solve_generic(stripped, vars)
    # c₁ Π bᵢ^eᵢ = c₂ Π bⱼ^eⱼ in positive numbers: their logs, linear in the exponents
    # (32·2^m·2^n = 4^n, 27·3^m = 3^(-n): m = -4, n = 1; SymPy #19587)
    logged = Relation[something(_exp_products_logged(e, vars), e) for e in eqs]
    any(i -> logged[i] !== eqs[i], eachindex(eqs)) && return _solve_generic(logged, vars)
    # each unknown only in exponents, b^(c v): one generator u per unknown, a polynomial
    # system in the u's, then each v from its generator (3eˣ - 2eʸ = 17, 5eˣ + 3eʸ = 41:
    # x = log 7, y = log 2; SymPy #17941)
    r = _solve_exp_generators(eqs, vars)
    r === nothing || return r
    les = [_log_eq(e, vars) for e in eqs]
    if any(!isnothing, les)
        es = Relation[l === nothing ? e : l[1] for (e, l) in zip(eqs, les)]
        As = Sym[l[2] for l in les if l !== nothing]
        sols = _solve_generic(es, vars)
        sols isa AbstractVector || return sols
        return filter(s -> all(A -> (a = try subs(A, s...) catch; return false end; !_vanishes(a)), As), sols)
    end
    # real, imag, conj, abs of expressions in the unknowns: each unknown u as a + bi, a and
    # b real (b = 0 for one assumed real), every equation's real and imaginary parts
    # (x y = 220, re x = 2: a family; it was no solution; SymPy #19349). abs with its
    # unknowns all assumed real: the abs path below
    r = _solve_complex_parts(eqs, vars)
    r === nothing || return r
    r = _solve_abs_system(eqs, vars)
    r === nothing || return r
    r = _solve_radical_system(eqs, vars)
    r === nothing || return r
    try
        return _solve_polynomial_system(eqs, vars)
    catch err
        (err isa ArgumentError && occursin("must be polynomial or rational", sprint(showerror, err))) || rethrow()
        sols = _solve_triangular(eqs, vars)
        sols === nothing && (sols = _solve_by_elimination(eqs, vars))
        sols === nothing ? rethrow() : return sols
    end
end

# |u| in the equations, u with unknowns assumed real (complex ones go through their real
# and imaginary parts, above), the system with |u| = u where u ≥ 0 and
# |u| = -u where u ≤ 0, the real solutions kept that fall in their case (|x| + |y| = 2,
# x - y = 1; SymPy #24189). nothing when there is no such |u|.
function _solve_abs_system(eqs::Vector{<:Relation}, vars::Vector{Sym})
    found = Ref{Union{Nothing,Sym}}(nothing)
    for eq in eqs
        _replace_walk(eq.lhs - eq.rhs) do t
            found[] === nothing && t.kind == FN && t.name === :abs && length(t.args) == 1 &&
                any(v -> has(t.args[1], v), vars) && (found[] = t)
            nothing
        end
        found[] === nothing || break
    end
    a = found[]
    a === nothing && return nothing
    u = a.args[1]
    out = Dict{Sym,Sym}[]
    undecided = false
    for (w, op) in ((u, :ge), (-u, :le))
        es = Relation[Relation(:eq, subs(e.lhs, a => w), subs(e.rhs, a => w)) for e in eqs]
        sols = _solve_generic(es, vars)
        for sol in sols
            # values with parameters or free unknowns hold only where u has the case's sign,
            # a condition not decided here: refused below (dropped, |x| + y = 1 had no
            # solutions; SymPy #13306)
            if any(v -> _eq(sol[v], v) || _hassymbol(sol[v]), vars)
                undecided = true
                continue
            end
            vals = [N(sol[v]) for v in vars]
            all(v -> isreal(v), vals) || continue
            uv = N(subs(u, (v => sol[v] for v in vars)...))
            (isreal(uv) && (op === :ge ? real(uv) >= -1e-12 : real(uv) <= 1e-12)) || continue
            any(o -> all(v -> _eq(o[v], sol[v]), vars), out) || push!(out, sol)
        end
    end
    undecided && throw(ArgumentError("solve: the solutions of $eqs with $a are families, or depend on parameters, " *
        "each valid where $u has one sign; not supported (a single equation solved for one unknown gives the cases)"))
    out
end

# square roots √R of polynomials R in the unknowns: each a new unknown w with w² = R, the
# polynomial system solved, and the solutions kept where w is the principal root
# (Lagrange multipliers with a distance √((x+1)² + …); SymPy #24868, #24269). nothing
# when there is no such root.
function _solve_radical_system(eqs::Vector{<:Relation}, vars::Vector{Sym})
    # the radicals: (R, q, real) for √R (principal, q = 2), R^(k/3) (principal, q = 3) and
    # cbrt(R) (the real cube root); cube roots too (cbrt(x - 1) + cbrt(x) + cbrt(x + 1) = 0;
    # SymPy #21167, #21026)
    roots = Tuple{Sym,Int,Bool}[]
    add!(R, q, rl) = any(o -> _eq(o[1], R) && o[2] == q && o[3] == rl, roots) || push!(roots, (R, q, rl))
    for eq in eqs
        _replace_walk(eq.lhs - eq.rhs) do t
            if t.kind == POW && t.args[2].kind == NUMBER && isexact(t.args[2].num) &&
               _denominator(t.args[2].num) in (2, 3) && any(v -> has(t.args[1], v), vars)
                add!(t.args[1], Int(_denominator(t.args[2].num)), false)
            elseif t.kind == MUL
                for (b, p) in zip(t.args, t.exps)
                    p.kind == NUMBER && isexact(p.num) && _denominator(p.num) in (2, 3) && any(v -> has(b, v), vars) &&
                        add!(b, Int(_denominator(p.num)), false)
                end
            elseif t.kind == FN && t.name === :cbrt && length(t.args) == 1 && any(v -> has(t.args[1], v), vars)
                add!(t.args[1], 3, true)
            end
            nothing
        end
    end
    isempty(roots) && return nothing
    length(roots) <= 3 || return nothing
    atoms = Set{Sym}()
    all(r -> _poly_atoms!(atoms, r[1]), roots) || return nothing
    any(a -> !any(v -> _eq(a, v), vars) && any(v -> has(a, v), vars), atoms) && return nothing
    ws = [Sym(Symbol("_w", i)) for i in eachindex(roots)]
    # R^(k/q) as w^k, cbrt(R) as w
    sub(e) = _replace_walk(e) do t
        if t.kind == FN && t.name === :cbrt && length(t.args) == 1
            i = findfirst(r -> _eq(r[1], t.args[1]) && r[3], roots)
            return i === nothing ? nothing : ws[i]
        end
        t.kind == POW && t.args[2].kind == NUMBER && isexact(t.args[2].num) || return nothing
        q = Int(_denominator(t.args[2].num))
        i = findfirst(r -> _eq(r[1], t.args[1]) && r[2] == q && !r[3], roots)
        i === nothing ? nothing : ws[i]^_toint(q * t.args[2].num)
    end
    es = Relation[Relation(:eq, sub(e.lhs), sub(e.rhs)) for e in eqs]
    # (a radical of the unknowns left after the substitution: not this method's)
    left(g) = any(t -> any(v -> has(t.args[1], v), vars), _radical_nodes(g)) ||
              (_hasfn(g, :cbrt) && any(v -> has(g, v), vars))
    any(e -> left(e.lhs - e.rhs), es) && return nothing
    # (polynomial once the radicals are unknowns, else not this method's: y = e^w, w² = 1 - y²
    # came back with no solutions, (0, 1) solving x² + y² = 1, y = eˣ; SymPy #6613)
    uw = [vars; ws]
    for e in es
        at = Set{Sym}()
        nd = numer_denom(Base.inferencebarrier(cancel)(e.lhs - e.rhs))
        (_poly_atoms!(at, nd[1]) && _poly_atoms!(at, nd[2])) || return nothing
        any(a -> !any(u -> _eq(a, u), uw) && any(u -> has(a, u), uw), at) && return nothing
    end
    append!(es, [Relation(:eq, w^q, R) for ((R, q, _), w) in zip(roots, ws)])
    sols = try
        _solve_generic(es, [vars; ws])
    catch err
        err isa ArgumentError || rethrow()
        # (a basis that did not finish: that reason, not "must be polynomial" after it)
        occursin("did not finish", sprint(showerror, err)) && rethrow()
        return nothing
    end
    out = Dict{Sym,Sym}[]
    for sol in sols
        ok = all(zip(roots, ws)) do ((R, q, rl), w)
            wv = sol[w]
            _hassymbol(wv) && return true                   # undecided: kept
            Rv = subs(R, (v => sol[v] for v in vars)...)
            z = try
                r = rl ? (v = N(Rv); v isa Real ? sign(v) * abs(v)^(1 / 3) : nothing) : N(Rv^(Sym(1) // q))
                r === nothing ? nothing : N(wv) - r
            catch
                return true
            end
            z === nothing && return false
            abs(z) <= 1e-9 * max(1, abs(N(wv)))
        end
        ok || continue
        d = Dict{Sym,Sym}(v => sol[v] for v in vars)
        # (a family in a radical's own unknown w, free: not a solution in the unknowns;
        # that w would leak into the answer)
        any(v -> any(w -> has(d[v], w), ws), vars) && return nothing
        any(o -> all(v -> _eq(o[v], d[v]), vars), out) || push!(out, d)
    end
    out
end

# the POW nodes of e with a non-integer exponent
function _radical_nodes(e::Sym)
    out = Sym[]
    _replace_walk(e) do t
        t.kind == POW && t.args[2].kind == NUMBER && !_isint(t.args[2].num) && push!(out, t)
        nothing
    end
    out
end

# a system that is not polynomial, solved an equation in one unknown at a time: that
# unknown's values substituted into the rest (T = h/c, then p from log(p) = …; SymPy
# #28064). nothing when no equation has a single unknown.
function _solve_triangular(eqs::Vector{<:Relation}, vars::Vector{Sym})
    # equations without unknowns: true ones dropped, a false one (generically) no solution
    free = [e for e in eqs if !any(v -> has(e.lhs - e.rhs, v), vars)]
    if !isempty(free)
        all(e -> iszero(simplify(e.lhs - e.rhs)), free) || return Dict{Sym,Sym}[]
        eqs = [e for e in eqs if any(v -> has(e.lhs - e.rhs, v), vars)]
        isempty(eqs) && return nothing
    end
    for (i, eq) in enumerate(eqs)
        vs = [v for v in vars if has(eq.lhs - eq.rhs, v)]
        length(vs) == 1 || continue
        v = only(vs)
        rs = try _solve_generic(eq, v) catch err; err isa ArgumentError || rethrow(); continue end
        rs isa AbstractVector || continue
        others = [u for u in vars if !_eq(u, v)]
        out = Dict{Sym,Sym}[]
        for r in rs
            es = Relation[]
            ok = true
            for (j, e) in enumerate(eqs)
                j == i && continue
                f = Relation(:eq, subs(e.lhs, v => r), subs(e.rhs, v => r))
                if any(u -> has(f.lhs - f.rhs, u), others)
                    push!(es, f)
                elseif !iszero(simplify(f.lhs - f.rhs))
                    ok = false
                    break
                end
            end
            ok || continue
            sub = isempty(others) || isempty(es) ? [Dict{Sym,Sym}()] : _solve_generic(es, others)
            for d in sub
                d = copy(d)
                d[v] = r
                push!(out, d)
            end
        end
        return out
    end
    nothing
end

function _solve_polynomial_system(eqs::Vector{<:Relation}, vars::Vector{Sym})
    inexact = false
    nums, dens = Sym[], Sym[]
    for eq in eqs
        ex = eq.lhs - eq.rhs
        if !_isexactex(ex)
            inexact = true
            ex = _exactfloats(ex)
        end
        n, d = numer_denom(cancel(ex))
        any(v -> has(d, v), vars) && push!(dens, d)
        atoms = Set{Sym}()
        _poly_atoms!(atoms, n) ||
            throw(ArgumentError("solve: complex floating point coefficients in a nonlinear system are not supported"))
        # an exponential factor of the whole equation, never 0, divided out (e^(xy) in
        # each of e^(xy)(1 - y(3 - x - y)) = 0, …; SymPy #4509)
        for a in collect(atoms)
            (a.kind == POW && _eq(a.args[1], E) && any(v -> has(a, v), vars)) || continue
            q = cancel(n / a)
            has(q, a) && continue
            qn, qd = numer_denom(q)
            any(v -> has(qd, v), vars) && continue
            n = qn
            empty!(atoms)
            _poly_atoms!(atoms, n)
        end
        for a in atoms
            !any(v -> _eq(a, v), vars) && any(v -> has(a, v), vars) &&
                throw(ArgumentError("solve: nonlinear systems must be polynomial or rational in $(join(vars, ", ")), not involve $a"))
        end
        iszero(n) || push!(nums, n)
    end
    # unknowns that an equation of their own determines last in the lex order, solved
    # first: d² = 8, p² = 3, x = d + p gives x = d + p, not x from x⁴ - 22x² + 25 with
    # d, p back from x (nested radicals; SymPy #23322). (Here, for the unknowns: the
    # variables for algebraic constants are placed on purpose.)
    own = [v for v in vars if any(n -> has(n, v) && all(u -> _eq(u, v) || !has(n, u), vars), nums)]
    ovars = vars
    if !isempty(own) && length(own) < length(vars) && !all(v -> v in own, vars[end-length(own)+1:end])
        ovars = [[v for v in vars if !(v in own)]; own]
    end
    sols = isempty(nums) ? [Dict{Sym,Sym}()] : _solve_algebraic(nums, ovars)
    # drop solutions at a pole
    filter!(s -> all(d -> !_vanishes(subs(d, s...)), dens), sols)
    if inexact
        # (with parameters too: their numbers floats again, not the 53-bit rationals the
        # floats were taken as; SymPy #24193)
        sols = [Dict{Sym,Sym}(k => (_hassymbol(v) ? _floatify(v) : Sym(N(v))) for (k, v) in s) for s in sols]
    end
    _uniquesols([_polish(s, nums, vars) for s in sols])
end

# a floating point solution refined by Newton's method on the system, in extended
# precision: back-substitution loses the relative accuracy of small components
# (H = 2.6e-13 for 9.5e-14). The original is kept when the iteration does not converge.
function _polish(s::Dict{Sym,Sym}, nums::Vector{Sym}, vars::Vector{Sym})
    (isempty(nums) || any(v -> !haskey(s, v) || _hassymbol(s[v]), vars)) && return s
    all(v -> _isexactex(s[v]), vars) && return s
    z0 = try ComplexF64[_evalc(s[v]) for v in vars] catch; return s end
    names = Tuple(v.name for v in vars)
    J = [diff(n, v) for n in nums, v in vars]
    ev(e, z) = _ev(e, _Named(NamedTuple{names}(Tuple(z))), BigFloat, Ref{Union{Nothing,Sym}}(nothing))
    z = setprecision(BigFloat, 256) do
        zb = Complex{BigFloat}.(z0)
        tol = big(2.0)^-200
        for _ in 1:30
            zi = zb
            f = Complex{BigFloat}[ev(n, zi) for n in nums]
            Jz = Complex{BigFloat}[ev(d, zi) for d in J]
            δ = try (Jz' * Jz) \ (Jz' * f) catch; return nothing end
            all(isfinite, δ) || return nothing
            zb -= δ
            maximum(abs, δ) <= tol * max(1, maximum(abs, zb)) && return zb
        end
        nothing
    end
    z === nothing && return s
    # the values Float64 rounding found: not a different solution
    all(isapprox.(ComplexF64.(z), z0; rtol = 1e-6, atol = 1e-6 * max(1, maximum(abs, z0)))) || return s
    Dict{Sym,Sym}(k => (i = findfirst(v -> _eq(v, k), vars); i === nothing ? w :
        (w0 = z0[i]; c = ComplexF64(z[i]); iszero(imag(w0)) ? Sym(real(c)) : Sym(real(c)) + Sym(imag(c)) * IM))
        for (k, w) in s)
end

# Algebraic constants in the coefficients (sqrt(3)) are not parameters: a Gröbner basis
# over Q(p) can have a leading coefficient that vanishes at p = sqrt(3) (p^2 - 3). Each
# b^(1/q) becomes a new last variable r with r^q - b in the system, and the solutions
# kept are those with r = b^(1/q). Only then: a new variable per constant is costly
# (10^(-189/20) gives r^20 - 10^-189), so the basis over Q(p) is tried first.
function _solve_algebraic(nums::Vector{Sym}, vars::Vector{Sym})
    try
        return _solve_groebner(nums, vars)
    catch e
        e isa ArgumentError && e.msg == _GROEBNER_ALGEBRAIC_MSG || rethrow()
    end
    # (the new variables last, else first: with im and parameters, a x + i a y = c, the
    # basis with r last met the same vanishing coefficient; SymPy #23889)
    out = try
        _solve_lifted(nums, vars, false)
    catch e
        e isa ArgumentError && e.msg == _GROEBNER_ALGEBRAIC_MSG || rethrow()
        _solve_lifted(nums, vars, true)
    end
    out === nothing && throw(ArgumentError(_GROEBNER_ALGEBRAIC_MSG))
    out
end

# the solutions with each algebraic constant b^(1/q) of the coefficients a new variable r
# (r^q - b in the system), kept where r = b^(1/q); nothing when there are no such
# constants. With first = true the new variables come first in the lex order, so they are
# eliminated: a univariate polynomial over Q(√3) becomes one over Q, which factors.
function _solve_lifted(nums::Vector{Sym}, vars::Vector{Sym}, first::Bool)
    atoms = Set{Sym}()
    foreach(n -> _poly_atoms!(atoms, n), nums)
    algs = sort!([a for a in atoms if _isalgconst(a)]; lt = _lt)
    isempty(algs) && return nothing
    rs = Sym[]
    taken(r) = any(n -> has(n, r), nums) || any(v -> _eq(v, r), vars)
    for i in eachindex(algs)
        k = i
        r = Sym(Symbol("_alg", k))
        while taken(r)
            k += length(algs)
            r = Sym(Symbol("_alg", k))
        end
        push!(rs, r)
    end
    sub = [a => r for (a, r) in zip(algs, rs)]
    eqs = Sym[expand(subs(n, sub...)) for n in nums]
    for (a, r) in zip(algs, rs)
        b, q = a.args[1], _denominator(a.args[2].num)
        push!(eqs, r^q - b^_numerator(a.args[2].num))
    end
    sols = _solve_groebner(eqs, first ? [rs; vars] : [vars; rs])
    out = Dict{Sym,Sym}[]
    for s in sols
        all(((a, r),) -> haskey(s, r) && _vanishes(s[r] - a), sub) || continue
        back = [r => a for (a, r) in sub]
        push!(out, Dict{Sym,Sym}(k => simplify(subs(v, back...)) for (k, v) in s if !any(r -> _eq(k, r), rs)))
    end
    out
end

# b^(p/q), b and p/q rational: an algebraic number
_isalgconst(a::Sym) = a.kind == POW && a.args[1].kind == NUMBER && isexact(a.args[1].num) &&
    a.args[2].kind == NUMBER && isexact(a.args[2].num) && !_isint(a.args[2].num)

# Back-substitution divides by the leading coefficient of each level's polynomial in its
# variable. Where that coefficient involves free unknowns (x1 (x5 + 1) - x2: x5 free),
# the component on which it vanishes is lost (SymPy #27008): each such factor is added to
# the system and that system solved too. Components already solved (the same basis
# reached through other factors) are skipped; past `_MAX_COMPONENTS` an error, rather
# than an answer missing solutions.
const _MAX_COMPONENTS = 256
const _COMPONENTS = ScopedValue{Union{Nothing,Set{Vector{Sym}}}}(nothing)

function _solve_groebner(nums::Vector{Sym}, vars::Vector{Sym})
    _COMPONENTS[] === nothing && return with(() -> _solve_groebner(nums, vars), _COMPONENTS => Set{Vector{Sym}}())
    # an equation that is a product, x (x - 1) (…) = 0: the system for each factor, whose
    # bases are smaller (one basis of the product took minutes; SymPy #24500)
    for (i, n) in enumerate(nums)
        fs = _unknown_factors([n], vars)
        length(fs) >= 2 || continue
        rest = Sym[nums[j] for j in eachindex(nums) if j != i]
        out = Dict{Sym,Sym}[]
        for f in fs
            append!(out, _solve_groebner([rest; f], vars))
        end
        return _uniquesols(out)
    end
    _parametric_degree_guard(nums, vars)
    G = groebner(nums, vars...)
    G == [ONE] && return Dict{Sym,Sym}[]
    seen = _COMPONENTS[]
    G in seen && return Dict{Sym,Sym}[]
    push!(seen, G)
    length(seen) > _MAX_COMPONENTS && throw(ArgumentError("solve: the system splits into more than " *
        "$_MAX_COMPONENTS components (where divisors of its solutions vanish); not supported"))
    degen = Sym[]
    out = _solve_groebner_basis(G, nums, vars, degen)
    for f in _unknown_factors(degen, vars)
        append!(out, _solve_groebner([nums; f], vars))
    end
    isempty(degen) ? out : _uniquesols(out)
end

# With parameters, the system at sample values of them: when the last unknown's
# polynomial there has an irreducible factor of degree > 4 that does not decompose, so has
# the generic one (specializing only splits factors), whose roots solve cannot give; an
# error then, before the basis over the parameters' rational functions, which can run for
# hours (two quartics with 10 parameters; SymPy #23604)
function _parametric_degree_guard(nums::Vector{Sym}, vars::Vector{Sym})
    length(vars) >= 2 || return
    ps = Sym[]
    for n in nums, a in _named(n)
        any(v -> _eq(v, a), vars) || any(q -> _eq(q, a), ps) || push!(ps, a)
    end
    isempty(ps) && return
    atoms = Set{Sym}()
    all(n -> _poly_atoms!(atoms, n), nums) || return
    all(_isnamed, atoms) || return
    vals = [p => Sym(SymNumber((3i + 4) // (2i + 7))) for (i, p) in enumerate(ps)]
    G = try groebner([expand(subs(n, vals...)) for n in nums], vars...) catch err
        err isa ArgumentError || rethrow(); return
    end
    last = [g for g in G if _mainvar(g, vars) == length(vars)]
    length(last) == 1 && _onlyvar(last[1], vars[end]) || return
    _, facs = factor(Poly{SymNumber}(last[1], [vars[end]]))
    for (f, _) in facs
        d = degree(f)
        # a cubic or quartic in many parameters: Cardano's or Ferrari's formula over
        # coefficients in all of them, and the basis to get there, are too large to use
        if 3 <= d <= 4 && length(ps) >= _PARAMETRIC_RADICAL_MAX
            throw(ArgumentError("solve: the solutions are roots of an irreducible polynomial of degree $d in $(vars[end]) whose coefficients involve $(length(ps)) parameters; a closed form is too large to compute or use. Substitute numbers for the parameters"))
        end
        d > 4 || continue
        c = _xcoeffs(f)
        chain = _decompose(c)
        (length(chain) > 1 && all(g -> length(g) <= 5, chain)) && continue
        throw(ArgumentError("solve: with the parameters, the solutions are roots of an irreducible polynomial of degree $d in $(vars[end]), which have no closed form; substitute numbers for the parameters (the roots are then found numerically)"))
    end
end
const _PARAMETRIC_RADICAL_MAX = 6

function _unknown_factors_add!(out, vars, b)
    if b.kind == MUL
        for (a, p) in zip(b.args, b.exps)
            p.kind == NUMBER && p.num > N0 && _unknown_factors_add!(out, vars, a)
        end
        return
    elseif b.kind == POW
        p = b.args[2]
        p.kind == NUMBER && p.num > N0 && _unknown_factors_add!(out, vars, b.args[1])
        return
    end
    any(v -> has(b, v), vars) || return
    atoms = Set{Sym}()
    _poly_atoms!(atoms, b)
    all(_isnamed, atoms) || return            # a polynomial (no radicals of values found)
    f = try factor(b) catch err; err isa ArgumentError || rethrow(); b end
    f.kind in (MUL, POW) && return _unknown_factors_add!(out, vars, f)
    f = _content_free(f)
    ff = f
    any(o -> cancel(o / ff).kind == NUMBER, out) || push!(out, ff)
end

# the irreducible factors (up to constants) of the expressions in D that involve vars:
# through products and powers (sqrt(-y^2) vanishes where y does)
function _unknown_factors(D::Vector{Sym}, vars::Vector{Sym})
    out = Sym[]
    foreach(c -> _unknown_factors_add!(out, vars, numer_denom(c)[1]), D)
    out
end

function _solve_groebner_basis(G::Vector{Sym}, nums::Vector{Sym}, vars::Vector{Sym}, degen::Vector{Sym})
    _DIVISORS[] === nothing || foreach(g -> _gb_divisors(g, vars), G)
    # split on the irreducible factors of the last variable's polynomial
    n = length(vars)
    last = [g for g in G if _mainvar(g, vars) == n]
    if length(last) == 1 && _onlyvar(last[1], vars[n])
        _, facs = factor(Poly{SymNumber}(last[1], [vars[n]]))
        if length(facs) > 1
            out = Dict{Sym,Sym}[]
            for (f, _) in facs
                degree(f) >= 1 || continue
                Gf = groebner([G; Sym(f)], vars...)
                Gf == [ONE] || append!(out, _backsub(Gf, vars, n, Dict{Sym,Sym}(), degen))
            end
            return out
        end
    end
    _backsub(G, vars, n, Dict{Sym,Sym}(), degen)
end

# a basis element's leading coefficient (lex in vars) and the denominators of its
# coefficients: the basis over Q(parameters) divided by them
function _gb_divisors(g::Sym, vars::Vector{Sym})
    P = try Poly{Sym}(g, vars) catch; return end
    # (cs typed and a loop, not foreach: P comes from a try, and on Julia 1.12
    # foreach(f, cs) was compiled for cs::Any, so any package's new foreach method
    # invalidated it and ~1300 SymJ methods above it; test/compile.jl)
    evs, cs = collect(exponent_vectors(P)), Sym[c for c in coefficients(P)]
    isempty(cs) && return
    _divisor!(cs[argmax(evs)])
    for c in cs
        _divisor!(numer_denom(c)[2])
    end
end

# p a polynomial in x alone, with rational coefficients
_onlyvar(p::Sym, x::Sym) = (atoms = Set{Sym}(); _poly_atoms!(atoms, p) && all(a -> _eq(a, x), atoms))

# the index of the first of vars that p involves (0 if none)
_mainvar(p::Sym, vars::Vector{Sym}) = something(findfirst(v -> has(p, v), vars), 0)

function _backsub(G::Vector{Sym}, vars::Vector{Sym}, k::Int, sol::Dict{Sym,Sym}, degen::Vector{Sym} = Sym[])
    k == 0 && return [sol]
    x = vars[k]
    pairs = [v => sol[v] for v in vars[(k+1):end] if haskey(sol, v)]
    # an element c x + c0 with c a nonzero number: x = -c0/c at once, c0 substituted
    # unexpanded; the only x there is (expanding powers of a nested quartic root, then
    # cancelling radicals to solve, ran for minutes; SymPy #12345)
    for g in G
        _mainvar(g, vars) == k || continue
        P = try Poly{Sym}(g, [x]) catch; continue end
        degree(P, x) == 1 || continue
        c = coeff(g, x, 1)
        (c.kind == NUMBER && !iszero(c.num)) || continue
        s = copy(sol)
        c0 = expand(g - c * x)
        s[x] = isempty(pairs) ? -c0 / c : -subs(c0, pairs...) / c
        return _backsub(G, vars, k - 1, s, degen)
    end
    qs, gs = Sym[], Sym[]
    for g in G
        _mainvar(g, vars) == k || continue
        q = isempty(pairs) ? g : expand(subs(g, pairs...))
        if !has(q, x)
            # a leading coefficient vanished entirely; a nonzero number: no solution here
            _vanishes(q) && continue
            _hassymbol(q) && continue
            return Dict{Sym,Sym}[]
        end
        push!(qs, q); push!(gs, g)
    end
    isempty(qs) && return _backsub(G, vars, k - 1, sol, degen)      # x is free
    # (the degrees found first, not by the sort: Julia 1.13 recorded 30 000 dependencies for
    # a sort that calls _xdegree, and took a second more to load them)
    p = sortperm(Int[_xdegree(q, x) for q in qs])
    qs, gs = qs[p], gs[p]
    # where a factor common to q's coefficients vanishes, x is free there. With radicals
    # of the values above in it (c - √(1 - c²), c free), the factor of the basis element
    # before they were substituted (c - s), a polynomial in the unknowns, as the component
    # (x² + y² + 2xy s = 25, …, s² + c² = 1 lost x = √10, y = √5; SymPy #26070)
    ct = _xcontent(qs[1], x)
    ct !== nothing && any(v -> has(ct, v), vars) && push!(degen, ct)
    atoms = Set{Sym}()
    q1 = qs[1]
    if ct === nothing ? any(v -> has(q1, v), vars) : !(_poly_atoms!(atoms, ct) && all(_isnamed, atoms))
        cg = _xcontent(gs[1], x)
        cg !== nothing && any(v -> has(cg, v), vars) && push!(degen, cg)
    end
    out = Dict{Sym,Sym}[]
    rs = _solve1(qs[1], x)
    # numeric roots and no parameters: this level and the rest at 256 bits
    if any(r -> !_isexactex(r), rs) && all(r -> !_hassymbol(r), rs) &&
       all(v -> haskey(sol, v), vars[(k+1):end]) && all(v -> _isexactex(v) && !_hassymbol(v), values(sol)) &&
       all(g -> all(p -> any(v -> _eq(p, v), vars), _named(g)), G)
        big = _backsub_big(G, vars, k, Dict{Sym,Complex{BigFloat}}(v => Complex{BigFloat}(_bigvalue(w, 256)) for (v, w) in sol))
        big === nothing || return [merge(sol, b) for b in big]
    end
    for r in rs
        all(q -> _satisfies(q ~ 0, x, r), qs[2:end]) || continue
        # where r's denominator vanishes, the formula does not give the solutions
        den = numer_denom(r)[2]
        any(v -> has(den, v), vars) && push!(degen, den)
        s = copy(sol)
        s[x] = r
        append!(out, _backsub(G, vars, k - 1, s, degen))
    end
    out
end

# levels k, k-1, …, 1 of the back-substitution numerically at 256 bits, from the values
# above: Float64 roots substituted into a lex basis lose their accuracy level by level
# (x² + y² + w² = 1, x⁵ + y = 3/10, xyw = 1/100 gave x = -5.3e4 for -0.035, residuals
# to 1e34; SymPy #14799). The new values as Float64 numbers; nothing when a level
# cannot be done this way (a free unknown, a vanishing polynomial).
function _backsub_big(G::Vector{Sym}, vars::Vector{Sym}, k::Int, vals::Dict{Sym,Complex{BigFloat}})
    setprecision(BigFloat, 256) do
        out = _backsub_big_rec(G, vars, k, vals)
        out === nothing && return nothing
        [Dict{Sym,Sym}(v => (abs(imag(z)) <= big(10.0)^-40 * max(1, abs(z)) ? Sym(Float64(real(z))) :
                             Sym(Float64(real(z))) + Sym(Float64(imag(z))) * IM)
                       for (v, z) in d if !haskey(vals, v)) for d in out]
    end
end

# (typed arguments: untyped, vars[(k+1):end] was an abstract lastindex on Julia 1.14, and a
# package adding a lastindex method (JSON) invalidated the code above it)
function _backsub_big_rec(G::Vector{Sym}, vars::Vector{Sym}, k::Int, vals::Dict{Sym,Complex{BigFloat}})
    k == 0 && return [vals]
    x = vars[k]
    above = [v for v in vars[(k+1):end]]
    nt = _Named(NamedTuple{Tuple(v.name for v in above)}(Tuple(vals[v] for v in above)))
    C = Complex{BigFloat}
    cs = Vector{C}[]
    for g in G
        _mainvar(g, vars) == k || continue
        P = try Poly{Sym}(g, [x]) catch; return nothing end
        c = zeros(C, degree(P, x) + 1)
        for (ev, cf) in zip(exponent_vectors(P), coefficients(P))
            c[ev[1] + 1] = C(_ev(Sym(cf), nt, C, Ref{Union{Nothing,Sym}}(nothing)))
        end
        scale = maximum(abs, c)
        tol = big(10.0)^-50 * max(1, scale)
        while length(c) > 1 && abs(c[end]) <= tol
            pop!(c)
        end
        if length(c) == 1
            abs(c[1]) <= tol && continue                  # vanishes here
            return Dict{Sym,C}[]                          # a nonzero constant: no solution
        end
        push!(cs, c)
    end
    isempty(cs) && return nothing                         # x free
    sort!(cs; by = length)
    m = (cs[1] ./ cs[1][end])::Vector{C}           # (concrete for evalpoly: see above)
    n = length(m) - 1
    z = _aberth(m, 1e-60)::Vector{C}
    dm = C[j * m[j + 1] for j in 1:n]
    for j in eachindex(z), _ in 1:8
        d = evalpoly(z[j], dm)
        iszero(d) && break
        z[j] -= evalpoly(z[j], m) / d
    end
    out = Dict{Sym,C}[]
    for r in z
        # the other polynomials of the level vanish at r, relative to their terms' size
        all(c -> abs(evalpoly(r, c)) <= big(10.0)^-30 * max(1, sum(abs(c[j]) * abs(r)^(j - 1) for j in eachindex(c))), cs[2:end]) || continue
        any(u -> abs(u[x] - r) <= big(10.0)^-40 * max(1, abs(r)), out) && continue   # (a repeated root once)
        sub = _backsub_big_rec(G, vars, k - 1, merge(vals, Dict(x => r)))
        sub === nothing && return nothing
        append!(out, sub)
    end
    out
end

# the gcd of q's coefficients in x, c for q = c x^d (nothing when q is not a polynomial
# in x, or when they have no common factor)
function _xcontent(q::Sym, x::Sym)
    P = try Poly{Sym}(q, [x]) catch; return nothing end
    cs = Sym[Sym(c) for c in coefficients(P)]
    isempty(cs) && return nothing
    g = length(cs) == 1 ? cs[1] : try reduce(gcd, cs) catch err; err isa ArgumentError || rethrow(); return nothing end
    _hassymbol(g) ? g : nothing
end

# the roots of q in x: numeric when floating point values were substituted into it
# (complex ones too, which `solve` does not take as coefficients)
function _solve1(q::Sym, x::Sym)
    (_isexactex(q) || _hassymbol(subs(q, x => ZERO))) && return _solve_eq(q ~ 0, x)
    P = Poly{Sym}(q, [x])
    c = fill(ZERO, degree(P, x) + 1)
    for (ev, cf) in zip(exponent_vectors(P), coefficients(P))
        c[ev[1]+1] = cf
    end
    _numeric_roots(c)
end

_xdegree(q::Sym, x::Sym) = try degree(Poly{Sym}(q, [x]), x) catch; typemax(Int) end

# zero, exactly or numerically (to high precision) when it is a constant
function _vanishes(e::Sym)
    (iszero(e) || iszero(cancel(e))) && return true
    _hassymbol(e) && return false
    v = try N(e) catch; return false end
    abs(v) <= 1e-12 * max(1, abs(v))
end

function _uniquesols(sols::Vector{Dict{Sym,Sym}})
    out = Dict{Sym,Sym}[]
    for s in sols
        any(t -> keys(t) == keys(s) && all(k -> _vanishes(t[k] - s[k]), keys(s)), out) || push!(out, s)
    end
    _drop_special(out)
end

# solutions that are special cases of a family among the others dropped: {x = 0, y = 0}
# lies in {x = 0} (y free, as an unknown missing from the Dict or y => y is), the
# family's free unknowns taking s's values (x y = x z = x v = 0: two families, not
# eight; SymPy #23110)
function _drop_special(sols::Vector{Dict{Sym,Sym}})
    2 <= length(sols) <= 200 || return sols
    function within(s, t)
        s === t && return false
        for (k, w) in t
            if haskey(s, k)
                d = try subs(w, s...) - s[k] catch; return false end
                _vanishes(d) || return false
            else
                _eq(w, k) || return false
            end
        end
        true
    end
    keep = [!any(t -> within(s, t), sols) for s in sols]
    # (two families each within the other, the same set: the first kept)
    for i in eachindex(sols), j in 1:(i - 1)
        keep[i] || keep[j] || !(within(sols[i], sols[j]) && within(sols[j], sols[i])) || (keep[j] = true)
    end
    sols[keep]
end

# exact: no floating point numbers anywhere in the expression
_isexactex(e::Sym) = e.kind == NUMBER ? isexact(e.num) :
    (e.kind == ADD ? isexact(e.num) && all(isexact, e.coefs) : e.kind == MUL ? isexact(e.num) : true) &&
    all(_isexactex, e.args) && all(_isexactex, e.exps)

# floating point numbers replaced by the rationals they represent exactly
_exactnum(n::SymNumber)::Sym = isexact(n) ? Sym(n) :
    (v = N(Sym(n)); v isa Real && !isfinite(v) ? Sym(n) : v isa Real ? Sym(SymNumber(Rational{BigInt}(v))) :
     throw(ArgumentError("solve: complex floating point coefficients in a nonlinear system are not supported")))
# (short = true: the shortest rational within rounding, 0.3 as 3/10, not 5404319552844595/2^54)
function _exactfloats(e::Sym; short::Bool = false)
    k = e.kind
    q(c) = short && !isexact(c) && (v = N(Sym(c)); v isa Real && isfinite(v)) ? Sym(SymNumber(Rational{BigInt}(rationalize(BigInt, Float64(v))))) :
        _exactnum(c)
    r(a) = _exactfloats(a; short)
    k == NUMBER && return q(e.num)
    k == ADD && return q(e.num) + _add_many(q(c) * r(a) for (c, a) in zip(e.coefs, e.args))
    k == MUL && return q(e.num) * prod((r(a)^r(x) for (a, x) in zip(e.args, e.exps)); init = ONE)
    k == POW && return r(e.args[1])^r(e.args[2])
    k == FN && return apply_function(e.name, Sym[r(a) for a in e.args])
    e
end


# log(A) = log(B) as A = B: the principal logarithm is one to one on the nonzero
# numbers, so the two are equivalent where A ≠ 0 (SymPy #23662). The equation, and the
# A that must not vanish, or nothing when eq is not of that form.
function _log_eq(eq::Relation, vars::Vector{Sym})
    d = expand(eq.lhs - eq.rhs)
    d.kind == ADD && iszero(d.num) && length(d.args) == 2 || return nothing
    (c1, t1), (c2, t2) = zip(d.coefs, d.args)
    c1 == -c2 || return nothing
    islog(t) = t.kind == FN && t.name === :log && length(t.args) == 1
    (islog(t1) && islog(t2)) || return nothing
    A, B = t1.args[1], t2.args[1]
    any(v -> has(A, v) || has(B, v), vars) || return nothing
    Relation(:eq, A, B), A
end

# a system that is not polynomial, by elimination: an unknown that an equation gives
# as a rational function of the others (x = 0.0015 z) substituted into the rest; or the
# equations that are polynomial solved first, their solutions (families too) put into
# the others (2x/y - 2xy = 0 gives y = ±1, then log(1/x) + 1 = 0; SymPy #22723,
# #23318). nothing when neither applies.
function _solve_by_elimination(eqs::Vector{<:Relation}, vars::Vector{Sym})
    length(vars) >= 2 || return nothing
    # floats: the system with the rationals they stand for, the solutions floats again
    if !all(e -> _isexactex(e.lhs) && _isexactex(e.rhs), eqs)
        ex = Relation[Relation(:eq, _exactfloats(e.lhs; short = true), _exactfloats(e.rhs; short = true)) for e in eqs]
        rx = _solve_by_elimination(ex, vars)
        rx === nothing && return nothing
        num(v) = _hassymbol(v) ? _floatify(v) : (w = N(v); w isa Number ? Sym(w) : v)
        return [Dict{Sym,Sym}(k => num(v) for (k, v) in s) for s in rx]
    end
    ds = [e.lhs - e.rhs for e in eqs]
    function ispoly(e)
        atoms = Set{Sym}()
        n, d = numer_denom(cancel(_exactfloats(e)))         # (floats count as numbers)
        _poly_atoms!(atoms, n) && _poly_atoms!(atoms, d) &&
            !any(a -> !any(v -> _eq(a, v), vars) && any(v -> has(a, v), vars), atoms)
    end
    # an unknown of degree 1 in a polynomial equation, its coefficient free of the
    # unknowns: v = -c₀/c₁
    for (i, e) in enumerate(ds)
        ispoly(e) || continue
        n, d = numer_denom(cancel(e))
        for v in vars
            has(n, v) || continue
            Pv = try Poly{Sym}(n, [v]) catch; continue end
            degree(Pv, v) == 1 || continue
            c1, c0 = coeff(n, v, 1), coeff(n, v, 0)
            any(u -> has(c1, u), vars) && continue
            iszero(c1) && continue
            r = cancel(-c0 / c1)
            others = [u for u in vars if !_eq(u, v)]
            rest = Relation[Relation(:eq, subs(eqs[j].lhs, v => r), subs(eqs[j].rhs, v => r)) for j in eachindex(eqs) if j != i]
            rest = [f for f in rest if !iszero(simplify(f.lhs - f.rhs))]
            sub = isempty(rest) ? [Dict{Sym,Sym}()] :
                  try _solve_generic(rest, others) catch err; err isa ArgumentError || rethrow(); return nothing end
            sub isa AbstractVector || return nothing
            out = Dict{Sym,Sym}[]
            for s in sub
                s = copy(s)
                s[v] = cancel(subs(r, s...))
                _defined_in(eqs, s, vars) && push!(out, s)
            end
            return out
        end
    end
    # an unknown an equation gives explicitly, v = f(others) with f any expression free
    # of v, substituted into the rest (x eʸ = 2, y = log x: x² = 2)
    for (i, e) in enumerate(ds)
        e = expand(e)
        e.kind == ADD || continue
        for v in vars
            k = findfirst(t -> _eq(t, v), e.args)
            k === nothing && continue
            r = -(e - Sym(e.coefs[k]) * v) / Sym(e.coefs[k])
            has(r, v) && continue
            others = [u for u in vars if !_eq(u, v)]
            rest = Relation[]
            for j in eachindex(eqs)
                j == i && continue
                f = try Relation(:eq, subs(eqs[j].lhs, v => r), subs(eqs[j].rhs, v => r)) catch err
                    _isdivzero(err) || rethrow(); return nothing
                end
                iszero(simplify(f.lhs - f.rhs)) || push!(rest, f)
            end
            sub = isempty(rest) ? [Dict{Sym,Sym}()] :
                  try _solve_generic(rest, others) catch err; err isa ArgumentError || rethrow(); return nothing end
            sub isa AbstractVector || return nothing
            out = Dict{Sym,Sym}[]
            for t in sub
                t = copy(t)
                t[v] = subs(r, t...)
                _defined_in(eqs, t, vars) && push!(out, t)
            end
            return out
        end
    end
    # the polynomial equations first
    P = [i for i in eachindex(ds) if ispoly(ds[i])]
    (isempty(P) || length(P) == length(ds)) && return nothing
    pvars = [v for v in vars if any(i -> has(ds[i], v), P)]
    psols = try _solve_generic(eqs[P], pvars) catch err; err isa ArgumentError || rethrow(); return nothing end
    psols isa AbstractVector || return nothing
    out = Dict{Sym,Sym}[]
    for s in psols
        fixed = Dict{Sym,Sym}(k => v for (k, v) in s if !_eq(k, v))
        isempty(fixed) && return nothing
        rest = Relation[]
        ok = true
        for j in eachindex(eqs)
            j in P && continue
            f = try Relation(:eq, subs(eqs[j].lhs, fixed...), subs(eqs[j].rhs, fixed...)) catch err
                _isdivzero(err) || rethrow()
                ok = false; break
            end
            g = f.lhs - f.rhs
            if any(v -> has(g, v), vars)
                push!(rest, f)
            else
                # (undefined, log(1/0), or false: not a solution)
                _defined_at_all(g) && iszero(simplify(g)) || (ok = false; break)
            end
        end
        ok || continue
        left = [v for v in vars if !haskey(fixed, v)]
        # (a branch whose rest cannot be solved is no proof it has no solutions: the whole
        # elimination gives up, as solve then says; x² + y² = 1, y = eˣ gave [], (0, 1) a
        # solution; SymPy #6613)
        sub = isempty(rest) ? [Dict{Sym,Sym}()] :
              try _solve_generic(rest, left) catch err; err isa ArgumentError || rethrow(); return nothing end
        sub isa AbstractVector || return nothing
        for t in sub
            d = Dict{Sym,Sym}(k => cancel(subs(v, t...)) for (k, v) in fixed)
            merge!(d, t)
            _defined_in(eqs, d, vars) && push!(out, d)
        end
    end
    out
end
_defined_at_all(g::Sym) = (v = try N(g) catch; return true end; !(v isa Number) || isfinite(v))

function _drop_exp_factors(eq::Relation, vars::Vector{Sym})
    g = eq.lhs - eq.rhs
    g.kind == MUL || return eq
    keep = [!(b === E && any(v -> has(p, v), vars)) for (b, p) in zip(g.args, g.exps)]
    all(keep) && return eq
    Relation(:eq, Sym(g.num) * prod((b^p for (b, p, k) in zip(g.args, g.exps, keep) if k); init = ONE), ZERO)
end

# lhs - rhs as a - b with a, b positive products of positive numbers to powers with the
# unknowns: log a = log b, expanded (linear when the exponents are); nothing otherwise
function _exp_products_logged(eq::Relation, vars::Vector{Sym})
    e = expand(eq.lhs - eq.rhs)
    (e.kind == ADD && iszero(e.num) && length(e.args) == 2) || return nothing
    (c1, t1), (c2, t2) = zip(e.coefs, e.args)
    (c1 > N0) == (c2 > N0) && return nothing
    # log of a positive rational with its prime powers apart: log 32 = 5 log 2
    function lg(r)
        r.kind == NUMBER && isexact(r.num) || return log(r)
        out = ZERO
        for (v, sg) in ((_numerator(r.num), 1), (_denominator(r.num), -1))
            v == 1 && continue
            p, k = _int_root_power(BigInt(v))
            out += sg * k * log(Sym(SymNumber(p)))
        end
        out
    end
    function logof(c, t)
        s = lg(Sym(abs(c)))
        fs = t.kind == MUL ? collect(zip(t.args, t.exps)) : t.kind == POW ? [(t.args[1], t.args[2])] : [(t, ONE)]
        t.kind == MUL && (s += lg(Sym(t.num)))
        for (b, q) in fs
            (b.kind == NUMBER && isexact(b.num) && b.num > N0) || return nothing
            s += q * lg(b)
        end
        s
    end
    any(v -> has(t1, v), vars) && any(v -> has(t2, v), vars) || return nothing
    l1, l2 = logof(c1, t1), logof(c2, t2)
    (l1 === nothing || l2 === nothing) && return nothing
    Relation(:eq, expand(l1 - l2), ZERO)
end

function _solve_complex_parts(eqs::Vector{<:Relation}, vars::Vector{Sym})
    parted(t) = t.kind == FN && t.name in (:real, :imag, :conj, :abs) && length(t.args) == 1 && any(v -> has(t.args[1], v), vars)
    any(eq -> _has_node(eq.lhs - eq.rhs, parted), eqs) || return nothing
    A = _SYSTEM_ASSUME[]
    realv(v) = A !== nothing && _isreal(v, A) === true
    # every unknown in them assumed real, and an abs: the real abs path (|u| = ±u)
    inside = unique!(Sym[v for eq in eqs for v in vars if _has_node(eq.lhs - eq.rhs, t -> parted(t) && has(t.args[1], v))])
    all(realv, inside) && any(eq -> _has_node(eq.lhs - eq.rhs, t -> parted(t) && t.name === :abs), eqs) && return nothing
    re = Dict{Sym,Sym}(v => Sym(Symbol(v.name, "_re")) for v in vars)
    im = Dict{Sym,Sym}(v => realv(v) ? ZERO : Sym(Symbol(v.name, "_im")) for v in vars)
    parts = Sym[]
    foreach(v -> (push!(parts, re[v]); realv(v) || push!(parts, im[v])), vars)
    split(e) = (e = expand(subs(e, (v => re[v] + IM * im[v] for v in vars)...));
                a = expand(subs(e, IM => ZERO)); b = expand((e - a) / IM);
                (has(a, IM) || has(b, IM)) ? nothing : (a, b))
    reqs = Relation[]
    for eq in eqs
        failed = Ref(false)
        # (the walk is bottom-up: an inner real(u) is already a real expression in the parts)
        e = _replace_walk(eq.lhs - eq.rhs) do t
            parted(t) || return nothing
            ab = split(t.args[1])
            ab === nothing && (failed[] = true; return nothing)
            a, b = ab
            t.name === :real ? a : t.name === :imag ? b : t.name === :conj ? a - IM * b : sqrt(a^2 + b^2)
        end
        failed[] && return nothing
        abe = split(e)
        abe === nothing && return nothing
        A_, B_ = abe
        iszero(A_) || push!(reqs, Relation(:eq, A_, ZERO))
        iszero(B_) || push!(reqs, Relation(:eq, B_, ZERO))
    end
    sols = try
        _solve_generic(reqs, parts)
    catch err
        err isa ArgumentError || rethrow()
        throw(ArgumentError("solve: the system was solved over the complex numbers (through the real and imaginary parts of $(join(vars, ", "))), and its solutions were not found there; for the real solutions, assume the unknowns real: assume = ($(join(("$v ∈ ℝ" for v in vars), ", "))$(length(vars) == 1 ? "," : ""))"))
    end
    sols isa AbstractVector || return nothing
    out = Dict{Sym,Sym}[]
    for s in sols
        # complex values of a and b are no solution of the real system's meaning
        bad = false
        for p in parts
            w = get(s, p, p)
            _hassymbol(w) && continue
            v = try _evalc(w) catch; continue end
            abs(imag(v)) > 1e-12 * max(1, abs(v)) && (bad = true; break)
        end
        bad && continue
        push!(out, Dict{Sym,Sym}(v => simplify(get(s, re[v], re[v]) + IM * (iszero(im[v]) ? ZERO : get(s, im[v], im[v]))) for v in vars))
    end
    out
end

# the assumptions of the system being solved (solve(eqs, vars; assume)), or nothing
const _SYSTEM_ASSUME = ScopedValue{Any}(nothing)

# the system's unknowns each either bare (polynomially) or only through generators of
# itself: powers b^(c v) of a constant base (one generator g per unknown, the powers
# integer powers of it, as one equation's _common_power), one function of it
# (sin(2x), log(x + 1)), or sin and cos (and tan) of one argument, as s and c with
# s² + c² = 1. A polynomial system in the generators and the bare unknowns, then each
# unknown from its generator's values (3eˣ - 2eʸ = 17, 5eˣ + 3eʸ = 41: x = log 7,
# y = log 2, SymPy #17941; a e^(-90b) = 33, a e^(-92b) = 66, SymPy #24060;
# sin x + cos y = 1, sin x - cos y = 0). A power of a sum of unknowns is the product of
# their powers (2^(x + y) = 2ˣ 2ʸ). nothing when the system is not of this form.
const _GEN_FNS = (:sin, :cos, :tan, :sinh, :cosh, :tanh, :log, :asin, :acos, :atan, :asinh, :acosh, :atanh)
_topdown(f, e::Sym) = (v = f(e); v === nothing ? _replace_parts(t -> _topdown(f, t), e) : v)

function _solve_exp_generators(eqs::Vector{<:Relation}, vars::Vector{Sym})
    es = Sym[expand(e.lhs - e.rhs) for e in eqs]
    isvar(t) = any(v -> _eq(t, v), vars)
    varsin(t) = [v for v in vars if has(t, v)]
    # an exponent q as q₀ + Σ q_v, each q_v in v alone; nothing when a term has two
    function split_exponent(q)
        q = expand(q)
        terms = q.kind == ADD ? [(Sym(c) * t) for (c, t) in zip(q.coefs, q.args)] : [q]
        q0 = q.kind == ADD ? Sym(q.num) : ZERO
        parts = Dict{Sym,Sym}()
        for t in terms
            vs = varsin(t)
            length(vs) > 1 && return nothing
            isempty(vs) ? (q0 += t) : (parts[only(vs)] = get(parts, only(vs), ZERO) + t)
        end
        q0, parts
    end
    ispow(t) = t.kind == POW && isempty(varsin(t.args[1])) && !isempty(varsin(t.args[2]))
    isfn(t) = t.kind == FN && t.name in _GEN_FNS && length(t.args) == 1 && !isempty(varsin(t.args[1]))
    patoms = Dict{Sym,Vector{Sym}}(v => Sym[] for v in vars)
    fatoms = Dict{Sym,Vector{Sym}}(v => Sym[] for v in vars)
    bare = Set{Sym}()
    ok = Ref(true)
    addto!(l, a) = any(o -> _eq(o, a), l) || push!(l, a)
    for e in es
        _topdown(e) do t
            if isvar(t)
                push!(bare, t)
            elseif ispow(t)
                sp = split_exponent(t.args[2])
                sp === nothing && (ok[] = false; return t)
                for (v, q) in sp[2]
                    addto!(patoms[v], pow(t.args[1], q))
                end
            elseif isfn(t)
                vs = varsin(t.args[1])
                length(vs) == 1 || (ok[] = false; return t)
                addto!(fatoms[only(vs)], t)
            else
                return nothing
            end
            t
        end
        ok[] || return nothing
    end
    # each unknown's generator: (:pow, g, u, atoms, ks, cs), (:fn, g, u), (:trig, A, s, c)
    gens = Dict{Sym,Tuple}()
    for v in vars
        pa, fa, b = patoms[v], fatoms[v], v in bare
        isempty(pa) && isempty(fa) && continue
        (b || (!isempty(pa) && !isempty(fa))) && return nothing
        if !isempty(pa)
            g, ks, cs = length(pa) == 1 ? (pa[1], [1], Sym[ONE]) : something(_common_power(pa), (nothing, nothing, nothing))
            g === nothing && return nothing
            gens[v] = (:pow, g, Sym(Symbol("_eg_", v.name)), pa, ks, cs)
        elseif length(fa) == 1
            gens[v] = (:fn, fa[1], Sym(Symbol("_eg_", v.name)))
        else
            A = fa[1].args[1]
            all(t -> t.name in (:sin, :cos, :tan) && _eq(t.args[1], A), fa) || return nothing
            gens[v] = (:trig, A, Sym(Symbol("_es_", v.name)), Sym(Symbol("_ec_", v.name)))
        end
    end
    isempty(gens) && return nothing
    # the equations in the generators
    function rep(t)
        if ispow(t)
            q0, parts = split_exponent(t.args[2])
            res = pow(t.args[1], q0)
            for (v, q) in parts
                _, _, u, pa, ks, cs = gens[v]
                a = pow(t.args[1], q)
                i = findfirst(o -> _eq(o, a), pa)
                res *= cs[i] * u^ks[i]
            end
            return res
        elseif isfn(t)
            G = gens[only(varsin(t.args[1]))]
            G[1] === :fn && return G[3]
            _, A, s, c = G
            return t.name === :sin ? s : t.name === :cos ? c : s / c
        end
        nothing
    end
    nes = Sym[_topdown(rep, e) for e in es]
    any(e -> any(v -> haskey(gens, v) && has(e, v), vars), nes) && return nothing
    us = Sym[]
    for v in vars
        haskey(gens, v) || (push!(us, v); continue)
        G = gens[v]
        G[1] === :trig ? (push!(us, G[3]); push!(us, G[4]); push!(nes, G[3]^2 + G[4]^2 - 1)) : push!(us, G[3])
    end
    usols = try _solve_generic(Relation[Relation(:eq, e, ZERO) for e in nes], us) catch err
        err isa ArgumentError || rethrow(); return nothing
    end
    usols isa AbstractVector || return nothing
    out = Dict{Sym,Sym}[]
    for d in usols
        choices = Vector{Sym}[]
        back = Pair{Sym,Sym}[]                    # free generators: u => g(v)
        good = true
        for v in vars
            haskey(gens, v) || (push!(choices, Sym[get(d, v, v)]); continue)
            G = gens[v]
            if G[1] === :trig
                _, A, s, c = G
                ws, wc = get(d, s, s), get(d, c, c)
                if _eq(ws, s) || _eq(wc, c)
                    # c free and s = ±√(1 - c²) (the level's polynomial s² + c² - 1): v free,
                    # unless another value is in terms of them
                    (_eq(ws, s) && _eq(wc, c)) || iszero(simplify(ws^2 + wc^2 - 1)) || return nothing
                    any(((k, w),) -> !_eq(k, s) && !_eq(k, c) && (has(w, s) || has(w, c)), d) && return nothing
                    push!(choices, Sym[v]); continue
                end
                rs = try _solve_generic(sin(A) ~ ws, v) catch err; err isa ArgumentError || rethrow(); return nothing end
                rs isa AbstractVector || return nothing
                push!(choices, Sym[r for r in rs if _same_value(subs(cos(A), v => r), wc)])
                continue
            end
            g, u = G[2], G[3]
            w = get(d, u, u)
            if _eq(w, u)
                push!(back, u => g); push!(choices, Sym[v]); continue
            end
            G[1] === :pow && iszero(w) && (good = false; break)
            rs = try _solve_generic(g ~ w, v) catch err; err isa ArgumentError || rethrow(); Sym[] end
            rs isa AbstractVector || (good = false; break)
            push!(choices, rs)
        end
        good || continue
        # every combination of the unknowns' values (a loop: splatting choices into
        # Iterators.product sent inference into a long recursion through _solve_generic)
        combos = [Sym[]]
        for c in choices
            combos = [vcat(p, Sym[r]) for p in combos for r in c]
        end
        for combo in combos
            push!(out, Dict{Sym,Sym}(v => (isempty(back) ? r : subs(r, back...)) for (v, r) in zip(vars, combo)))
        end
    end
    _uniquesols(out)
end


