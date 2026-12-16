# Partial fraction decomposition over the rationals.
#
# For n/d in lowest terms: a polynomial part and a proper remainder r (n = q*d + r);
# d = c * Π p_i^m_i by `factor`; then r/d = Σ A_i / p_i^m_i with
# A_i = (r/c) * (d/p_i^m_i)^(-1) mod p_i^m_i (extended Euclid over Q, the factors being
# coprime), and A_i expanded in powers of p_i splits A_i / p_i^m_i into
# Σ c_k / p_i^j with deg c_k < deg p_i.

"""
    apart(ex, x; gcd_method = :auto, extension = nothing)
    apart(ex; gcd_method = :auto, extension = nothing)

Partial fraction decomposition of a rational function of `x`: a polynomial plus terms `c(x)/p(x)^j`, `p` irreducible and
`deg c < deg p`. Coefficients may involve other symbols (and, as in
[`cancel`](@ref), function applications): the decomposition is then over the field
of rational functions in them, `ℚ(a, b, ...)`. With no `x`, `ex` must have one free
variable. Floating point coefficients are taken as the rationals they stand for, and
the result's numbers are floats again. `gcd_method` (`:auto`, `:dense` or `:zippel`; see [`gcd`](@ref)) chooses the gcd method in the
initial [`cancel`](@ref) and in factoring the denominator.

`extension` names numbers the denominator's factors may use, as for [`factor`](@ref):
`im`, a root of a rational number, or a tuple of them. The decomposition is then over
the rationals with those numbers added (and the other symbols, as without it). `im` is
used without asking when `ex` has it.

```julia
apart(1/(x^2 - 1))              # 1/(2*(x - 1)) - 1/(2*(x + 1))
apart((x^3 + 1)/(x^2 - 1))      # x + 1/(x - 1)
apart(1/((x - a)*(x - b)), x)   # 1/((a - b)*(x - a)) - 1/((a - b)*(x - b))
apart(1/(x^2 + 1); extension = im)             # im/(2*(x + im)) - im/(2*(x - im))
apart(1/((im*x + 1)*(x^2 + 1)))                # im/(4*(x + im)) - im/(4*(x - im)) - 1/(2*(x - im)^2)
apart(1/(x^2 - 2); extension = sqrt(Sym(2)))   # sqrt(2)/(4*(x - sqrt(2))) - sqrt(2)/(4*(x + sqrt(2)))
```
"""
function apart(ex::Sym, x::Sym; gcd_method::Symbol = :auto, extension = nothing)
    exts = _extension_list(extension)
    exts === nothing || return _with_widening(_apart_ext, ex, x, exts; gcd_method)
    # floating point coefficients: the decomposition for the rationals they stand for, its
    # numbers floats again (SymPy #24481)
    if !_isexactex(ex) && !_float_exponent(ex)
        X = _exactfloats(ex)
        _isexactex(X) && return _floatify(_monic_terms(_with_widening(_apart, X, x; gcd_method), x))
    end
    _with_widening(_apart, ex, x; gcd_method)
end
function _apart(ex::Sym, x::Sym; gcd_method::Symbol = :auto)
    _isnamed(x) || throw(ArgumentError("apart: $x is not a symbol"))
    n, d = numer_denom(_cancel(ex; gcd_method))
    atoms = Set{Sym}()
    (_poly_atoms!(atoms, n) && _poly_atoms!(atoms, d)) ||
        throw(ArgumentError("apart needs exact coefficients"))
    delete!(atoms, x)
    # roots of numbers that are related (12^(1/3) and 12^(2/3); √2, √3 and √6) are not
    # independent parameters: the field they generate is the extension
    exts = _related_radicals(atoms)
    exts === nothing || return _apart_ext(ex, x, exts; gcd_method)
    isempty(atoms) || return _apart_params(n, d, x, sort!(collect(atoms); lt = _lt), gcd_method)
    N, D = Poly{SymNumber}(n, [x]), Poly{SymNumber}(d, [x])
    q, r = divrem(N, D)
    result = Sym(q)
    iszero(r) && return result
    c, facs = _factor_poly(D)
    r = _scale(r, inv(c))
    D = _scale(D, inv(c))
    for (p, m) in facs
        P = p^m
        other = divexact(D, P)
        A = rem(r * _qinvmod(other, P), P)
        # A = Σ c_k p^k, so A / p^m = Σ c_k / p^(m - k)
        k = 0
        while !iszero(A)
            A, ck = divrem(A, p)
            iszero(ck) || (result += Sym(ck) / Sym(p)^(m - k))
            k += 1
        end
    end
    result
end

# The roots of rational numbers among `atoms`, as an extension for apart, when an algebraic
# relation may hold among them: two whose bases share a prime factor, or are both
# negative (i counts as a root of -1). Also i alone: as a parameter it hides common factors
# (1/((i x + 1)(x² + 1)) divided by zero). One generator for each base b, b^(1/q) with q the
# least common multiple of the exponents' denominators; nothing when the roots are
# unrelated, which apart then takes as independent parameters.
function _related_radicals(atoms)
    rads = [a for a in atoms if _is_radical_number(a) || a == IM]
    length(rads) == 1 && rads[1] == IM && return Any[IM]
    length(rads) < 2 && return nothing
    base(a) = a == IM ? SymNumber(-1) : a.args[1].num
    key(a) = (b = base(a); (abs(BigInt(_numerator(b))) * BigInt(_denominator(b)), b < 0))
    ks = map(key, rads)
    related = any(((ki, kj),) -> gcd(ki[1], kj[1]) > 1 || (ki[2] && kj[2]),
                  ((ks[i], ks[j]) for i in eachindex(ks) for j in i+1:lastindex(ks)))
    related || return nothing
    qs = Dict{SymNumber,BigInt}()
    for a in rads
        b, q = base(a), a == IM ? BigInt(2) : BigInt(_denominator(a.args[2].num))
        qs[b] = lcm(get(qs, b, BigInt(1)), q)
    end
    Any[Sym(b)^(Sym(1) / Sym(q)) for (b, q) in sort!(collect(qs); by = first)]
end

function apart(ex::Sym; gcd_method::Symbol = :auto, extension = nothing)
    vars = free_symbols(ex)
    length(vars) == 1 || throw(ArgumentError("apart: give the variable, e.g. apart(ex, x)"))
    apart(ex, only(vars); gcd_method, extension)
end
apart(ex::Number, x...; gcd_method::Symbol = :auto, extension = nothing) = Sym(ex)

# Over ℚ(params): D factored over ℤ in (x, params); by Gauss's lemma its factors
# involving x are its irreducible factors over ℚ(params)[x], the rest a unit there.
# The same steps as above, in Poly{RatFun}.
function _apart_params(n::Sym, d::Sym, x::Sym, params::Vector{Sym}, gcd_method::Symbol = :auto)::Sym
    gs = [x; params]
    N, D = Poly{SymNumber}(n, gs), Poly{SymNumber}(d, gs)
    c, facs = _factor_poly(D; gcd_method)
    unit = Poly{SymNumber}(Sym(c), gs)
    xfacs = Pair{Poly{SymNumber},Int}[]
    for (p, m) in facs
        degree(p, x) > 0 ? push!(xfacs, p => m) : (unit *= p^m)
    end
    u = _to_ratfun_poly(unit, 1).coefs[1]                    # a constant in x
    Nx = _scale(_to_ratfun_poly(N, 1), inv(u))
    Dx = _to_ratfun_poly(foldl((r, pm) -> r * pm.first^pm.second, xfacs; init = one(N)), 1)
    q, r = divrem(Nx, Dx)
    result = Sym(q)
    iszero(r) && return result
    for (p, m) in xfacs
        px = _to_ratfun_poly(p, 1)
        P = px^m
        A = rem(r * _qinvmod(divexact(Dx, P), P), P)
        k = 0
        while !iszero(A)
            A, ck = divrem(A, px)
            iszero(ck) || (result += _over_common_den(ck) / Sym(p)^(m - k))
            k += 1
        end
    end
    result
end

# c(x) with coefficients in ℚ(params) as (polynomial)/(factored common denominator)
function _over_common_den(c::Poly{RatFun})
    L = foldl((l, r) -> _lcm_poly(l, r.den), c.coefs; init = one(c.coefs[1].den))
    num = _add_many(mul(Sym(r.num * divexact(L, _unify(r.den, L)[1])), _monomial(c, m))
                    for (m, r) in zip(c.monos, c.coefs))
    L.monos[1] == 0 ? num / Sym(L) : factor(num) / factor(Sym(L))
end

# a^(-1) mod m in K[x] (K = ℚ or ℚ(params)), for coprime univariate a and m
function _qinvmod(a::Poly{C}, m::Poly{C}) where {C}
    r0, r1 = m, rem(a, m)
    t0, t1 = zero(a), one(a)
    while !iszero(r1)
        q, r = divrem(r0, r1)
        r0, r1 = r1, r
        t0, t1 = t1, t0 - q * t1
    end
    r0.monos[1] == 0 || throw(ArgumentError("not coprime"))
    _scale(t0, inv(r0.coefs[1]))          # r0 is a nonzero constant
end

# each term c(x)/p(x)^j with p monic (for floats: 1.0x + 2.0 rather than 2.8e14x + …)
function _monic_terms(e::Sym, x::Sym)
    ts = e.kind == ADD ? [Sym(c) * a for (c, a) in zip(e.coefs, e.args)] : [e]
    e.kind == ADD && !iszero(e.num) && push!(ts, Sym(e.num))
    _add_many(map(ts) do t
        n, d = numer_denom(t)
        has(d, x) || return t
        f = d.kind == POW ? d.args[1] : d
        j = d.kind == POW ? d.args[2] : ONE
        P = try Poly{Sym}(expand(f), [x]) catch; return t end
        lc = coeff(expand(f), x, degree(P, x))
        (lc.kind == NUMBER && !isone(lc.num)) || return t
        expand(n / lc^j) / expand(f / lc)^j
    end)
end
