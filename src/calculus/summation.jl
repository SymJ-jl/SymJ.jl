# Summation: SymJ.summation(f, (k, a, b)), the sum of f over the integers k = a, ..., b
# (b may be Inf).
#
# A chain of methods, as in SymPy:
#   - linearity: sums split, factors free of k taken out; a term free of k is f*(b - a + 1);
#   - numeric bounds with a short range: the terms added exactly;
#   - an antidifference F (F(k+1) - F(k) = f(k)), the sum F(b+1) - F(a):
#       polynomials in k by Bernoulli polynomials, B_{p+1}(k)/(p+1) for k^p;
#       hypergeometric terms (f(k+1)/f(k) rational in k: polynomials, r^k, factorials,
#       binomials, gamma) by Gosper's algorithm, which finds one or proves there is none;
#   - rational functions without one: partial fractions, Σ 1/(k+α)^m as generalized
#     harmonic numbers for integer shifts, polygamma functions otherwise, zeta values
#     for infinite sums;
#   - harmonic numbers (generalized too) times a term with an antidifference: by
#     parts; times 1/(k + α)^m of their own order: (H(q, m)^2 + H(q, 2m))/2;
#   - an infinite sum is the limit of the antidifference (`limit`, so convergence and
#     the cases of a parameter come from it);
#   - otherwise the sum is left unevaluated, as Sum(f, k, a, b).

"""
    SymJ.summation(f, (k, a, b); assume = nothing)

The sum of `f` over the integers `k = a, a+1, ..., b`, in closed form where one is found.
`b` may be `Inf` (an infinite series, whose value is found as a limit, so it may be
`Inf`, or by cases of a parameter); `a` and `b` may be expressions. Assumptions about the
other symbols are given with `assume`, as for [`limit`](@ref). When `b - a` is a
number that is not an integer, the terms are `k = a, a+1, …` up to `b`
(`summation(k, (k, 1, 3//2))` is 1).

Polynomials in `k` are summed by Faulhaber's formula, hypergeometric terms (polynomials
times `r^k`, factorials, binomials, rational functions that telescope) by Gosper's
algorithm, and other rational functions through partial fractions, as harmonic numbers
(generalized, `SymJ.harmonic(n, m)`) and polygamma functions (exact zeta values for even
powers). Harmonic numbers times a term with an antidifference are summed by parts. A
sum with no closed form is returned unevaluated, `Sum(f, k, a, b)`. Not exported.

```julia
SymJ.summation(k^2, (k, 1, n))            # n^3/3 + n^2/2 + n/6
SymJ.summation(r^k, (k, 0, n))            # (r^(n + 1) - 1)/(r - 1)
SymJ.summation(1/(k*(k + 1)), (k, 1, Inf))  # 1
SymJ.summation(1/k^2, (k, 1, Inf))        # π^2/6
```
"""
function summation(f, range::Tuple; assume = nothing)
    length(range) == 3 || throw(ArgumentError("summation: the range is (k, a, b), not $range"))
    _summation_kab(f, range...; assume)
end

# the sum of f for k = a, …, b (summation(f, (k, a, b)) unpacked)
function _summation_kab(f, k::Sym, a, b; assume = nothing, _regroup::Bool = true)
    _isnamed(k) || throw(ArgumentError("summation: $k is not a symbol"))
    f = Sym(f)
    # equalities among the assumptions substituted first (a ~ 1: Σ aⁿ is the number of
    # terms, not (a^L - 1)/(a - 1), 0/0 there; SymPy #11823)
    A_ = _assumptions(assume)
    if A_ !== nothing && !isempty(A_.subst) && !haskey(A_.subst, k)
        sb = collect(A_.subst)
        f = subs(f, sb...)
        a isa Sym && (a = subs(a, sb...))
        b isa Sym && (b = subs(b, sb...))
    end
    # ratios of factorials and gammas in k reduced first (factorial(k + 1/2)/factorial(k -
    # 1/2) is k + 1/2; the sum was left unevaluated; SymPy #11437)
    if _regroup && _has_fn(f, (:factorial, :gamma))
        g = try simplify_gamma(f) catch err; err isa ArgumentError || rethrow(); f end
        # (not when the reduction makes a pole where the term is defined at the first
        # integers of the range: 2k/(2k)! is 1/(2k - 1)!, undefined at k = 0, where the term
        # is 0; summing it from 0 overflowed the stack; SymPy #4171)
        _nodes(g) < _nodes(f) && !_new_pole_at_start(f, g, k, a, b) && (f = g)
    end
    # a Sym infinity is a bound as Inf is (it was taken as a number: digamma(∞ ± i))
    a isa Sym && _isinfpt(a) && (a = Float64(a.num))
    b isa Sym && _isinfpt(b) && (b = Float64(b.num))
    infb = b isa Real && isinf(b)
    infb && b < 0 && throw(ArgumentError("summation: the upper bound is -Inf"))
    if a isa Real && isinf(a)
        a > 0 && throw(ArgumentError("summation: the lower bound is Inf"))
        # from -∞: k ↦ -k, Σ_{k=-∞}^{b} f(k) = Σ_{k=-b}^{∞} f(-k); over all integers, split
        # at 0 (SymPy #27824, #27893, #27256)
        g = subs(f, k => -k)
        infb || return _summation_kab(g, k, -Sym(b), Inf; assume)
        return _sum_parts(_summation_kab(g, k, 1, Inf; assume), _summation_kab(f, k, 0, Inf; assume))
    end
    a, bs = Sym(a), infb ? nothing : Sym(b)
    # Σ_{k≥a} 1/k^p for a symbolic p: ζ(p) less the first terms where Re p > 1, divergent
    # where Re p ≤ 1 (SymPy #12994)
    if infb && f.kind == POW && _eq(f.args[1], k) && _hassymbol(f.args[2]) && !has(f.args[2], k) &&
       a.kind == NUMBER && isexact(a.num) && _isint(a.num) && a.num >= N1 && a.num <= SymNumber(50)
        p = -f.args[2]
        A0 = something(_assumptions(assume), Assumptions())
        head = _add_many(Sym(j)^(-p) for j in 1:(_toint(a.num) - 1))
        r = _by_cases(A0) do B
            _decide(Relation(:gt, _refine(real(p), B), ONE), B) ? apply_function(:zeta, Sym[p]) - head : Sym(Inf)
        end
        return r
    end
    # pieces, abs and signs of the summand settled on the range a ≤ k ≤ b, k an integer
    # (k ≤ n holds for every term, |x + 9| = x + 9 from 7 on; SymPy #19687)
    # 0^k from k = 0: that term (0^0 = 1) apart, the rest from 1
    # (an exponent c k, c > 0: 0^(n - k) has its special term elsewhere)
    zk(u) = u.kind == POW && u.args[1].kind == NUMBER && iszero(u.args[1].num) && has(u.args[2], k) &&
        iszero(subs(u.args[2], k => ZERO)) && (ck = diff(u.args[2], k); ck.kind == NUMBER && ck.num > N0)
    if a.kind == NUMBER && iszero(a.num) && _has_node(f, zk)
        return _sum_parts(_summation_kab(f, k, 1, b; assume), subs(f, k => ZERO))
    end
    # (and 0^k, 0 for k ≥ 1: Σ_{n≥1} 0^n is 0; SymPy #8414)
    if _has_fn(f, (:piecewise, :abs, :sign, :heaviside, :max, :min)) ||
       _has_node(f, u -> u.kind == POW && u.args[1].kind == NUMBER && iszero(u.args[1].num))
        A0 = _assumptions(assume)
        A0 === nothing && (A0 = Assumptions())
        facts = Any[k ∈ ℤ, Relation(:ge, k, a)]
        bs === nothing || push!(facts, Relation(:le, k, bs))
        B = try _with_fact(A0, FactAnd(facts)) catch err; err isa ArgumentError || rethrow(); nothing end
        if B !== nothing && B !== A0
            g = try _refine(f, B) catch err; err isa ArgumentError || rethrow(); f end
            f = g
        end
    end
    # k = a, a + 1, … while k ≤ b: a bound b - a that is a non-integer number is
    # a + floor(b - a) (Σ_{k=1}^{3/2} k = 1, not the closed form's 15/8; SymPy #19745)
    if bs !== nothing
        d = expand(bs - a)
        d.kind == NUMBER && isexact(d.num) && !_isint(d.num) && (bs = a + floor(d))
    end
    # a piece at a point k = c: the rest summed, and the point's difference added when c
    # is in the range (piecewise(i = 0 => 1, true => 0) from 0 to n is 1; SymPy #18388)
    pt = _point_piece(f, k)
    if pt !== nothing
        c, v1, rest = pt
        lo = expand(c - a); hi = bs === nothing ? ONE : expand(bs - c)
        # (c at an end of the range is a term whenever the range is not empty, as the rest
        # of the sum takes it to be)
        inside = iszero(lo) || (bs !== nothing && iszero(hi)) ||
                 ((lo.kind == NUMBER && lo.num > N0) && (bs === nothing || (hi.kind == NUMBER && hi.num > N0)))
        outside = (lo.kind == NUMBER && lo.num < N0) || (bs !== nothing && hi.kind == NUMBER && hi.num < N0)
        # a symbolic point: inside when the assumptions put it on the range's integers
        if !inside && !outside && _hassymbol(lo)
            A = _assumptions(assume)
            if A !== nothing && _isinteger(lo, A) === true && _holds(Relation(:ge, lo, ZERO), A) === true &&
               (bs === nothing || _holds(Relation(:ge, hi, ZERO), A) === true)
                inside = true
            end
        end
        if inside || outside
            r = _summation(rest, k, a, bs, assume)
            return inside ? _sum_parts(r, v1 - subs(rest, k => c)) : r
        end
    end
    # a term undefined at the first integers of the range: no sum (Σ_{x≥0} (3 - 1/√x) was
    # ∞, its x = 0 term a pole; SymPy #14410), as a direct sum of the terms would say
    if a.kind == NUMBER && _isint(a.num) && has(f, k)
        j0 = _toint(a.num)
        j1 = bs !== nothing && bs.kind == NUMBER && _isint(bs.num) ? min(_toint(bs.num), j0 + 10) : j0 + 10
        for j in j0:j1
            try
                subs(f, k => Sym(j))
            catch err
                _isdivzero(err) || rethrow()
                throw(DivisionByZero("summation: the term at $k = $j is undefined"))
            end
        end
    end
    # binomial(n, k) with n a nonnegative integer vanishes past k = n: an infinite range
    # ends there (Σ_{k≥0} (-1)^k binomial(2n, k)² with n ∈ ℤ, n ≥ 0; SymPy #6347)
    if bs === nothing
        top = _binomial_top(f, k, _assumptions(assume))
        top === nothing || return _summation_kab(f, k, a, top; assume)
    end
    r = _summation(f, k, a, bs, assume)
    # a product with a sum left unevaluated: its expansion's terms (x^i (y^(i+1) - 1);
    # SymPy #5953)
    if r isa Sym && _hasfn(r, :Sum) && f.kind == MUL && any(b -> b.kind == ADD, f.args)
        g = expand(f)
        if g.kind == ADD
            # (its terms as they are: reducing the factorials regrouped them into f, and the
            # retry ran again, without end; SymPy #4171)
            r2 = try _summation_kab(g, k, a, bs === nothing ? Inf : bs; assume, _regroup = false) catch err; err isa ArgumentError || rethrow(); nothing end
            r2 isa Sym && !_hasfn(r2, :Sum) && return r2
            # term by term through summation itself, whose first-term and factorial steps
            # the inner sums skip (Σ 2k/(2k)! = sinh 1 from 1; Σ (2k + 1)/(2k)! = e)
            if r2 isa Sym && _hasfn(r2, :Sum)
                ts = [Sym(c) * t for (c, t) in zip(g.coefs, g.args)]
                iszero(g.num) || push!(ts, Sym(g.num))
                aa, bb = a, bs === nothing ? Inf : bs
                ps = [try _summation_kab(t, k, aa, bb; assume) catch err; err isa ArgumentError || rethrow(); nothing end for t in ts]
                all(p -> p isa Sym && !_hasfn(p, :Sum) && !(p.kind == NUMBER && !isfinite(Float64(p.num))), ps) &&
                    return simplify(_add_many(ps); assume)
            end
        end
    end
    # left unevaluated from an integer whose term is 0: from the next one (n 2^n/n! at n =
    # 0; Σ_{n≥1} is 2e², from 0 unevaluated; SymPy #8254)
    if r isa Sym && _hasfn(r, :Sum) && a.kind == NUMBER && _isint(a.num) && has(f, k)
        z = try subs(f, k => a) catch err; (_isdivzero(err) || err isa ArgumentError) || rethrow(); nothing end
        if z !== nothing && iszero(z)
            r1 = try _summation(f, k, a + 1, bs, assume) catch err; err isa ArgumentError || rethrow(); nothing end
            r1 isa Sym && !_hasfn(r1, :Sum) && return r1
        end
    end
    # NaN over an infinite range, ∞ - ∞ of divergent parts: divergence by the summand's
    # behaviour at ∞ (Σ n²/(n + 1)² was NaN; SymPy #8251)
    if bs === nothing && r isa Sym && r.kind == NUMBER && isfloat(r.num) && isnan(Float64(r.num))
        d = _divergence_at_infinity(f, k, assume)
        d === nothing || return d
    end
    # an infinite series from a small positive integer left unevaluated: from 0, less the
    # first terms (Σ_{k≥1} 2^k/k! = e² - 1; SymPy #20464)
    if bs === nothing && r isa Sym && _hasfn(r, :Sum) && a.kind == NUMBER && _isint(a.num) && N1 <= a.num <= SymNumber(20)
        # (a summand undefined at 0, 1/k: no retry, not a DivisionByZero; SymPy #14909)
        r0 = try _summation(f, k, ZERO, nothing, assume) catch err; (err isa ArgumentError || _isdivzero(err)) || rethrow(); nothing end
        if r0 isa Sym && !_hasfn(r0, :Sum)
            h0 = try _direct_sum(f, k, 0, _toint(a.num) - 1) catch err; _isdivzero(err) || rethrow(); nothing end
            h0 isa Sym && return simplify(r0 - h0)
        end
    end
    r
end

# g undefined (a pole) at one of the first integers k = a, …, a + 10 of the range where f
# is defined
function _new_pole_at_start(f::Sym, g::Sym, k::Sym, a, b)
    as = Sym(a)
    (as.kind == NUMBER && isexact(as.num) && _isint(as.num)) || return false
    j0 = _toint(as.num)
    j1 = j0 + 10
    bs = b isa Real && isinf(b) ? nothing : Sym(b)
    bs !== nothing && bs.kind == NUMBER && isfinite(N(bs)) && (j1 = min(j1, floor(Int, N(bs))))
    defined(h, j) = try subs(h, k => Sym(j)); true catch err; _isdivzero(err) || rethrow(); false end
    any(j -> !defined(g, j) && defined(f, j), j0:j1)
end

const _DIRECT_TERMS = 1000

# Σ_{k≥a} sin(kθ)/k = (π - θ)/2 and Σ cos(kθ)/k = -log(2 sin(θ/2)) for 0 < θ < 2π (θ free
# of k, its range decided), less the terms below a (a ≥ 1 a small integer); at θ = 0 the
# sine series is 0 and the cosine one diverges. nothing for other summands.
function _trig_over_k_series(f::Sym, k::Sym, a::Sym, assume)
    (a.kind == NUMBER && isexact(a.num) && _isint(a.num) && N1 <= a.num <= SymNumber(50)) || return nothing
    (f.kind == MUL && length(f.args) == 2) || return nothing
    i = findfirst(j -> _eq(f.args[j], k) && f.exps[j] == -ONE, 1:2)
    i === nothing && return nothing
    t = f.args[3 - i]
    (t.kind == FN && t.name in (:sin, :cos) && length(t.args) == 1 && isone(f.exps[3 - i])) || return nothing
    θ = diff(t.args[1], k)
    (has(θ, k) || !iszero(expand(t.args[1] - θ * k))) && return nothing
    A0 = something(_assumptions(assume), Assumptions())
    c = Sym(f.num)
    head = _add_many(subs(f, k => Sym(j)) for j in 1:(_toint(a.num) - 1))
    r = _by_cases(A0) do B
        _isreal(θ, B) === true || (_hassymbol(θ) ? (_decide(Membership(θ, NumberSet(_RR), false), B) || return nothing) : return nothing)
        if _decide(Relation(:gt, θ, ZERO), B) && _decide(Relation(:lt, θ, 2PI), B)
            return c * (t.name === :sin ? (PI - θ) / 2 : -log(2sin(θ / 2))) - head
        end
        nothing
    end
    r isa Cases && any(p -> p.second === nothing, r) && return nothing
    r
end

# Σ_{k=a}^{b} of sin(ck + d) or cos(ck + d), c and d free of k: with N = b - a + 1 terms,
# sin(cN/2) sin(c(a + b)/2 + d)/sin(c/2) (cos likewise), where sin(c/2) ≠ 0; N times the
# first term where it vanishes (c a multiple of 2π: every term the same). nothing for
# other summands.
function _trig_arith_sum(f::Sym, k::Sym, a::Sym, b::Sym, assume)
    (f.kind == FN && f.name in (:sin, :cos) && length(f.args) == 1) || return nothing
    θ = expand(f.args[1])
    c = diff(θ, k)
    (has(c, k) || iszero(c)) && return nothing
    d = expand(θ - c * k)
    has(d, k) && return nothing
    N = b - a + 1
    mid = c * (a + b) / 2 + d
    g = apply_function(f.name, Sym[mid])
    A0 = something(_assumptions(assume), Assumptions())
    _by_cases(A0) do B
        _decide(Relation(:ne, sin(c / 2), ZERO), B) ? sin(c * N / 2) * g / sin(c / 2) : N * subs(f, k => a)
    end
end

# u + v for sums that may be Cases
_sum_parts(u, v) = (u isa Cases || v isa Cases) ? _sum_cases(Any[u, v]) : u + v

# b === nothing: an infinite sum
function _summation(f::Sym, k::Sym, a::Sym, b, assume)
    iszero(f) && return ZERO
    # a summand 0 by identities (sin² + cos² - 1; SymPy #22260)
    _has_fn(f, _CIRCFNS) && iszero(simplify_trig(f)) && return ZERO
    # 0^(c - k): its ratio has 0 in the denominator; summed in the other direction,
    # k => a + b - k, it is 0^(k + ...) (SymPy #23952)
    b === nothing || !_zero_pow_down(f, k) || return _summation(subs(f, k => a + b - k), k, a, b, assume)
    # numeric bounds, few terms: add them
    if b !== nothing && a.kind == NUMBER && b.kind == NUMBER && _isint(a.num) && _isint(b.num) &&
       abs(_toint(b.num) - _toint(a.num)) <= _DIRECT_TERMS
        return _direct_sum(f, k, _toint(a.num), _toint(b.num))
    end
    # a polynomial in k as a whole (Σ(2k + 1) is (n + 1)^2, not n(n + 1) + n + 1)
    P = try Poly{Sym}(expand(f), [k]) catch; nothing end
    P === nothing || return _from_antidifference(_poly_antidifference(P, k), k, a, b, assume)
    # Σ_{k≥a} k^s r^k: the polylogarithm Li_{-s}(r) less the first terms (SymPy #6396)
    b === nothing && (r = _polylog_sum(f, k, a, assume)) !== nothing && return r
    # the binomial theorem, and series with known sums
    r = _known_sum(f, k, a, b, assume)
    r === nothing || return r
    # Σ_{k=a}^{b} sin(ck + d), cos(ck + d) (SymPy #12107)
    b === nothing || (r = _trig_arith_sum(f, k, a, b, assume)) === nothing || return r
    # Σ_{k≥1} sin(kθ)/k, cos(kθ)/k: Fourier series (SymPy #11700)
    b === nothing && (r = _trig_over_k_series(f, k, a, assume)) !== nothing && return r
    # linearity
    if f.kind == ADD
        # telescoping first, a finite range: Σ (g(k + j) - g(k)) by its ends (Σ log(m + 1) -
        # log(m) is log(n + 1), not two unevaluated sums; SymPy #14195)
        if b !== nothing
            r = _telescope(f, k, a, b)
            r === nothing || return r
        end
        terms = [Sym(c) * t for (c, t) in zip(f.coefs, f.args)]
        iszero(f.num) || push!(terms, Sym(f.num))
        parts = [_summation(t, k, a, b, assume) for t in terms]
        # divergent parts (Σ 1/(k+1) - Σ 1/(k+2) is ∞ - ∞): the summand as a whole, which
        # telescopes (SymPy #23119)
        if any(p -> p isa Sym && p.kind == NUMBER && !isfinite(Float64(p.num)), parts)
            g = cancel(f)
            F = _antidifference(g, k)
            F === nothing || return _from_antidifference(F, k, a, b, assume)
            r = _rational_sum(g, k, a, b)
            (r === nothing || (r isa Sym && r.kind == NUMBER && isnan(Float64(r.num)))) || return r
            # an infinite part beside others is no value of the whole: Σ (1 - cos(1/k))
            # converges though Σ 1 does not (SymPy #21434, #21315, #21151). The whole
            # summand: a known sum of logarithms, else divergence by its behaviour at ∞,
            # else unevaluated
            if b === nothing
                r = _log_gamma_sum(f, k, a)
                r === nothing || return r
                r = _divergence_at_infinity(f, k, assume)
                r === nothing || return r
                return _summation_unevaluated(f, k, a, b)
            end
        end
        any(p -> p isa Cases, parts) && return _sum_cases(parts)
        # (harmonic numbers of shifted arguments combined: H(n) - H(n + 1) is -1/(n + 1))
        r = _add_many(parts)
        return _count_fn(r, :harmonic) >= 2 ? _harmonic_combine(r) : r
    end
    c, t = _split_kfree(f, k)
    if !isone(c)
        s = _summation(t, k, a, b, assume)
        return s isa Cases ? _map_cases(v -> c * v, s) : c * s
    end
    if !has(f, k)                                    # a constant: (b - a + 1) copies
        b === nothing || return expand(f * (b - a + 1))
        return _summation_unevaluated(f, k, a, b)
    end
    r = _harmonic_sum(f, k, a, b, assume)
    r === nothing || return r
    F = _antidifference(f, k)
    F === nothing || return _from_antidifference(F, k, a, b, assume)
    if b !== nothing                                 # a definite sum: Zeilberger
        # (a pole or an unsolvable step along the way leaves the other methods to try)
        z = try _zeilberger_sum(f, k, a, b) catch err; err isa InterruptException && rethrow(); nothing end
        z === nothing || return z
    end
    r = _rational_sum(f, k, a, b)
    r === nothing || return r
    # (-1)^k R(k) to ∞ with R rational, a an integer: consecutive terms paired,
    # (-1)^a Σ_j (R(a + 2j) - R(a + 2j + 1)), a rational sum (Σ (-1)^k/(k² + 1); SymPy #21148)
    if b === nothing && a.kind == NUMBER && _isint(a.num)
        R = _alternating_part(f, k)
        # (only when R → 0: pairing the terms of a divergent series, Σ (-1)^k (1 + 1/k),
        # gave a finite value; when R does not tend to 0, neither do the terms, and the
        # series diverges; SymPy #17942)
        if R !== nothing
            nR, dR = numer_denom(cancel(R))
            dg(p) = has(p, k) ? (try degree(Poly{Sym}(expand(p), [k]), k) catch; -1 end) : 0
            dn, dd = dg(nR), dg(dR)
            if dn < 0 || dd < 0
                R = nothing
            elseif dn >= dd && !_hassymbol(subs(nR, k => ONE)) && !_hassymbol(subs(dR, k => ONE))
                throw(ArgumentError("summation: the series diverges"))
            elseif dn >= dd
                R = nothing
            end
        end
        if R !== nothing
            j = Sym(Symbol("_alt_j"))
            g = cancel(subs(R, k => a + 2j) - subs(R, k => a + 2j + 1))
            r = try _summation(g, j, ZERO, nothing, assume) catch err; err isa InterruptException && rethrow(); nothing end
            if r isa Sym && !_hasfn(r, :Sum)
                return simplify((iseven(_toint(a.num)) ? ONE : MINUS_ONE) * r)
            end
        end
    end
    # sines and cosines in k through exponentials, geometric in k: Σ_{i=1}^{v} cos(2πi/v)
    # = 0 as Σ exp(2πi i/v) is (SymPy #23576)
    if _has_fn(f, (:sin, :cos))
        g = try expand(rewrite(f, exp)) catch err; err isa InterruptException && rethrow(); nothing end
        if g isa Sym && !_has_fn(g, (:sin, :cos))
            r = _summation(g, k, a, b, assume)
            # (a closed form with im for a real summand only if im leaves it again)
            if r isa Sym && !_hasfn(r, :Sum) && (has(f, IM) || !has(r, IM) || !has(simplify(r; assume), IM))
                r = simplify(r; assume)
                return _has_fn(r, (:exp,)) && (t = simplify(rewrite(r, cos); assume); _nodes(t) <= _nodes(r)) ? t : r
            end
        end
    end
    # no closed form: a series whose terms do not tend to 0, or behave as c/k, diverges
    # (Σ √k, Σ 1/√k, Σ 1/log(log k) are ∞; SymPy #14579, #14112, #14111)
    if b === nothing
        d = _divergence_at_infinity(f, k, assume)
        d === nothing || return d
    end
    _summation_unevaluated(f, k, a, b)
end

function _zero_pow_down(f::Sym, k::Sym)
    found = Ref(false)
    _replace_walk(f) do e
        if e.kind == POW && iszero(e.args[1]) && has(e.args[2], k)
            c = try coeff(expand(e.args[2]), k, 1) catch; ZERO end
            c.kind == NUMBER && c.num < N0 && (found[] = true)
        end
        nothing
    end
    found[]
end

# Σ_{k≥a} c k^s r^k, s and r free of k, |r| < 1, a a positive integer ≤ 50: Li_{-s}(r) less
# the terms below a; for an integer s ≥ 0 Li_{-s}(r) = (r d/dr)^s r/(1 - r). Else nothing.
function _polylog_sum(f::Sym, k::Sym, a::Sym, assume)
    (a.kind == NUMBER && isexact(a.num) && _isint(a.num) && N1 <= a.num <= SymNumber(50)) || return nothing
    fs = f.kind == MUL ? collect(zip(f.args, f.exps)) : f.kind == POW ? [(f.args[1], f.args[2])] : return nothing
    c = f.kind == MUL ? Sym(f.num) : ONE
    sexp, r = nothing, nothing
    for (b, e) in fs
        if !has(b, k) && !has(e, k)
            c *= b^e
        elseif _eq(b, k) && !has(e, k) && sexp === nothing
            sexp = e
        elseif !has(b, k) && r === nothing && (q = expand(e / k); !has(q, k))
            r = b^q
        else
            return nothing
        end
    end
    (sexp === nothing || r === nothing) && return nothing
    # (a negative integer s, Σ rᵏ/k = -log(1 - r): the other rules give the closed form)
    sexp.kind == NUMBER && isexact(sexp.num) && _isint(sexp.num) && sexp.num < N0 && return nothing
    # |r| < 1: numerically for a constant, else by the assumptions
    if _hassymbol(r)
        A = something(_assumptions(assume), Assumptions())
        _holds(Relation(:lt, abs(r), ONE), A) === true || return nothing
    else
        v = try N(abs(r)) catch; return nothing end
        (v isa Real && v < 1) || return nothing
    end
    L = if sexp.kind == NUMBER && isexact(sexp.num) && _isint(sexp.num) && sexp.num >= N0
        w = Sym(:_w)
        g = w / (1 - w)
        for _ in 1:_toint(sexp.num)
            g = cancel(w * diff(g, w))
        end
        subs(g, w => r)
    else
        apply_function(:li, Sym[-sexp, r])
    end
    head = _add_many(Sym[Sym(j)^sexp * r^j for j in 1:(_toint(a.num) - 1)])
    v = c * (L - head)
    w = try simplify(v) catch err; err isa InterruptException && rethrow(); v end
    _nodes(w) < _nodes(v) ? w : v
end

# m for a factor binomial(m, k)^p of f (p a positive integer, m free of k) with m a
# nonnegative integer (a number, or under the assumptions); else nothing
function _binomial_top(f::Sym, k::Sym, A)
    fs = f.kind == MUL ? collect(zip(f.args, f.exps)) : f.kind == POW ? [(f.args[1], f.args[2])] : [(f, ONE)]
    for (b, p) in fs
        (b.kind == FN && b.name === :binomial && length(b.args) == 2 && _eq(b.args[2], k) && !has(b.args[1], k)) || continue
        (p.kind == NUMBER && _isint(p.num) && p.num > N0) || continue
        m = b.args[1]
        m.kind == NUMBER && isexact(m.num) && _isint(m.num) && m.num >= N0 && return m
        B = something(A, Assumptions())
        _isinteger(m, B) === true && _holds(Relation(:ge, m, ZERO), B) === true && return m
    end
    nothing
end

_summation_unevaluated(f, k, a, b) = apply_function(:Sum, Sym[f, k, a, b === nothing ? Sym(Inf) : b])

# an unevaluated sum whose bounds become numbers (by substitution) is added up
register_function!(:Sum; eval = args -> begin
    length(args) == 4 || return nothing
    f, k, a, b = args
    (a.kind == NUMBER && b.kind == NUMBER && _isint(a.num) && _isint(b.num) &&
     abs(_toint(b.num) - _toint(a.num)) <= _DIRECT_TERMS) || return nothing
    _direct_sum(f, k, _toint(a.num), _toint(b.num))
end)

# Σ_{k=a}^{b} f term by term. Reversed bounds follow Karr's convention, as the closed
# forms do (F(b+1) - F(a) for an antidifference F): Σ_{k=a}^{b} = -Σ_{k=b+1}^{a-1}, so
# Σ_{k=a}^{a-1} = 0 and Σ_{k=5}^{1} k = -(2 + 3 + 4) (before, 0, while the closed form
# gave -n(n-1)/2 for Σ_{k=n}^{0} k)
function _direct_sum(f::Sym, k::Sym, a, b)
    b >= a - 1 && return _add_many(subs(f, k => Sym(i)) for i in a:b)
    -_add_many(subs(f, k => Sym(i)) for i in (b + 1):(a - 1))
end

# f = c * t with c free of k
function _split_kfree(f::Sym, k::Sym)
    f.kind == MUL || return (ONE, f)
    c, t = Sym(f.num), ONE
    for (base, p) in zip(f.args, f.exps)
        u = base^p
        has(u, k) ? (t *= u) : (c *= u)
    end
    c, t
end

# F(b+1) - F(a), or the limit of F at infinity minus F(a)
function _from_antidifference(F::Sym, k::Sym, a::Sym, b, assume)
    Fa = subs(F, k => a)
    b === nothing || return _present(subs(F, k => b + 1) - Fa)
    L = limit(F, k => Inf; assume)
    L isa Cases && return _map_cases(v -> v isa Sym && !_infinite(v) ? simplify(v - Fa) : v, L)
    _infinite(L) ? L : simplify(L - Fa)
end
_infinite(v) = v isa Sym && v.kind == NUMBER && isfloat(v.num) && isinf(Float64(v.num))

# a closed form, factored when that is smaller (n(n + 1)(2n + 1)/6)
function _present(e::Sym)::Sym
    s = simplify(e)
    f = try factor(expand(s)) catch; s end
    _nodes(f) <= _nodes(s) ? f : s
end

## known sums: geometric series, the binomial theorem, hypergeometric series

function _known_sum(f::Sym, k::Sym, a::Sym, b, assume)
    if b === nothing
        # p(k) r^k: converges exactly when |r| < 1, to -F(a) (the antidifference q(k) r^k
        # tends to 0); c r^k: c r^a/(1 - r)
        pg = _poly_geometric(f, k)
        if pg !== nothing
            p, r = pg
            v = has(p, k) ? (F = _gosper(f, k); F === nothing ? nothing : -subs(F, k => a)) : p * r^a / (1 - r)
            v === nothing || return _geometric_infinite(v, p, r, assume)
        end
    end
    if b !== nothing && a.kind == NUMBER && _isint(a.num) && 0 <= _toint(a.num) <= 10
        bt = _binomial_theorem(f, k, b)               # from 0, less the first terms
        bt === nothing || return iszero(a) ? bt :
            expand(bt - _add_many(subs(f, k => Sym(j)) for j in 0:(_toint(a.num) - 1)))
    end
    b === nothing && return _hypergeometric_series(f, k, a, assume)
    nothing
end

# f = p(k) r^k with p a polynomial and r free of k: (p, r), or nothing
function _poly_geometric(f::Sym, k::Sym)
    has(f, k) || return nothing
    ρ = cancel(subs(f, k => k + 1) / f)
    n, d = numer_denom(ρ)
    (_ispolyin(n, [k]) && _ispolyin(d, [k])) || return nothing
    dn, dd = _xdeg(n, k), _xdeg(d, k)
    dn == dd || return nothing
    r = cancel(_coef(n, k, dn) / _coef(d, k, dd))
    (has(r, k) || iszero(r)) && return nothing
    # a constant ratio: f = f(0) r^k for integer k ((-1)^k x^k is (-x)^k, x^(2k) is
    # (x^2)^k, though f/r^k may not cancel to a constant)
    if !has(ρ, k)
        p = try subs(f, k => ZERO) catch; nothing end
        p === nothing || has(p, k) || return (p, r)
    end
    p = cancel(f / r^k)
    if (has(r, k) || !_ispolyin(p, [k]) || !_ispolyin(numer_denom(p)[2], [k]) || has(numer_denom(p)[2], k))
        # f / r^k may not cancel ((-1)^(n-k) k / (-1)^k is (-1)^n k for integer k): p from
        # its values p(j) = f(j)/r^j at integers, checked at three more
        p = _interpolated_poly(f, r, k, dn + 2)
        p === nothing && return nothing
    end
    (p, r)
end

# b^(e + c) as b^e b^c for a nonzero number b and an integer c, so that the values agree
# ((-1)^(n - 4) is (-1)^n)
_int_offset_powers(v::Sym) = _replace_walk(v) do t
    (t.kind == POW && t.args[1].kind == NUMBER && !iszero(t.args[1]) && t.args[2].kind == ADD) || return nothing
    c = t.args[2].num
    (isexact(c) && _isint(c) && !iszero(c)) || return nothing
    pow(t.args[1], t.args[2] - Sym(c)) * pow(t.args[1], Sym(c))
end

# the polynomial p of degree at most m with p(j) = f(j)/r^j at j = 0, …, m, when f(j) =
# p(j) r^j also holds at j = m+1, m+2, m+3; nothing otherwise
function _interpolated_poly(f::Sym, r::Sym, k::Sym, m::Int)
    vals = Sym[]
    for j in 0:(m + 3)
        v = try cancel(_int_offset_powers(subs(f, k => Sym(j)) / r^j)) catch; return nothing end
        push!(vals, v)
    end
    p = ZERO
    for j in 0:m                                             # Lagrange's form
        iszero(vals[j + 1]) && continue
        L = ONE
        for i in 0:m
            i == j || (L *= (k - i) / Sym(j - i))
        end
        p += vals[j + 1] * L
    end
    pe = expand(p)
    all(j -> iszero(cancel(subs(pe, k => Sym(j)) - vals[j + 1])), (m + 1):(m + 3)) || return nothing
    pe
end

# f = c * r^k with c, r free of k: (c, r), or nothing
function _geometric(f::Sym, k::Sym)
    has(f, k) || return nothing
    ρ = cancel(subs(f, k => k + 1) / f)
    has(ρ, k) && return nothing
    c = cancel(f / ρ^k)
    has(c, k) && return nothing
    (c, ρ)
end

# the value s of a series p(k) r^k that converges exactly when -1 < r < 1, by cases
function _geometric_infinite(s::Sym, p::Sym, r::Sym, assume)
    if !_hassymbol(r)
        v = abs(_evalc(r))
        v < 1 - 1e-12 && return simplify(s)
        return _divergent(p, r)
    end
    A = _assumptions(assume)
    A === nothing && (A = Assumptions())
    for p in _named(r)
        _ismarkedreal(A, p) || get(A.notin, p, Int8(0)) >= _RR || (A = Assumptions(A, Membership(p, ℝ, false)))
    end
    _by_cases(A) do B
        rr = isempty(B.subst) ? r : subs(r, B.subst...)
        inside = _decide(Relation(:gt, rr, -ONE), B) && _decide(Relation(:lt, rr, ONE), B)
        inside ? simplify(isempty(B.subst) ? s : subs(s, B.subst...)) : ArgumentError("the series diverges")
    end
end
# the value val(z, t₀) of a power series Σ t₀ cₖ zᵏ of radius 1, by cases: that for |z| < 1, edge(z, t₀)
# on |z| = 1 (a value, nothing to leave the sum, or an error), and past it a divergent
# series: to ±∞ for real z > 1 when pos (the terms of one sign), else an ArgumentError
function _radius_one(val, t0::Sym, z::Sym, assume, pos::Bool, edge)
    if !_hassymbol(z)
        v = abs(_evalc(z))
        v < 1 - 1e-12 && return simplify(val(z, t0))
        v <= 1 + 1e-12 && return edge(z, t0)
        pos && return _divergent(t0, z)
        throw(ArgumentError("summation: the series diverges"))
    end
    A = _assumptions(assume)
    A === nothing && (A = Assumptions())
    for p in _named(z)
        _ismarkedreal(A, p) || get(A.notin, p, Int8(0)) >= _RR || (A = Assumptions(A, Membership(p, ℝ, false)))
    end
    _by_cases(A) do B
        zz = isempty(B.subst) ? z : subs(z, B.subst...)
        tt = isempty(B.subst) ? t0 : subs(t0, B.subst...)
        if !_hassymbol(zz)
            r = try _radius_one(val, tt, zz, (), pos, edge) catch e; (e isa ArgumentError || _isdivzero(e)) || rethrow(); e end
            return r === nothing ? ArgumentError("summation: no closed form found where |$z| = 1") : r
        end
        inside = _decide(Relation(:gt, zz, -ONE), B) && _decide(Relation(:lt, zz, ONE), B)
        inside ? simplify(val(zz, tt)) : ArgumentError("the series diverges")
    end
end

# |r| ≥ 1: to ±∞ for r ≥ 1 and a numeric polynomial factor of one sign, else no sum
function _divergent(p::Sym, r::Sym)
    if r.kind == NUMBER && r.num >= N1 && !_hassymbol(p)
        return Sym(_evalc(p) |> real |> sign > 0 ? Inf : -Inf)
    end
    throw(ArgumentError("summation: the series diverges"))
end

# Σ_{k=0}^{n} binomial(n, k) p(k) x^k = p(θ)(1 + t)^n at t = x, θ = t d/dt (x free of k,
# possibly 1; p a polynomial): (1 + x)^n for p = 1, n x (1 + x)^(n-1) for p = k. Exact
# for every n ≥ 0 (Σ binomial(n, k) (-1)^(n-k) is 0^n, 1 at n = 0)
function _binomial_theorem(f::Sym, k::Sym, n::Sym)::Union{Nothing,Sym}
    fs = f.kind == MUL ? [(b^p) for (b, p) in zip(f.args, f.exps)] : [f]
    i = findfirst(u -> u.kind == FN && u.name === :binomial && _eq(u.args[1], n) && _eq(u.args[2], k), fs)
    i === nothing && return nothing
    # the other factors as a product (cancel expanded (-1)^k (n - k)^4 into a sum, which
    # is no polynomial times r^k to _poly_geometric; the sum fell through to 0; SymPy #8077)
    rest = (f.kind == MUL ? Sym(f.num) : ONE) * prod((fs[j] for j in eachindex(fs) if j != i); init = ONE)
    g = has(rest, k) ? _poly_geometric(rest, k) : (rest, ONE)
    g === nothing && return nothing
    p, x = g
    d = _xdeg(p, k)
    if d > 0 && _iszero_value(1 + x)
        # x = -1: the terms n(n-1)⋯(n-j+1) 0^(n-j) vanish except at n = j, and
        # n 0^(n-1) is not defined at n = 0; the sum is its values at n = 0, …, d
        ps = Pair[]
        for j in 0:d
            # (a value of n where the summand is not defined, 1/n at n = 0: not one of the
            # sum's cases; it raised DivisionByZero; SymPy #5790)
            v = try
                _add_many(Sym[subs(f, n => Sym(j), k => Sym(i)) for i in 0:j])
            catch err
                _isdivzero(err) || rethrow()
                continue
            end
            iszero(v) || push!(ps, (n ~ j) => v)
        end
        isempty(ps) && return ZERO
        return piecewise(ps..., true => 0)
    end
    # p in the falling-factorial basis, p(k) = Σ a_j k(k-1)⋯(k-j+1) with a_j = Δ^j p(0)/j!,
    # and Σ binomial(n, k) k(k-1)⋯(k-j+1) x^k = n(n-1)⋯(n-j+1) x^j (1 + x)^(n-j): the sum is
    # (1 + x)^(n-d) times a polynomial in n and x, presented factored
    P = ZERO
    for j in 0:d
        a = _add_many(Sym((-1)^(j - i) * binomial(j, i)) * subs(p, k => Sym(i)) for i in 0:j) / factorial(big(j))
        iszero(a) && continue
        P += a * prod((n - i for i in 0:(j - 1)); init = ONE) * x^j * (1 + x)^(d - j)
    end
    P = expand(P)
    Pf = try factor(P) catch; P end
    # a factor uⁿ of p (n the integer upper bound): uⁿ(1 + x)ⁿ = (u(1 + x))ⁿ, so
    # Σ binomial(n, k) xᵏ y^(n-k) is (x + y)ⁿ, not (x/y + 1)ⁿ yⁿ (SymPy #14142)
    if d == 0
        pfs = Pf.kind == MUL ? collect(zip(Pf.args, Pf.exps)) : Pf.kind == POW ? [(Pf.args[1], Pf.args[2])] : Tuple{Sym,Sym}[]
        j = findfirst(((u, q),) -> _eq(q, n), pfs)
        if j !== nothing
            u = pfs[j][1]
            w = cancel(u * (1 + x))
            numer_denom(w)[2] == ONE && return cancel(Pf / u^n) * w^n
        end
    end
    (1 + x)^(n - d) * Pf
end

# Σ_{k=a}^{∞} f(k) for a hypergeometric term whose ratio f(k+1)/f(k) is
# z/(k + 1) (0F0: exp(z)), z (k + α)/(k + 1) (1F0: (1 - z)^-α), or z/((k + 1)(k + b))
# with b = 1/2 or 3/2 (0F1: cosh, sinh of 2sqrt(z), cos, sin for z < 0), shifted to start
# at a
function _hypergeometric_series(f::Sym, k::Sym, a::Sym, assume = ())
    ρ = _hyper_ratio(f, k)
    ρ === nothing && return nothing
    ρ = cancel(subs(ρ, k => k + a))
    t0 = subs(f, k => a)
    n, d = numer_denom(ρ)
    (_ispolyin(n, [k]) && _ispolyin(d, [k])) || return nothing
    dn, dd = _xdeg(n, k), _xdeg(d, k)
    # the ratio as z * Π(k + αᵢ) / ((k + 1) Π(k + βⱼ))
    lcn, lcd = _coef(n, k, dn), _coef(d, k, dd)
    z = cancel(lcn / lcd)
    roots_n = dn == 0 ? Sym[] : [expand(-r) for r in _solve_generic(n ~ 0, k)]
    roots_d = dd == 0 ? Sym[] : [expand(-r) for r in _solve_generic(d ~ 0, k)]
    (length(roots_n) == dn && length(roots_d) == dd) || return nothing
    # ratio z (k + 1)/(k + 2): t₀ zᵏ/(k + 1), Σ = -t₀ log(1 - z)/z (Σ_{n≥1} xⁿ/n = -log(1 - x),
    # Σ 1/(n 2ⁿ) = log 2; SymPy #14909), |z| < 1
    if dn == 1 && dd == 1 && roots_n == [ONE] && roots_d == [Sym(2)]
        # (converges on |z| = 1 except at z = 1, to +∞ there for t₀ > 0)
        val(w, t) = -t * log(1 - w) / w
        return _radius_one(val, t0, z, assume, true,
                           (w, t) -> _iszero_value(w - 1) ? _divergent(t, ONE) : simplify(val(w, t)))
    end
    i1 = findfirst(==(ONE), roots_d)
    i1 === nothing && return nothing                 # the (k + 1) of k!
    deleteat!(roots_d, i1)
    if isempty(roots_n) && isempty(roots_d)
        return simplify(t0 * exp(z))                                     # 0F0
    elseif length(roots_n) == 1 && isempty(roots_d)
        α = roots_n[1]
        # (a polynomial for α = 0, -1, …; +∞ past |z| = 1 for α > 0, t₀ > 0; on |z| = 1 not decided)
        (α.kind == NUMBER && _isint(α.num) && α.num <= 0) && return simplify(t0 * (1 - z)^(-α))
        αv = _hassymbol(α) ? nothing : _evalc(α)
        αr = αv !== nothing && abs(imag(αv)) < 1e-14 ? real(αv) : nothing
        pos = αr !== nothing && αr > 0
        # on |z| = 1 the binomial series converges for α < 1 (z ≠ 1) and α < 0 (z = 1), to
        # its value there (Abel); else it diverges, to +∞ at z = 1 for α > 0
        edge(w, t) = αr === nothing ? nothing :
            _iszero_value(w - 1) ? (αr < 0 ? ZERO : pos ? _divergent(t, ONE) : nothing) :
            αr < 1 ? simplify(t * (1 - w)^(-α)) : throw(ArgumentError("summation: the series diverges"))
        return _radius_one((w, t) -> t * (1 - w)^(-α), t0, z, assume, pos, edge)   # 1F0
    elseif isempty(roots_n) && length(roots_d) == 1 && roots_d[1] in (Sym(1 // 2), Sym(3 // 2))
        # 0F1(; b; z): cosh, sinh of 2 sqrt(z), or cos, sin of 2w for z = -w^2
        half = roots_d[1] == Sym(1 // 2)
        u = _square_root(expand(-4z))                # z = -(u/2)^2
        if u !== nothing
            return simplify(t0 * (half ? cos(u) : sin(u) / u))
        end
        u = _square_root(expand(4z))
        w = u === nothing ? 2sqrt(z) : u
        return simplify(t0 * (half ? cosh(w) : sinh(w) / w))
    end
    nothing
end

_map_cases(g, cs::Cases) = Cases{Any}([c.first => (c.second isa Exception ? c.second : g(c.second)) for c in cs.cases])
_sum_cases(parts) = throw(ArgumentError("summation: a sum of terms whose sums depend on cases is not supported yet; sum the terms separately"))

## harmonic numbers: summation by parts

# Σ_{k=a}^{b} g(k) H(k + c, m), c an integer, g with an antidifference G (G(k+1) - G(k) = g):
#   G(b+1) H(b+c+1, m) - G(a) H(a+c, m) - Σ_{k=a}^{b} G(k+1)/(k+c+1)^m
# by ΔH(k + c, m) = 1/(k+c+1)^m; the last sum is free of H, and H(b+c+1, m) is written
# H(b+c, m) + 1/(b+c+1)^m when smaller. A rational g without one is split into partial
# fractions: the polynomial part by parts, and 1/(k+α)^m (the same m, α an integer) by
#   Σ_{j=1}^{q} H(j, m)/j^m = (H(q, m)^2 + H(q, 2m))/2,
# H(k+c, m) moved to H(k+α, m) by finitely many terms. Other powers are Euler sums,
# without a closed form. Finite sums only, and only when every part closes.
function _harmonic_sum(f::Sym, k::Sym, a::Sym, b, assume)
    b === nothing && return nothing
    hs = _collect_fn!(Sym[], f, :harmonic)
    length(hs) == 1 || return nothing
    h = only(hs)
    c = expand(h.args[1] - k)
    m = _horder(h)
    (c.kind == NUMBER && _isint(c.num) && m.kind == NUMBER && _isint(m.num) && m.num >= N1) || return nothing
    g = cancel(f / h)
    (has(g, k) || !iszero(g)) && isempty(_collect_fn!(Sym[], g, :harmonic)) || return nothing
    # H(a + c) defined: a + c not a negative integer
    ac = expand(a + c)
    ac.kind == NUMBER && ac.num < N0 && return nothing
    G = has(g, k) ? _antidifference(g, k) : g * k
    G === nothing && return _harmonic_sum_pf(g, h, k, a, b, assume)
    # a polynomial G is free up to a constant: G(-c) = 0 cancels a factor k + c + 1
    _ispolyin(G, [k]) && (G = expand(G - subs(G, k => -c)))
    rest = _summation(cancel(subs(G, k => k + 1) / (k + c + 1)^m), k, a, b, assume)
    (rest isa Cases || _count_fn(rest, :Sum) > 0) && return nothing    # (no closed form)
    Gb = subs(G, k => b + 1)
    tail = -subs(G, k => a) * harmonic(ac, m) - rest
    # with H(b+c+1, m), or with H(b+c, m) and its last term apart, whichever is smaller
    q = expand(b + c)
    r1 = _present(Gb) * harmonic(q + 1, m) + _present(tail)
    r2 = _present(Gb) * harmonic(q, m) + _present(_harmonic_lower(Gb / (q + 1)^m + tail, q))
    _nodes(r2) <= _nodes(r1) ? r2 : r1
end
# H(q + 1, p) as H(q, p) + 1/(q + 1)^p, for every order p
function _harmonic_lower(e::Sym, q::Sym)
    hs = filter(h -> _eq(expand(h.args[1] - q), ONE), _collect_fn!(Sym[], e, :harmonic))
    isempty(hs) ? e : subs(e, (h => harmonic(q, _horder(h)) + 1 / (q + 1)^_horder(h) for h in hs)...)
end

# g rational in k without an antidifference, times h = H(k + c, m)
function _harmonic_sum_pf(g::Sym, h::Sym, k::Sym, a::Sym, b::Sym, assume)
    nu, de = numer_denom(g)
    (_ispolyin(nu, [k]) && _ispolyin(de, [k]) && has(de, k)) || return nothing
    pf = try apart(g, k) catch; return nothing end
    terms = pf.kind == ADD ? [Sym(t) * u for (t, u) in zip(pf.coefs, pf.args)] : [pf]
    pf.kind == ADD && !iszero(pf.num) && push!(terms, Sym(pf.num))
    c = _toint(expand(h.args[1] - k).num)
    m = _horder(h)
    poly = ZERO
    out = ZERO
    for t in terms
        if _ispolyin(t, [k])
            poly += t
            continue
        end
        w, u = _split_kfree(t, k)
        (u.kind == POW && u.args[2] == -m && _xdeg(u.args[1], k) == 1) || return nothing
        lin = u.args[1]
        c1 = _coef(lin, k, 1)
        isone(c1) || return nothing
        α = expand(_coef(lin, k, 0))
        (α.kind == NUMBER && _isint(α.num)) || return nothing
        αi = _toint(α.num)
        # H(k + c, m) = H(k + α, m) + D(k), D finitely many terms
        D = c >= αi ? _add_many(1 / (k + j)^m for j in (αi + 1):c) : -_add_many(1 / (k + j)^m for j in (c + 1):αi)
        T(q) = (harmonic(q, m)^2 + harmonic(q, 2m)) / 2
        lo, hi = expand(a + α - 1), expand(b + α)
        lo.kind == NUMBER && lo.num < N0 && return nothing
        out += w * (T(hi) - T(lo))
        iszero(D) && continue
        r = _summation(cancel(D / (k + α)^m), k, a, b, assume)
        (r isa Cases || _count_fn(r, :Sum) > 0) && return nothing
        out += w * r
    end
    if !iszero(poly)
        r = _harmonic_sum(poly * h, k, a, b, assume)
        r === nothing && return nothing
        out += r
    end
    _harmonic_combine(expand(out))
end

## antidifferences

function _antidifference(f::Sym, k::Sym)::Union{Nothing,Sym}
    P = try Poly{Sym}(expand(f), [k]) catch; nothing end
    P === nothing || return _poly_antidifference(P, k)
    _gosper(f, k)
end

# Σ c_p k^p: Σ c_p B_{p+1}(k)/(p+1), B the Bernoulli polynomials (B(x+1) - B(x) = (p+1)x^p)
function _poly_antidifference(P, k::Sym)
    out = ZERO
    for (ev, cf) in zip(exponent_vectors(P), coefficients(P))
        p = ev[1]
        out += cf * _bernoulli_poly(p + 1, k) / (p + 1)
    end
    expand(out)
end

const _BERNOULLI = Rational{BigInt}[1]
function _bernoulli(n::Int)
    while length(_BERNOULLI) <= n
        m = length(_BERNOULLI)                      # B_m from B_0, ..., B_{m-1}
        s = sum(binomial(big(m + 1), j) * _BERNOULLI[j+1] for j in 0:(m - 1))
        push!(_BERNOULLI, -s / (m + 1))
    end
    _BERNOULLI[n+1]
end
_bernoulli_poly(n::Int, x::Sym) = _add_many(Sym(SymNumber(binomial(big(n), j) * _bernoulli(j))) * x^(n - j) for j in 0:n)

## Gosper's algorithm

# f(k+1)/f(k) as a rational function of k, factor by factor, or nothing when f is not a
# hypergeometric term in k
function _hyper_ratio(f::Sym, k::Sym)::Union{Nothing,Sym}
    has(f, k) || return ONE
    fs = f.kind == MUL ? collect(zip(f.args, f.exps)) : [(f, ONE)]
    f.kind == POW && (fs = [(f.args[1], f.args[2])])
    r = ONE
    for (b, p) in fs
        has(b, k) || has(p, k) || continue
        if !has(p, k)
            (p.kind == NUMBER && _isint(p.num)) || return nothing
            q = _factor_ratio(b, k)
            q === nothing && return nothing
            r *= q^p
        else                                        # b^(c k + d), b free of k
            has(b, k) && return nothing
            c = expand(subs(p, k => k + 1) - p)
            has(c, k) && return nothing
            r *= b^c
        end
    end
    cancel(r)
end

function _factor_ratio(b::Sym, k::Sym)::Union{Nothing,Sym}
    if b.kind == FN && length(b.args) <= 2
        u = b.args[end]
        if b.name in (:factorial, :gamma) && length(b.args) == 1
            m = expand(subs(u, k => k + 1) - u)
            (m.kind == NUMBER && _isint(m.num)) || return nothing
            s = _toint(m.num)
            base = b.name === :gamma ? u - 1 : u
            s >= 0 && return _prod_shift(base, s)
            return 1 / _prod_shift(base + s, -s)
        elseif b.name === :binomial && length(b.args) == 2
            n, m = b.args
            if !has(n, k) && expand(subs(m, k => k + 1) - m) == ONE          # binomial(n, k + c)
                return (n - m) / (m + 1)
            elseif !has(m, k) && expand(subs(n, k => k + 1) - n) == ONE      # binomial(k + c, m)
                return (n + 1) / (n + 1 - m)
            end
            # binomial(u, v) = u!/(v! (u - v)!), u and v with integer shifts in k
            rs = [_factor_ratio(factorial(w), k) for w in (n, m, expand(n - m))]
            any(isnothing, rs) && return nothing
            return rs[1] / (rs[2] * rs[3])
        end
        return nothing
    end
    # a rational function of k
    q = cancel(subs(b, k => k + 1) / b)
    nd = numer_denom(q)
    (_ispolyin(nd[1], [k]) && _ispolyin(nd[2], [k])) ? q : nothing
end
# (u + 1)(u + 2)...(u + s)
_prod_shift(u::Sym, s::Int) = prod((u + i for i in 1:s); init = ONE)

# an antidifference of the hypergeometric term f, or nothing (Gosper's algorithm)
function _gosper(f::Sym, k::Sym)
    ρ = _hyper_ratio(f, k)
    ρ === nothing && return nothing
    gf = _gosper_form(ρ, k)
    gf === nothing && return nothing
    A, B, C = gf
    # a(k) x(k+1) - b(k-1) x(k) = c(k) for a polynomial x
    Bm = expand(subs(B, k => k - 1))
    x = _gosper_x(expand(A), Bm, C, k)
    x === nothing && return nothing
    cancel(Bm * x / C * f)
end

# the Gosper form of a ratio: ρ = A(k)/B(k) * C(k+1)/C(k) with gcd(A(k), B(k+h)) = 1
# for every integer h ≥ 0; nothing if ρ is not a rational function of k
function _gosper_form(ρ::Sym, k::Sym)
    A, B = numer_denom(ρ)
    (_ispolyin(A, [k]) && _ispolyin(B, [k])) || return nothing
    C = ONE
    h = Sym(Symbol("_gosper_h"))
    R = try resultant(A, expand(subs(B, k => k + h)), k) catch; return nothing end
    for j in _nonneg_int_roots(R, h)
        Bj = expand(subs(B, k => k + j))
        # (symbolic coefficients, e from e^k, through the gcd of polynomials in k over
        # them; the numeric gcd refused Σ k e^k; SymPy #4598, #4599)
        g = try
            gcd(A, Bj)
        catch err
            err isa ArgumentError || rethrow()
            Sym(gcd(Poly{Sym}(A, [k]), Poly{Sym}(Bj, [k])))
        end
        has(g, k) || continue
        A = cancel(A / g)
        B = cancel(B / subs(g, k => k - j))
        for i in 1:j
            C *= subs(g, k => k - i)
        end
    end
    A, B, expand(C)
end

# the nonnegative integer roots of R(h)
function _nonneg_int_roots(R::Sym, h::Sym)
    has(R, h) || return Int[]
    rs = try _solve_generic(R ~ 0, h) catch; return Int[] end
    sort!(unique([_toint(r.num) for r in rs if r.kind == NUMBER && _isint(r.num) && r.num >= N0]))
end

# x(k), or with `extra` unknowns in c (Zeilberger's coefficients): (x, their values)
function _gosper_x(a::Sym, b::Sym, c::Sym, k::Sym, extra::Vector{Sym} = Sym[])
    da, db, dc = _xdeg(a, k), _xdeg(b, k), _xdeg(c, k)
    la, lb = _coef(a, k, da), _coef(b, k, db)
    cand = Int[]
    if da != db || !iszero(expand(la - lb))
        push!(cand, dc - max(da, db))
    else
        push!(cand, dc - da + 1)
        q = cancel((_coef(b, k, db - 1) - _coef(a, k, da - 1)) / la)
        q.kind == NUMBER && _isint(q.num) && push!(cand, _toint(q.num))
    end
    d = maximum(cand)
    d < 0 && return nothing
    xs = [Sym(Symbol("_gosper_x", i)) for i in 0:d]
    xk = _add_many(xs[i+1] * k^i for i in 0:d)
    eq = expand(a * subs(xk, k => k + 1) - b * xk - c)
    unknowns = vcat(xs, extra)
    zero_all(e) = expand(subs(e, (v => ZERO for v in unknowns)...))
    if iszero(eq)
        x = zero_all(xk)
        return isempty(extra) ? x : (x, Dict{Sym,Sym}(v => ZERO for v in extra))
    end
    P = try Poly{Sym}(eq, [k]) catch; return nothing end
    eqs = [cf ~ 0 for cf in coefficients(P)]
    sols = try _solve_generic(eqs, unknowns) catch; return nothing end
    isempty(sols) && return nothing
    s = first(sols)
    x = zero_all(subs(xk, s...))                                     # free coefficients 0
    isempty(extra) && return x
    x, Dict{Sym,Sym}(v => zero_all(get(s, v, v)) for v in extra)
end
_xdeg(p::Sym, k::Sym) = has(p, k) ? degree(Poly{Sym}(expand(p), [k]), k) : 0
function _coef(p::Sym, k::Sym, d::Int)
    d < 0 && return ZERO
    has(p, k) || return d == 0 ? p : ZERO
    P = Poly{Sym}(expand(p), [k])
    for (ev, cf) in zip(exponent_vectors(P), coefficients(P))
        ev[1] == d && return cf
    end
    ZERO
end

## Zeilberger's algorithm: definite sums of hypergeometric terms

# Σ_{k=a}^{b} F(n, k) with b depending on n, when Gosper finds no antidifference:
# creative telescoping finds c_0(n), ..., c_J(n) and G with
#     Σ_j c_j(n) F(n+j, k) = G(n, k+1) - G(n, k),
# so that, the boundary terms vanishing, S(n) = Σ_k F(n, k) satisfies the recurrence
# Σ_j c_j(n) S(n+j) = 0. A first-order recurrence gives S as a product, from its value
# at a starting n. The closed form is checked against direct sums for several n; the
# boundaries are the summand's own (binomial(n, k) vanishing for k > n), so a sum whose
# bounds cut the summand off elsewhere gives no closed form here.

const _ZEIL_MAX_ORDER = 3

function _zeilberger_sum(f::Sym, k::Sym, a::Sym, b::Sym)
    ns = [s for s in _named(b) if !_eq(s, k)]
    length(ns) == 1 || return nothing
    n = only(ns)
    has(f, n) || return nothing
    S = _zeilberger_sum(f, k, a, b, n)
    S === nothing || return S
    # from a small positive start: the sum from 0, less its first terms
    if a.kind == NUMBER && _isint(a.num) && 0 < _toint(a.num) <= 10
        S = _zeilberger_sum(f, k, ZERO, b, n)
        first = try _add_many(subs(f, k => Sym(j)) for j in 0:(_toint(a.num) - 1)) catch; nothing end
        S === nothing || first === nothing || return S - first
    end
    nothing
end
function _zeilberger_sum(f::Sym, k::Sym, a::Sym, b::Sym, n::Sym)
    for J in 1:_ZEIL_MAX_ORDER
        z = _zeilberger(f, k, n, J)
        z === nothing && continue
        rec, R = z
        value = m -> _direct(f, k, n, a, b, m)
        # the summand's own bounds: the recurrence is homogeneous. First order: a product;
        # higher: the hypergeometric solutions (Hyper) that span S
        sol = J == 1 ? _first_order_solve(rec, f, k, n, a, b) : _recurrence_solve(rec, n, value)
        if sol !== nothing && _zeil_verified(sol[1], f, k, n, a, b, sol[2])
            return _merge_powers_terms(sol[1])
        end
        # other bounds: an inhomogeneous recurrence, its right side the boundary terms (a
        # sum of hypergeometric terms), made homogeneous
        g = _zeil_rhs(rec, R, f, k, n, a, b)
        g === nothing && return nothing
        if !iszero(g)
            hom = _annihilate(rec, g, n)
            sol = hom === nothing ? nothing : _recurrence_solve(hom, n, value)
            sol !== nothing && _zeil_verified(sol[1], f, k, n, a, b, sol[2]) && return _merge_powers_terms(sol[1])
        end
        # else d'Alembertian solutions (harmonic numbers), checked with their sums
        # unevaluated, else interlaced ones (Σ (-1)^k binomial(n, k)^2)
        avoid = vcat(_named(f), _named(a), _named(b))
        sol = _dalembert_solve(rec, g, n, value, avoid)
        sol === nothing && (sol = _liouvillian_solve(rec, g, n, value, avoid))
        sol === nothing && return nothing
        S, n0, raw = sol
        return _zeil_verified(raw, f, k, n, a, b, n0) ? _merge_powers_terms(S) : nothing
    end
    nothing
end

# the right side of Σ_j c_j S(n+j) = g for S(n) = Σ_{k=a}^{b(n)} F(n, k): summing the
# telescoper over k = a..b, g = G(n, b+1) - G(n, a) + Σ_j c_j Σ_{k=b(n)+1}^{b(n+j)} F(n+j, k)
# (the terms of S(n+j) past b(n)). G(n, b+1) is R(n, b+1) F(n, b) F(n, b+1)/F(n, b), the
# ratio as a rational function, so a zero of F there meets a pole of R. For an upper
# bound s n + t (s a positive integer) and a lower one free of n; nothing otherwise.
function _zeil_rhs(rec, R::Sym, F::Sym, k::Sym, n::Sym, a::Sym, b::Sym)
    has(a, n) && return nothing
    sl = expand(subs(b, n => n + 1) - b)
    (sl.kind == NUMBER && _isint(sl.num) && sl.num > N0) || return nothing
    s = _toint(sl.num)
    ρk = _hyper_ratio(F, k)
    ρk === nothing && return nothing
    Fb = subs(F, k => b)
    Gb = cancel(subs(cancel(subs(R, k => k + 1) * ρk), k => b)) * Fb
    Ga = subs(R, k => a) * subs(F, k => a)
    extra = ZERO
    for j in 1:(length(rec) - 1)
        for m in 1:(s * j)
            extra += rec[j+1] * subs(F, n => n + j, k => b + m)
        end
    end
    g = expand(simplify_gamma(Gb - Ga + extra))
    iszero(g) ? ZERO : g
end

# the recurrence coefficients [c_0, ..., c_J] (polynomials in n), or nothing
function _zeilberger(F::Sym, k::Sym, n::Sym, J::Int)
    ρn = _hyper_ratio(F, n)                         # F(n+1, k)/F(n, k)
    ρn === nothing && return nothing
    # r_j = F(n+j, k)/F(n, k)
    r = Sym[ONE]
    for j in 1:J
        push!(r, cancel(r[end] * subs(ρn, n => n + j - 1)))
    end
    cs = [Sym(Symbol("_zeil_c", j)) for j in 0:(J - 1)]
    lin = cancel(_add_many(cs[j+1] * r[j+1] for j in 0:(J - 1)) + r[J+1])     # c_J = 1
    N, Q = numer_denom(lin)
    # t(k) = N(k) F(n, k)/Q(k); the ratio of F/Q, its Gosper form, and Gosper's
    # equation with c(k) N(k) on the right, N linear in the c_j
    ρk = _hyper_ratio(F, k)
    ρk === nothing && return nothing
    ρ = cancel(ρk * Q / subs(Q, k => k + 1))
    gf = _gosper_form(ρ, k)
    gf === nothing && return nothing
    A, B, C = gf
    Bm = expand(subs(B, k => k - 1))
    sol = _gosper_x(expand(A), Bm, expand(C * N), k, cs)
    sol === nothing && return nothing
    x, cvals = sol
    coefs = vcat([cvals[c] for c in cs], ONE)
    all(iszero, coefs[1:end-1]) && return nothing
    # clear denominators: polynomial coefficients
    den = reduce((p, c) -> (d = numer_denom(c)[2]; cancel(p * d / gcd(p, d))), coefs; init = ONE)
    # the certificate: Σ_j c_j F(n+j, k) = G(n, k+1) - G(n, k), G = R F, the antidifference
    # of t = N F/Q from Gosper's x (scaled with the coefficients)
    R = cancel(den * Bm * subs(x, (c => cvals[c] for c in cs)...) / (C * Q))
    [expand(cancel(c * den)) for c in coefs], R
end

# c_0(n) S(n) + c_1(n) S(n+1) = 0: S(n) = S(n0) Π_{j=n0}^{n-1} ρ(j), ρ = -c_0/c_1
function _first_order_solve(rec, f::Sym, k::Sym, n::Sym, a::Sym, b::Sym)
    c0, c1 = rec
    ρ = cancel(-c0 / c1)
    # start past the nonnegative integer roots of c_1 (and of ρ's numerator)
    bad = Int[]
    for p in (numer_denom(ρ)...,)
        has(p, n) || continue
        for r in (try _solve_generic(p ~ 0, n) catch; Sym[] end)
            r.kind == NUMBER && _isint(r.num) && push!(bad, _toint(r.num))
        end
    end
    n0 = max(0, (isempty(bad) ? -1 : maximum(bad)) + 1)
    S0 = _direct(f, k, n, a, b, n0)
    S0 === nothing && return nothing
    _present_product(S0 * _hyper_product(ρ, n, n0)), n0
end

_direct(f, k, n, a, b, m) = (aa = subs(a, n => m); bb = subs(b, n => m);
    (aa.kind == NUMBER && bb.kind == NUMBER) ? _add_many(subs(f, n => m, k => Sym(i)) for i in _toint(aa.num):_toint(bb.num)) : nothing)

# Π_{j=n0}^{n-1} ρ(j) for a rational ρ: C^(n - n0) Π Γ(n + αᵢ)/Γ(n0 + αᵢ) / Π Γ(n + βᵢ)/Γ(n0 + βᵢ),
# the Γ of integer and half-integer shifts as factorials
function _hyper_product(ρ::Sym, n::Sym, n0::Int)
    num, den = numer_denom(ρ)
    C = ONE
    gam = ONE
    for (p, sgn) in ((num, 1), (den, -1))
        has(p, n) || (C *= sgn == 1 ? p : 1 / p; continue)
        lc = _coef(p, n, _xdeg(p, n))
        C *= sgn == 1 ? lc : 1 / lc
        roots = _solve_generic(p ~ 0, n)
        length(roots) == _xdeg(p, n) || (roots = _roots_with_multiplicity(p, n))
        for r in roots
            α = -r                                   # the factor (n + α)
            g = _gamma_shift(n, α) / _gamma_shift(Sym(n0), α)
            gam *= sgn == 1 ? g : 1 / g
        end
    end
    C^(n - n0) * gam
end
function _roots_with_multiplicity(p::Sym, n::Sym)
    q = factor(p)
    fs = q.kind == MUL ? collect(zip(q.args, q.exps)) : q.kind == POW ? [(q.args[1], q.args[2])] : [(q, ONE)]
    out = Sym[]
    for (b, e) in fs
        has(b, n) || continue
        for r in _solve_generic(b ~ 0, n), _ in 1:_toint(e.num)
            push!(out, r)
        end
    end
    out
end
# Γ(m + α) as factorial(m + α - 1); for a half-integer α = j + 1/2 as
# (2(m + j))! sqrt(π)/(4^(m + j) (m + j)!)
function _gamma_shift(m::Sym, α::Sym)
    if α.kind == NUMBER && isexact(α.num) && _denominator(α.num) == 2
        j = expand(m + α - Sym(1 // 2))
        return factorial(2j) * sqrt(PI) / (Sym(4)^j * factorial(j))
    end
    factorial(expand(m + α - 1))
end

# factorial(a)/(factorial(b) factorial(a - b)) written binomial(a, b), and factorials
# whose arguments differ by an integer combined (n!/(n - 1)! = n)
function _present_product(e::Sym)
    s = _merge_powers(simplify(_factorial_ratios(_gauss_multiplication(e))))
    r = _binomial_form(s)
    _nodes(r) < _nodes(s) ? r : s
end
# Gauss's multiplication theorem in a product: factorials (x - 1)! = Γ(x) at
# x = z + j/m for every j = 1, …, m-1, all to the same power, as
#   Π_j Γ(z + j/m) = (2π)^((m-1)/2) m^(1/2 - m z) Γ(m z)/Γ(z)
# (Γ(N + 1/3) Γ(N + 2/3) = 2π 3^(-1/2-3N) (3N)!/N!)
function _gauss_multiplication(e::Sym)
    e.kind == MUL || return e
    facs = [(i, b.args[1], p) for (i, (b, p)) in enumerate(zip(e.args, e.exps))
            if b.kind == FN && b.name === :factorial && length(b.args) == 1]
    length(facs) >= 1 || return e
    for (i, u, p) in facs
        x = expand(u + 1)                          # Γ(x)
        c = x.kind == ADD ? Sym(x.num) : ZERO
        (c.kind == NUMBER && !_isint(c.num) && isexact(c.num)) || continue
        m = Int(denominator(Rational{BigInt}(c.num)))
        m <= 12 || continue
        base = expand(x - c)                       # x = base + c
        fl = floor(Rational{BigInt}(c.num))
        z = expand(base + Sym(SymNumber(fl)))      # x = z + j/m, 0 < j < m
        # Γ(z + j/m) for every j, each to the power p
        idx = Int[]
        for j in 1:(m - 1)
            xj = expand(z + Sym(j // m))
            k = findfirst(t -> _eq(expand(t[2] + 1), xj) && _eq(t[3], p), facs)
            k === nothing && break
            push!(idx, facs[k][1])
        end
        length(idx) == m - 1 || continue
        rest = Sym(e.num) * prod((b^q for (l, (b, q)) in enumerate(zip(e.args, e.exps)) if !(l in idx)); init = ONE)
        g = (2 * PI)^(Sym(m - 1) / 2) * Sym(m)^(Sym(1 // 2) - m * z) * factorial(expand(m * z - 1)) / factorial(expand(z - 1))
        return _gauss_multiplication(rest * g^p)
    end
    e
end

# powers of numbers with the same exponent multiplied ((-4)^n/4^n = (-1)^n), and a
# rational coefficient that is a power of such a base taken in (2^(n-1)/2 = 2^(n-2))
function _merge_powers(e::Sym)
    e.kind == MUL || return e
    c = Sym(e.num)
    groups = Dict{Sym,Sym}()                       # exponent q (less its constant) => base
    other = Sym[]
    for (b, p) in zip(e.args, e.exps)
        if b.kind == NUMBER && isexact(b.num) && _hassymbol(p)
            p0 = p.kind == ADD ? Sym(p.num) : ZERO
            q = expand(p - p0)
            c *= b^p0
            # an integer multiple taken into the base: 3^(3n) = 27^n
            if q.kind == MUL && _isint(q.num) && 1 < abs(q.num) <= 12
                t = abs(q.num)
                b, q = b^t, expand(q / t)
            end
            if haskey(groups, -q)                  # b^(-q) = (1/b)^q
                groups[-q] *= 1 / b
            else
                groups[q] = get(groups, q, ONE) * b
            end
        else
            push!(other, b^p)
        end
    end
    isempty(groups) && return e
    # a sum's rational content taken into the coefficient (2^(n-3)(8n - 16) = 2^n (n - 2))
    for (i, t) in enumerate(other)
        t.kind == ADD && all(isexact, t.coefs) && isexact(t.num) || continue
        g = reduce(gcd, Rational{BigInt}.(t.coefs); init = Rational{BigInt}(t.num))
        (iszero(g) || isone(g)) && continue
        c *= g
        other[i] = expand(t / g)
    end
    pows = Sym[]
    for (q, b) in groups
        j = 0
        if b.kind == NUMBER && abs(b.num) != N1 && c.kind == NUMBER
            cc = c                               # (a new binding: a reassigned capture is boxed)
            j = something(findfirst(t -> t != 0 && cc == b^t, -12:12), 13) - 13
        end
        c /= b^j
        # (-1)^(-n) = (-1)^n
        b == -ONE && q.kind == MUL && q.num < N0 && (q = -q)
        push!(pows, b^(q + j))
    end
    r = c * prod(vcat(pows, other))
    _nodes(r) <= _nodes(e) ? r : e
end

function _factorial_ratios(e::Sym)
    e.kind == MUL || return e
    fs = [(b, p) for (b, p) in zip(e.args, e.exps)]
    out = Sym(e.num)
    used = falses(length(fs))
    for i in eachindex(fs)
        used[i] && continue
        b, p = fs[i]
        if b.kind == FN && b.name === :factorial && p.kind == NUMBER
            for j in eachindex(fs)
                (j == i || used[j]) && continue
                c, q = fs[j]
                (c.kind == FN && c.name === :factorial && q.kind == NUMBER && q == -p) || continue
                d = expand(b.args[1] - c.args[1])
                (d.kind == NUMBER && _isint(d.num) && 0 < abs(_toint(d.num)) <= 20) || continue
                # u!/v! with u = v + d
                m = _toint(d.num)
                r = m > 0 ? prod((c.args[1] + i for i in 1:m); init = ONE) : 1 / prod((b.args[1] + i for i in 1:(-m)); init = ONE)
                out *= r^p
                used[i] = used[j] = true
                break
            end
        end
        used[i] || (out *= b^p; used[i] = true)
    end
    out
end

function _binomial_form(e::Sym)
    e.kind == MUL || return e
    facts = [(b.args[1], p) for (b, p) in zip(e.args, e.exps) if b.kind == FN && b.name === :factorial]
    for (u, p) in facts
        p == ONE || continue
        for (v, q) in facts
            (q.kind == NUMBER && q.num < N0) || continue
            w = expand(u - v)
            # u!/(v! w!) with w = u - v: v! w! in the denominator (or v!^2 when w == v)
            if _eq(w, v) ? q == Sym(-2) : any(t -> _eq(t[1], w) && t[2] == -ONE, facts) && q == -ONE
                r = _binomial_form(cancel(e * factorial(v) * factorial(w) / factorial(u)))
                return r * binomial(u, _nodes(w) < _nodes(v) ? w : v)
            end
        end
    end
    e
end

# the closed form against direct sums at several n (parameters given values)
function _zeil_verified(S::Sym, f::Sym, k::Sym, n::Sym, a::Sym, b::Sym, n0::Int)
    # parameters at two sets of integer values (factorials of them stay exact)
    others = [s for s in _named(f) if !_eq(s, k) && !_eq(s, n)]
    for t in (5, 11)
        vals = [s => Sym(t + 3i) for (i, s) in enumerate(others)]
        for m in n0:(n0 + 6)
            d = _direct(f, k, n, a, b, m)
            d === nothing && continue
            d = isempty(vals) ? d : subs(d, vals...)
            v = subs(S, n => m)
            v = isempty(vals) ? v : subs(v, vals...)
            x, y = (try (_evalc(v), _evalc(d)) catch; return false end)
            isapprox(x, y; rtol = 1e-10, atol = 1e-12) || return false
        end
        isempty(others) && break
    end
    true
end

## rational functions: partial fractions and polygamma

# Σ 1/(k + α)^m over k = a..b, for each partial fraction c/(k + α)^m; nothing when a
# partial fraction is not of that form (an irreducible quadratic denominator)
function _rational_sum(f::Sym, k::Sym, a::Sym, b)
    n, d = numer_denom(f)
    (_ispolyin(n, [k]) && _ispolyin(d, [k]) && has(d, k)) || return nothing
    pf = try apart(f, k) catch; return nothing end
    terms = pf.kind == ADD ? [Sym(c) * t for (c, t) in zip(pf.coefs, pf.args)] : [pf]
    pf.kind == ADD && !iszero(pf.num) && push!(terms, Sym(pf.num))
    # a polynomial part summed on its own
    poly = _add_many(t for t in terms if _ispolyin(t, [k]))
    if !iszero(poly)
        rest = _add_many(t for t in terms if !_ispolyin(t, [k]))
        rp = _summation(poly, k, a, b, nothing)
        rr = _rational_sum(rest, k, a, b)
        (rr === nothing || rp isa Cases) && return nothing
        return rr isa Sym && rp isa Sym ? _harmonic_combine(rp + rr) : nothing
    end
    parts = Tuple{Sym,Sym,Int}[]                                 # (c, α, m)
    for t in terms
        c, u = _split_kfree(t, k)
        (u.kind == POW && u.args[2].kind == NUMBER && _isint(u.args[2].num) && u.args[2].num < N0) ||
            return _rational_sum_roots(f, k, a, b)
        m = -_toint(u.args[2].num)
        lin = u.args[1]
        _xdeg(lin, k) == 1 || return _rational_sum_roots(f, k, a, b)
        c1 = _coef(lin, k, 1)
        α = expand(_coef(lin, k, 0) / c1)
        push!(parts, (c / c1^m, α, m))
    end
    b === nothing && return _rational_infinite(parts, a)
    _harmonic_combine(_add_many(_hurwitz_finite(c, α, m, a, b) for (c, α, m) in parts))
end

# an irreducible denominator d (k² + a²) through its roots, all simple: f = Σ c/(k - z)
# with c = n(z)/d′(z); digamma of the roots, and ψ(1 + w) - ψ(1 - w) = 1/w - π cot(πw)
# for the pairs that make one (conjugate roots: Σ 1/(k² + a²) = (πa coth(πa) - 1)/(2a²))
function _rational_sum_roots(f::Sym, k::Sym, a::Sym, b)
    n, d = numer_denom(f)
    deg = _xdeg(d, k)
    _xdeg(n, k) < deg || return nothing
    zs = try _solve_generic(d ~ 0, k) catch err; err isa InterruptException && rethrow(); return nothing end
    (zs isa AbstractVector && length(zs) == deg) || return nothing     # simple roots only
    # a finite sum with roots in parameters is no clearer in digamma: left as a Sum
    b === nothing || !any(_hassymbol, zs) || return nothing
    dd = diff(d, k)
    parts = Tuple{Sym,Sym,Int}[]
    for z in zs
        q = simplify(subs(dd, k => z))
        iszero(q) && return nothing
        push!(parts, (_complex_rationalized(simplify(subs(n, k => z) / q)), -z, 1))
    end
    r = b === nothing ? _rational_infinite(parts, a) :
        _add_many(_hurwitz_finite(c, α, m, a, b) for (c, α, m) in parts)
    r isa Sym ? _digamma_reflect(r) : r
end

# a constant p/q as re + im i with real denominators ((a + bi)/(c + di)), so that sums
# of such constants cancel under expand; e itself otherwise
function _complex_rationalized(e::Sym)::Sym
    _hassymbol(e) && return e
    p, q = numer_denom(e)
    a, b = something(_const_parts(p), (nothing, nothing))
    c, d = something(_const_parts(q), (nothing, nothing))
    (a === nothing || c === nothing) && return e
    den = expand(c^2 + d^2)
    iszero(den) && return e
    expand((a * c + b * d) / den + IM * (b * c - a * d) / den)
end

# in each sum, c ψ(u) - c ψ(s - u) for an integer s through the reflection formula
# ψ(1 - u) - ψ(u) = π cot(πu) and ψ(x + 1) = ψ(x) + 1/x:
#   ψ(u) - ψ(s - u) = -π cot(πu) - (ψ(s - u) - ψ(1 - u)),
# the last a finite sum; cot(iπb) = -i coth(πb)
function _digamma_reflect(e::Sym)::Sym
    _hasfn(e, :digamma) || return e
    r = _replace_walk(e) do t
        t.kind == ADD || return nothing
        v = _digamma_pairs(t)
        _eq(v, t) ? nothing : v
    end
    simplify(r)
end
function _digamma_pairs(e::Sym)
    terms = [(Sym(c), t) for (c, t) in zip(e.coefs, e.args)]
    split(ct) = (f = _digamma_factor(ct[2]); (ct[1] * ct[2] / f, f))
    used = falses(length(terms))
    out = Sym[Sym(e.num)]
    for i in eachindex(terms)
        used[i] && continue
        ci, ψi = split(terms[i])
        if _isfn1(ψi, :digamma)
            u = ψi.args[1]
            j = findfirst(eachindex(terms)) do j
                (j > i && !used[j]) || return false
                cj, ψj = split(terms[j])
                _isfn1(ψj, :digamma) || return false
                s = expand(ψj.args[1] + u)
                s.kind == NUMBER && _isint(s.num) && iszero(simplify(cj + ci))
            end
            if j !== nothing
                used[i] = used[j] = true
                sj = _toint(expand(split(terms[j])[2].args[1] + u).num)
                m = sj - 1                                   # ψ(1 - u + m) - ψ(1 - u)
                D = m >= 0 ? _add_many(1 / (1 - u + q) for q in 0:(m - 1)) :
                             -_add_many(1 / (1 - u + q) for q in m:-1)
                push!(out, ci * (-_pi_cot(u) - D))
                continue
            end
        end
        push!(out, terms[i][1] * terms[i][2])
    end
    _add_many(out)
end
# π cot(πu): cot has period π, so the integer part of u's constant drops; with u = c + ib,
# b real, cot(iπb) = -i coth(πb) and cot(π/2 + iπb) = -i tanh(πb)
function _pi_cot(u::Sym)
    c = u.kind == ADD ? u.num : u.kind == NUMBER ? u.num : N0
    isexact(c) || (c = N0)
    f = c - SymNumber(floor(_numerator(c) // _denominator(c)))      # in [0, 1)
    b = expand((u - Sym(c)) / IM)
    if _isreal(b, Assumptions()) === true
        iszero(f) && return -IM * PI * coth(PI * b)
        f == SymNumber(1 // 2) && return -IM * PI * tanh(PI * b)
    end
    PI * cot(PI * expand(u - Sym(c - f)))
end
_digamma_factor(t::Sym) = _isfn1(t, :digamma) ? t : t.kind == MUL ?
    (i = findfirst(q -> _isfn1(t.args[q], :digamma) && t.exps[q] == ONE, eachindex(t.args)); i === nothing ? ONE : t.args[i]) : ONE

# harmonic numbers whose arguments differ by integers written with the smallest one:
# H(n + 2) = H(n + 1) + 1/(n + 2)
# Σ_{k=a}^{b} f for f a sum of pairs c g(k + j) - c g(k), j = 1, …, 4: c (Σ_{i=1}^{j}
# g(b + i) - Σ_{i=0}^{j-1} g(a + i)); nothing unless every term pairs off
function _telescope(f::Sym, k::Sym, a::Sym, b::Sym)::Union{Nothing,Sym}
    iszero(f.num) || return nothing
    ts = collect(zip(f.coefs, f.args))
    length(ts) >= 2 && iseven(length(ts)) || return nothing
    used = falses(length(ts))
    out = ZERO
    for i in eachindex(ts)
        used[i] && continue
        ci, ti = ts[i]
        has(ti, k) || return nothing
        found = false
        for jj in eachindex(ts)
            (jj == i || used[jj]) && continue
            cj, tj = ts[jj]
            cj == -ci || continue
            for j in 1:4
                for (c, g, h) in ((ci, tj, ti), (cj, ti, tj))   # c g(k + j) - c g(k), h = g(k + j)
                    if _eq(expand(subs(g, k => k + j)), h)
                        out += Sym(c) * (_add_many(subs(g, k => b + m) for m in 1:j) - _add_many(subs(g, k => a + m) for m in 0:(j - 1)))
                        used[i] = used[jj] = found = true
                        break
                    end
                end
                found && break
            end
            found && break
        end
        found || return nothing
    end
    simplify(out)
end

function _harmonic_combine(e::Sym)::Sym
    hs = Sym[]
    _collect_fn!(hs, e, :harmonic)
    length(hs) <= 1 && return _present(e)
    groups = Dict{Tuple{Sym,Sym},Vector{Tuple{Int,Sym}}}()        # (base, order)
    for h in hs
        u = h.args[1]
        c = u.kind == ADD ? Sym(u.num) : ZERO
        (c.kind == NUMBER && _isint(c.num)) || continue
        push!(get!(groups, (expand(u - c), _horder(h)), Tuple{Int,Sym}[]), (_toint(c.num), h))
    end
    subsd = Pair{Sym,Sym}[]
    for ((base, m), list) in groups
        c0 = minimum(first, list)
        h0 = harmonic(base + c0, m)
        for (c, h) in list
            c == c0 && continue
            push!(subsd, h => h0 + _add_many(1 / (base + j)^m for j in (c0 + 1):c))
        end
    end
    _present(isempty(subsd) ? e : subs(e, subsd...))
end
function _collect_fn!(out, e::Sym, name::Symbol)
    e.kind == FN && e.name === name && !any(h -> _eq(h, e), out) && push!(out, e)
    foreach(a -> _collect_fn!(out, a, name), e.args)
    foreach(a -> _collect_fn!(out, a, name), e.exps)
    out
end

# Σ_{k=a}^{b} c/(k + α)^m: harmonic numbers (of order m) for integer shifts, digamma and
# polygamma else
function _hurwitz_finite(c::Sym, α::Sym, m::Int, a::Sym, b::Sym)
    lo, hi = a + α, b + α + 1
    α.kind == NUMBER && _isint(α.num) && return c * (harmonic(b + α, m) - harmonic(a + α - 1, m))
    if m == 1
        return c * (apply_function(:digamma, Sym[hi]) - apply_function(:digamma, Sym[lo]))
    end
    s = (-1)^m / Sym(SymNumber(factorial(big(m - 1))))
    c * s * (apply_function(:polygamma, Sym[Sym(m - 1), lo]) - apply_function(:polygamma, Sym[Sym(m - 1), hi]))
end

# Σ_{k=a}^{∞} Σ c/(k + α)^m: the m = 1 terms converge together only when their
# coefficients add to 0; ζ(m, a + α) for m ≥ 2, exact for an integer shift and even m
function _rational_infinite(parts, a::Sym)
    ones = [(c, α) for (c, α, m) in parts if m == 1]
    total = _add_many(c for (c, _) in ones)
    if !isempty(ones) && !iszero(expand(total)) && !iszero(simplify(total))
        total.kind == NUMBER && return Sym(total.num > N0 ? Inf : -Inf)
        return nothing
    end
    out = ZERO
    # Σ c_i (ψ(∞) - ψ(a + α_i)), the ψ(∞) cancelling; harmonic numbers H(lo - 1) = ψ(lo) + γ
    # only when every lo is a positive integer, so that the γ cancel too (with
    # 1/((k + 1)(2k + 1)), ψ(3/2) beside H(1) would leave a γ/2)
    los = [expand(a + α) for (_, α) in ones]
    allint = all(lo -> lo.kind == NUMBER && _isint(lo.num) && lo.num >= N1, los)
    # integers and half-integers: ψ(n) + γ = H(n - 1), ψ(n + 1/2) + γ = -2log(2) + Σ_{j≤n} 2/(2j - 1)
    halves = all(lo -> lo.kind == NUMBER && _isint(2 * lo.num) && lo.num > N0, los)
    for ((c, _), lo) in zip(ones, los)
        out += allint ? -c * harmonic(lo - 1) : halves ? -c * _digamma_plus_gamma(lo) :
            -c * apply_function(:digamma, Sym[lo])
    end
    for (c, α, m) in parts
        m == 1 && continue
        out += c * _hurwitz_zeta(m, expand(a + α))
    end
    simplify(out)
end

# ψ(q) + γ for q a positive integer or half-integer
function _digamma_plus_gamma(q::Sym)
    _isint(q.num) && return harmonic(q - 1)
    n = _toint(q.num - SymNumber(1 // 2))
    -2log(Sym(2)) + (n == 0 ? ZERO : _add_many(Sym(2) / (2j - 1) for j in 1:n))
end

# ζ(m, q) = Σ_{j≥0} 1/(j + q)^m; for an integer q ≥ 1, ζ(m) - Σ_{j<q} j^-m, with
# ζ(2n) = (-1)^(n+1) B_{2n} (2π)^(2n) / (2 (2n)!)
function _hurwitz_zeta(m::Int, q::Sym)
    if q.kind == NUMBER && _isint(q.num) && q.num >= N1
        z = iseven(m) ? Sym(SymNumber((-1)^(m ÷ 2 + 1) * _bernoulli(m) * big(2)^m // (2 * factorial(big(m))))) * PI^m :
            apply_function(:zeta, Sym[Sym(m)])
        return z - _add_many(Sym(SymNumber(1 // big(j)^m)) for j in 1:(_toint(q.num) - 1))
    end
    apply_function(:zeta, Sym[Sym(m), q])
end

## harmonic numbers

"""
    SymJ.harmonic(n)
    SymJ.harmonic(n, m)

The `n`-th harmonic number `1 + 1/2 + ... + 1/n`, and the generalized one of order `m`,
`1 + 1/2^m + ... + 1/n^m` (`harmonic(n, 1)` is `harmonic(n)`): exact for an integer `n`,
otherwise left as it is. Not exported.
"""
harmonic(n) = apply_function(:harmonic, Sym[Sym(n)])
harmonic(n, m) = apply_function(:harmonic, Sym[Sym(n), Sym(m)])
# (a non-integer n by the analytic continuation: H(n) = ψ(n + 1) + γ, H(n, m) = ζ(m) -
# ζ(m, n + 1); harmonic(3/2) had no value; SymPy #7443)
function _harmonic_float(n, m = 1)
    isinteger(n) && n >= 0 && return sum(1 / Float64(i)^m for i in 1:Int(n); init = 0.0)
    SF = SpecialFunctionsSupport.SF
    isone(m) && return SF.digamma(n + 1) + Base.MathConstants.eulergamma
    SF.zeta(m) - SF.zeta(m, n + 1)
end
register_function!(:harmonic; julia = _harmonic_float,
    eval = args -> begin
        length(args) in (1, 2) || return nothing
        n = args[1]
        m = length(args) == 2 ? args[2] : ONE
        length(args) == 2 && isone(m) && return harmonic(n)
        iszero(n) && return ZERO                     # an empty sum, any order (SymPy #14185)
        (m.kind == NUMBER && _isint(m.num) && m.num >= N1) || return nothing
        (n.kind == NUMBER && _isint(n.num) && n.num >= N0 && _toint(n.num) <= 10_000) || return nothing
        p = _toint(m.num)
        Sym(SymNumber(sum(1 // big(i)^p for i in 1:_toint(n.num); init = big(0) // 1)))
    end)
# the order of a harmonic number, 1 for harmonic(n)
_horder(h::Sym) = length(h.args) == 2 ? h.args[2] : ONE

# Σ_{k≥a} f for f = A/k + Σ βⱼ log(1 + aⱼ/k) (each log's argument (k + aⱼ)/k), A and the
# βⱼ, aⱼ free of k: convergent when A + Σ βⱼaⱼ = 0, and then, from
# Σ_{k≥1} (c/k - log(1 + c/k)) = γc + log Γ(1 + c), the value -Σ βⱼ(γaⱼ + log Γ(1 + aⱼ)),
# γ = -ψ(1), less the terms below a; nothing otherwise
function _log_gamma_sum(f::Sym, k::Sym, a::Sym)::Union{Nothing,Sym}
    (a.kind == NUMBER && _isint(a.num) && a.num >= N1 && a.num <= SymNumber(50)) || return nothing
    e = expand(f)
    terms = e.kind == ADD ? [(Sym(c), t) for (c, t) in zip(e.coefs, e.args)] : [(ONE, e)]
    e.kind == ADD && !iszero(e.num) && return nothing
    A = ZERO
    logs = Tuple{Sym,Sym}[]                          # (β, a)
    for (c, t) in terms
        cc, tt = _split_kfree(c * t, k)
        if tt.kind == FN && tt.name === :log && length(tt.args) == 1
            u = cancel(tt.args[1] * k)
            P = try Poly{Sym}(u, [k]) catch; return nothing end
            (degree(P, k) == 1 && _eq(coeff(u, k, 1), ONE)) || return nothing
            aj = coeff(u, k, 0)
            has(aj, k) && return nothing
            push!(logs, (cc, aj))
        elseif _eq(tt, inv(k))
            A += cc
        else
            return nothing
        end
    end
    isempty(logs) && return nothing
    iszero(simplify(A + _add_many(β * aj for (β, aj) in logs))) || return nothing
    γ = -apply_function(:digamma, Sym[ONE])
    v = -_add_many(β * (γ * aj + apply_function(:loggamma, Sym[1 + aj])) for (β, aj) in logs)
    n0 = _toint(a.num)
    n0 > 1 && (v -= _add_many(subs(f, k => Sym(j)) for j in 1:(n0 - 1)))
    simplify(v)
end

# ±∞ when the terms do not tend to 0 (with a sign) or behave like c/k; nothing when the
# test is not decided (the terms like c/k^p, p > 1: convergent, value unknown)
function _divergence_at_infinity(f::Sym, k::Sym, assume)
    L = try limit(f, k => Inf; assume) catch err; err isa InterruptException && rethrow(); return nothing end
    L isa Sym || return nothing
    if _infinite(L)
        return L
    elseif !_hassymbol(L) && !iszero(L)
        v = N(L)
        v isa Real || return nothing
        return Sym(v > 0 ? Inf : -Inf)
    elseif !iszero(L)
        return nothing
    end
    c = try limit(k * f, k => Inf; assume) catch err; err isa InterruptException && rethrow(); return nothing end
    (c isa Sym && !_hassymbol(c) && !iszero(c)) || return nothing
    v = _infinite(c) ? (Float64(c.num) > 0 ? 1.0 : -1.0) : N(c)
    v isa Real || return nothing
    Sym(v > 0 ? Inf : -Inf)
end

# R for f = (-1)^k R(k) with R rational in k (and free of other powers in k); else nothing
function _alternating_part(f::Sym, k::Sym)
    f.kind == MUL || return nothing
    i = findfirst(((b, p),) -> _eq(b, MINUS_ONE) && (_eq(p, k) || _eq(p, -k)), collect(zip(f.args, f.exps)))   # ((-1)^(-k) = (-1)^k)
    i === nothing && return nothing
    R = Sym(f.num) * prod((b^p for (m, (b, p)) in enumerate(zip(f.args, f.exps)) if m != i); init = ONE)
    n, d = numer_denom(cancel(R))
    (_ispolyin(n, [k]) && _ispolyin(d, [k]) && has(d, k)) || return nothing
    R
end

# f = piecewise(k = c => v1, rest…) with c free of k: (c, v1, the rest as a piecewise)
function _point_piece(f::Sym, k::Sym)
    # a factor of a product: g piecewise(…) as piecewise(… => g v)
    if f.kind == MUL
        i = findfirst(j -> f.args[j].kind == FN && f.args[j].name === :piecewise && _isone(f.exps[j]), eachindex(f.args))
        i === nothing && return nothing
        pw = f.args[i]
        g = f / pw
        r = _point_piece(pw, k)
        r === nothing && return nothing
        c, v1, rest = r
        return (c, v1 * subs(g, k => c), rest * g)
    end
    (f.kind == FN && f.name === :piecewise && length(f.args) >= 4) || return nothing
    c1, v1 = f.args[1], f.args[2]
    # k ≠ c => v, else w: the point piece second (SymPy #16532)
    if length(f.args) == 4 && f.args[3] == ONE && c1.kind == FN && get(_COND_RELS, c1.name, nothing) === :ne
        return _point_piece(apply_function(:piecewise, Sym[apply_function(:Eq, c1.args), f.args[4], ONE, v1]), k)
    end
    (c1.kind == FN && get(_COND_RELS, c1.name, nothing) === :eq) || return nothing
    q = _relation_of(c1)
    d = expand(q.lhs - q.rhs)
    co = coeff(d, k, 1)
    (has(co, k) || iszero(co) || has(expand(d - co * k), k)) && return nothing
    c = cancel(-(d - co * k) / co)
    has(v1, k) && (v1 = subs(v1, k => c))
    rest = length(f.args) == 4 && f.args[3] == ONE ? f.args[4] : apply_function(:piecewise, f.args[3:end])
    (c, v1, rest)
end


