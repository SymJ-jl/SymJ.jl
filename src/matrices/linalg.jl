# Linear algebra for matrices of expressions: det, inv, lu, \, rref, rank, nullspace,
# eigvals, eigvecs, eigen, qr, the Jordan form, exp, sin, cos and A^n.
#
# Julia's generic routines pivot by comparing magnitudes (abs(a) > abs(b)), which has no
# meaning for expressions. These eliminate exactly instead, over a field with an exact
# zero test, pivoting on the first nonzero entry:
#   - numbers: SymNumber (exact rationals);
#   - polynomials (det): fraction-free Bareiss elimination over Poly{SymNumber}, every
#     division exact, no gcds;
#   - otherwise: RatFun, rational functions in the atoms of the entries (x, sin(x),
#     sqrt(2), parameters), whose canonical form makes the zero test exact (as for linear
#     systems, see linsolve.jl).
# Results are converted back to Syms in lowest terms.

# An entry of a matrix with algebraic constants (sqrt(33), im): a Sym, normalized after
# each operation (expanded, radicals combined, denominators rationalized), so that the
# canonical form decides zero exactly. As rational functions, such constants would be
# independent atoms, and sqrt(33)^2 - 33 would not be zero.
struct _AlgF
    v::Sym
end
_algnorm(e::Sym) = (_check_deadline(); expand(simplify_radicals(simplify_powers(expand(e)))))
Base.:+(a::_AlgF, b::_AlgF) = _AlgF(_algnorm(a.v + b.v))
Base.:-(a::_AlgF, b::_AlgF) = _AlgF(_algnorm(a.v - b.v))
Base.:-(a::_AlgF) = _AlgF(-a.v)
Base.:*(a::_AlgF, b::_AlgF) = _AlgF(_algnorm(a.v * b.v))
Base.inv(a::_AlgF) = _AlgF(_algnorm(cancel(1 / a.v)))
# (a constant clearly nonzero numerically is not 0: cancel on Cardano's nested cube roots,
# for each pivot of an eigenvector system, took minutes; SymPy #16245)
# (and a constant is decided by its value at rising precision, _const_zero, without cancel)
function Base.iszero(a::_AlgF)
    iszero(a.v) && return true
    _hassymbol(a.v) || return !_clearly_nonzero(a.v) && _const_zero(a.v)
    iszero(cancel(a.v))
end
function _clearly_nonzero(e::Sym)
    _hassymbol(e) && return false
    v = try _evalc(e) catch; return false end
    isfinite(v) && abs(v) > 1e-6
end
# a constant in nested radicals that is 0 though the forms do not cancel
# (√((3+√5)/2) against (1+√5)/2·…; SymPy #22604). Its value at 512 bits must be tiny,
# and tiny alone is not zero (exp(-300), erf(30) - 1, (√2 - 1)^300 are not; SymPy
# #17450): a product or power is 0 only when a factor is, and a sum only when its value
# stays at the rounding level of its terms as the precision grows, where a true value
# settles.
function _const_zero(e::Sym)
    (_hassymbol(e) || !_isexactex(e)) && return false
    w = _bigvalue(e, 512)
    (w !== nothing && abs(w) < big(10.0)^-100) || return false
    _const_zero_form(e)
end
function _const_zero_form(e::Sym)
    k = e.kind
    k == NUMBER && return iszero(e.num)
    k == MUL && return any(i -> _positive_number(e.exps[i]) && _const_zero(e.args[i]), eachindex(e.args))
    k == POW && return _positive_number(e.args[2]) && _const_zero(e.args[1])
    k == FN && e.name === :exp && return false
    for p in (1024, 2048, 4096)
        v = _bigvalue(e, p)
        v === nothing && return false
        s = _term_scale(e, p)
        s === nothing && return false
        abs(v) > s * big(2.0)^(64 - p) && return false        # above rounding: a value
    end
    true
end
_positive_number(x::Sym) = x.kind == NUMBER && x.num > N0
# the size of a sum's largest term (rounding in the sum is relative to it); 1 otherwise
function _term_scale(e::Sym, p::Int)::Union{Nothing,BigFloat}
    e.kind == ADD || return big(1.0)
    s = abs(_leaf(e.num, BigFloat))
    for (t, c) in zip(e.args, e.coefs)
        v = _bigvalue(t, p)
        v === nothing && return nothing
        s = max(s, abs(v) * abs(_leaf(c, BigFloat)))
    end
    max(s, big(2.0)^(-p))
end
Base.zero(::Type{_AlgF}) = _AlgF(ZERO)
Base.one(::Type{_AlgF}) = _AlgF(ONE)
Base.zero(::_AlgF) = _AlgF(ZERO)
Base.one(::_AlgF) = _AlgF(ONE)

_has_algebraic(e::Sym) = _isalgebraic_atom(e) || any(_has_algebraic, e.args) ||
    (e.kind == MUL && any(i -> _isalgebraic_atom(_mkpow(e.args[i], e.exps[i])), eachindex(e.args)))
Sym(a::_AlgF) = a.v

# an atom that is algebraic over the others: a radical (sqrt(2), im, sqrt(-t^2)), whose
# powers reduce in the canonical form
_isalgebraic_atom(a::Sym) = a.kind == POW && a.args[2].kind == NUMBER && isexact(a.args[2].num) &&
    !isone(_denominator(a.args[2].num))

# the entries over a field: (matrix, back) with back converting an entry to a Sym
function _field_matrix(A::AbstractMatrix)
    S = Sym[Sym(a) for a in A]
    all(e -> e.kind == NUMBER, S) && return map(e -> e.num, S), Sym      # floating point too
    # complex floating point numbers and no symbols: as ComplexF64 values (1.0 + 1.0im, a
    # sum, was taken for a symbolic entry and refused; SymPy #8639)
    if !any(_hassymbol, S) && any(e -> !_isexactex(e), S)
        vs = try map(e -> ComplexF64(N(e)), S) catch err; err isa Union{ArgumentError,InexactError,MethodError} || rethrow(); nothing end
        vs === nothing || return vs, (a -> (z = ComplexF64(a); iszero(imag(z)) ? Sym(real(z)) : Sym(z)))
    end
    # floating point numbers with symbols: over the rationals they stand for, the
    # results' numbers floats again (inv([x-0.3 -0.06; -0.2 x-0.5]); SymPy #26271)
    if any(e -> !_isexactex(e), S) && any(_hassymbol, S)
        X = Sym[_exactfloats(e; short = true) for e in S]
        if all(_isexactex, X)
            M, back = _field_matrix(reshape(X, size(S)))
            return M, (a -> _floatify(back(a)))
        end
    end
    atoms = Set{Sym}()
    for e in S
        n, d = numer_denom(e)
        (_poly_atoms!(atoms, n) && _poly_atoms!(atoms, d)) ||
            throw(ArgumentError("matrix entries with floating point numbers together with symbols are not supported"))
    end
    any(_isalgebraic_atom, atoms) && return map(e -> _AlgF(_algnorm(e)), S), (a -> cancel(a.v))
    gens0 = sort!(collect(atoms); lt = _lt)
    gens = isempty(gens0) ? Sym[Sym(:_linalg)] : gens0     # constants such as sqrt(2) only
    rf(e) = (nd = numer_denom(e); _ratfun(Poly{SymNumber}(nd[1], gens), Poly{SymNumber}(nd[2], gens)))
    map(rf, S), _from_ratfun
end

# a RatFun as a Sym, the denominator's first term positive (d/(a*d - b*c), not
# -d/(-a*d + b*c))
function _from_ratfun(r::RatFun)
    _ispoly(r) && return Sym(r.num)
    n, d = Sym(r.num), Sym(r.den)
    if d.kind == ADD && !isempty(d.coefs) && d.coefs[1] < N0
        n, d = -n, -d
    end
    n / d
end

# all entries polynomials with numeric denominators: the polynomial matrix, else nothing
function _poly_matrix(A::AbstractMatrix; algebraic::Bool = false)
    S = Sym[Sym(a) for a in A]
    atoms = Set{Sym}()
    for e in S
        _hassymbol(numer_denom(e)[2]) && return nothing      # 1/x is not a polynomial atom
        _poly_atoms!(atoms, e) || return nothing
    end
    isempty(atoms) && return nothing
    # sqrt(2)^2 is not an atom squared: only for polynomial identities (determinants),
    # with the atoms' relations applied when they are turned back into expressions
    algebraic || any(_isalgebraic_atom, atoms) && return nothing
    gens = sort!(collect(atoms); lt = _lt)
    map(e -> Poly{SymNumber}(e, gens), S)
end

_square(A) = (n = LinearAlgebra.checksquare(A); n)

# the identity: A - I and A + 2I for matrices of expressions (as for numbers, x + J.λ).
# A symbolic multiple of I cannot be a UniformScaling (whose scale is a Number): λ*I(n)
# is the diagonal matrix instead.
Base.:+(x::Sym, J::LinearAlgebra.UniformScaling) = x + J.λ
Base.:+(J::LinearAlgebra.UniformScaling, x::Sym) = J.λ + x
Base.:-(x::Sym, J::LinearAlgebra.UniformScaling) = x - J.λ
Base.:-(J::LinearAlgebra.UniformScaling, x::Sym) = J.λ - x
Base.:*(x::Sym, ::LinearAlgebra.UniformScaling) = throw(ArgumentError(
    "a symbolic multiple of I is not a UniformScaling (whose scale must be a Number); use $x*I(n), the n×n diagonal matrix"))
Base.:*(J::LinearAlgebra.UniformScaling, x::Sym) = x * J

# an expression times an array, elementwise (for numbers Base does this; a Sym is not a
# Number): 2x*A, A/x, λ*I(n)
Base.:*(x::Sym, A::AbstractArray) = broadcast(*, x, A)
Base.:*(A::AbstractArray, x::Sym) = broadcast(*, A, x)
Base.:/(A::AbstractArray, x::Sym) = broadcast(/, A, x)

"""
    det(A::AbstractMatrix{Sym})

The determinant of a matrix of expressions, exactly: fraction-free (Bareiss) elimination
when the entries are polynomials, Gaussian elimination over rational functions in the
entries' atoms otherwise, pivoting on the first nonzero entry. The result is in lowest
terms.

```julia
det([a b; c d])                  # a*d - b*c
det([x 1; 1 x])                  # x^2 - 1
```
"""
# A matrix of numbers with a floating point entry, as a Julia matrix of its values
# (Float64, ComplexF64, or BigFloat ones), else nothing. Such a matrix is factored as
# Julia factors numbers, pivoting by magnitude: exact elimination pivots on the first
# nonzero entry, and a tiny float pivot (1e-17) left the rest to cancel, so det was 0 and
# inv wrong (SymPy #11549, #10780).
function _float_numeric(A::AbstractMatrix; need_float::Bool = true)
    isempty(A) && return nothing
    need_float && (any(e -> !_isexactex(Sym(e)), A) || return nothing)
    any(e -> _hassymbol(Sym(e)), A) && return nothing
    vals = Any[]
    for e in A
        v = try N(Sym(e)) catch; return nothing end
        v isa Number && isfinite(v) || return nothing
        push!(vals, v)
    end
    T = mapreduce(typeof, promote_type, vals)
    T <: Union{AbstractFloat,Complex{<:AbstractFloat}} || (T = promote_type(T, Float64))
    reshape(T[v for v in vals], size(A))
end

function LinearAlgebra.det(A::AbstractMatrix{Sym})
    n = _square(A)
    n == 0 && return ONE
    F = _float_numeric(A)
    F === nothing || return Sym(LinearAlgebra.det(F))
    # the polynomials built inside, so that a wider exponent packing applies on a retry
    # (radicals and im as generators too: a determinant is a polynomial identity, the
    # relations applied when it is an expression again; over the field they generate it
    # took minutes for a 4 × 4 Hamiltonian with im; SymPy #23408)
    d = _with_widening(B -> (P = _poly_matrix(B; algebraic = true); P === nothing ? nothing : Sym(_bareiss_det(P))), A)
    d === nothing || return expand(d)
    # rational entries: each row times the lcm of its denominators, det(D A) / det(D)
    S, Ls = _rows_cleared_factors(A)
    if !all(isone, Ls)
        d = _with_widening(B -> (P = _poly_matrix(B; algebraic = true); P === nothing ? nothing : Sym(_bareiss_det(P))), S)
        d === nothing || return cancel(expand(d) / prod(Ls))
    end
    M, back = _field_matrix(A)
    back(_elim_det(M))
end

# Bareiss: M[i,j] <- (M[k,k] M[i,j] - M[i,k] M[k,j]) / prev, an exact division
function _bareiss_det(M::Matrix)
    n = size(M, 1)
    M = copy(M)
    sgn = 1
    prev = one(M[1, 1])
    for k in 1:(n - 1)
        if iszero(M[k, k])
            p = findfirst(i -> !iszero(M[i, k]), (k + 1):n)
            p === nothing && return zero(M[1, 1])
            p += k
            M[k, :], M[p, :] = M[p, :], M[k, :]
            sgn = -sgn
        end
        for i in (k + 1):n
            _check_deadline()
            for j in (k + 1):n
                M[i, j] = divexact(M[k, k] * M[i, j] - M[i, k] * M[k, j], prev)
            end
        end
        prev = M[k, k]
    end
    sgn == 1 ? M[n, n] : -M[n, n]
end

# Gaussian elimination over a field: the product of the pivots, with the swaps' sign
function _elim_det(M::Matrix)
    n = size(M, 1)
    M = copy(M)
    d = one(M[1, 1])
    for k in 1:n
        p = findfirst(i -> !iszero(M[i, k]), k:n)
        p === nothing && return zero(M[1, 1])
        p += k - 1
        if p != k
            M[k, :], M[p, :] = M[p, :], M[k, :]
            d = -d
        end
        _check_deadline()
        d *= M[k, k]
        piv = inv(M[k, k])
        for i in (k + 1):n
            _check_deadline()
            iszero(M[i, k]) && continue
            f = M[i, k] * piv
            for j in (k + 1):n
                M[i, j] -= f * M[k, j]
            end
        end
    end
    d
end

"""
    inv(A::AbstractMatrix{Sym})

The inverse of a matrix of expressions, exactly, by Gauss–Jordan elimination over
rational functions in the entries' atoms (exact rationals for numbers). A singular
matrix throws a `LinearAlgebra.SingularException`.

```julia
inv([a b; c d])                  # [d -b; -c a] / (a*d - b*c)
```
"""
Base.inv(A::StridedMatrix{Sym}) = _inv(A)       # (more specific than LinearAlgebra's)
Base.inv(A::AbstractMatrix{Sym}) = _inv(A)
function _inv(A::AbstractMatrix{Sym})
    n = _square(A)
    F = _float_numeric(A)
    F === nothing || return Sym.(inv(F))
    # polynomial entries: the adjugate, fraction-free (over rational functions, minutes
    # for a sparse 12 × 12 in five symbols; SymPy #14694)
    R = _with_widening(B -> (P = _poly_matrix(B); P === nothing ? nothing : _adjugate_inv(P)), A)
    R === nothing || return R
    # rational entries: A \ I, its rows cleared of denominators
    if any(e -> _hassymbol(numer_denom(Sym(e))[2]), A)
        r = _cramer_sym(hcat(A, Matrix{Sym}(LinearAlgebra.I(n))), n)
        r === nothing || return r[1]
    end
    _inv_field(A)
end

# inv(A) = adj(A) / det(A), both from one fraction-free Gauss–Jordan elimination of [A I]
# (the n² cofactors as determinants took n² eliminations)
function _adjugate_inv(P::Matrix)
    n = size(P, 1)
    T = eltype(P)
    r = _bareiss_jordan(hcat(P, T[i == j ? one(P[1, 1]) : zero(P[1, 1]) for i in 1:n, j in 1:n]), n)
    r === nothing && throw(LinearAlgebra.SingularException(n))
    D, X, ds = r
    Ds = Sym(D)
    # (0 by sin² + cos² = 1 too: inv divided by sin²x + cos²x - 1; SymPy #10120)
    _circ_nonzero(Ds) || throw(LinearAlgebra.SingularException(n))
    n == 1 && return Sym[1 / Ds;;]
    _bareiss_quotients(X, ds)
end

# M with each row times the lcm of the denominators in it (M itself when none, or when
# a denominator is not a polynomial with numeric coefficients)
# (M with its rows cleared of denominators, the factor each row was multiplied by)
function _rows_cleared_factors(M::AbstractMatrix)
    S = Sym[Sym(a) for a in M]
    Ls = fill(ONE, size(S, 1))
    for i in axes(S, 1)
        L = ONE
        for e in S[i, :]
            d = numer_denom(e)[2]
            _hassymbol(d) || continue
            L = try lcm(L, d) catch err; err isa ArgumentError || rethrow(); return S, fill(ONE, size(S, 1)) end
        end
        if !isone(L)
            S[i, :] = Sym[cancel(e * L) for e in S[i, :]]
            Ls[i] = L
        end
    end
    S, Ls
end

function _rows_cleared(M::AbstractMatrix)
    S = Sym[Sym(a) for a in M]
    any(e -> _hassymbol(numer_denom(e)[2]), S) || return S
    for i in axes(S, 1)
        L = ONE
        for e in S[i, :]
            d = numer_denom(e)[2]
            _hassymbol(d) || continue
            L = try lcm(L, d) catch err; err isa ArgumentError || rethrow(); return S end
        end
        isone(L) || (S[i, :] = Sym[cancel(e * L) for e in S[i, :]])
    end
    S
end

# (A \ B, det A) for M = [A B] of expressions, A n × n, by Cramer's rule: its rows
# cleared of denominators, then the entries as polynomials in their atoms. Algebraic
# atoms (√2, im) are generators too: determinants are polynomial identities, true with
# the atoms' values put back, provided det A is not 0 with them. nothing when A is
# singular, or the entries are not polynomials in atoms.
function _cramer_sym(M::AbstractMatrix, n::Int)
    _with_widening(_rows_cleared(M)) do B
        P = _poly_matrix(B; algebraic = true)
        P === nothing && return nothing
        r = _bareiss_jordan(P, n)
        r === nothing && return nothing
        D, X, ds = r
        Ds = expand(Sym(D))
        # (radicals: zero once they are merged, √6√11 - √2√33)
        (iszero(Ds) || (_has_algebraic(Ds) && iszero(_algnorm(Ds)))) && return nothing
        # (0 by sin² + cos² = 1: no unique solution; SymPy #10120)
        _circ_nonzero(Ds) || return nothing
        (_bareiss_quotients(X, ds), Ds)
    end
end

# fraction-free Gauss–Jordan (Bareiss) of P = [A B], polynomials, A n × n: (det A, X, ds)
# with A⁻¹ B = X[i, :] / ds[i] row by row, polynomials, or nothing when A is singular. Each step divides exactly
# by the previous pivot, so the entries stay minors of P and no gcd is taken. One
# elimination for all of A \ B: Cramer's rule, a determinant for each unknown, took n
# times as long, and Gauss–Jordan over rational functions spent minutes in gcds (an
# 18-equation chain in 28 parameters; SymPy #14694).
# (a row with 0 in the pivot column is only scaled, by piv/prev, and over consecutive
# such steps the factors telescope: its true values are the stored ones times
# pivs[k] / pivs[s], s the step they are current at, brought up to date when the row is
# next used; scaled at every step, half the work and memory of the 18-equation chain.
# At the end row i is left as of its step s, over pivs[s] rather than over det A: scaled
# up to det A, the chain's solutions took half a gigabyte more.)
function _bareiss_jordan(P::Matrix, n::Int)
    M = copy(P)
    m = size(M, 2)
    sgn = 1
    pivs = [one(M[1, 1])]                 # pivs[k + 1]: the pivot of step k (step 0: 1)
    stamp = zeros(Int, n)                 # row i is current as of step stamp[i]
    # row i as of step t, its columns from c on
    function current!(i, t, c)
        s = stamp[i]
        s == t && return
        for j in c:m
            iszero(M[i, j]) && continue
            a = M[i, j] * pivs[t + 1]
            M[i, j] = isone(pivs[s + 1]) ? a : divexact(a, pivs[s + 1])
        end
        stamp[i] = t
    end
    for k in 1:n
        if iszero(M[k, k])
            p = findfirst(i -> !iszero(M[i, k]), (k + 1):n)
            p === nothing && return nothing
            p += k
            M[k, :], M[p, :] = M[p, :], M[k, :]
            stamp[k], stamp[p] = stamp[p], stamp[k]
            sgn = -sgn
        end
        current!(k, k - 1, k)
        piv = M[k, k]
        prev = pivs[k]
        for i in 1:n
            (i == k || iszero(M[i, k])) && continue
            current!(i, k - 1, k)
            f = M[i, k]
            # (the columns before k are 0 off the diagonal, and the diagonal is not needed)
            for j in (k + 1):m
                a = piv * M[i, j] - f * M[k, j]
                M[i, j] = isone(prev) ? a : divexact(a, prev)
            end
            M[i, k] = zero(f)
            stamp[i] = k
        end
        stamp[k] = k
        push!(pivs, piv)
    end
    D = pivs[n + 1]
    (sgn == 1 ? D : -D, M[:, (n + 1):m], [pivs[stamp[i] + 1] for i in 1:n])
end

# the quotients X[i, j] / ds[i] in lowest terms, a reducer for each distinct divisor
function _bareiss_quotients(X::Matrix, ds::Vector)
    reds = Dict{Int,Any}()
    R = Matrix{Sym}(undef, size(X))
    for i in axes(X, 1)
        k = something(findfirst(d -> d == ds[i], ds), i)
        red = get!(() -> _QuotientReducer(ds[i]), reds, k)
        for j in axes(X, 2)
            R[i, j] = red(X[i, j])
        end
    end
    R
end

# N/D in lowest terms for a fixed denominator D. Tiny ones through cancel, as are those
# whose gcd with D is a monomial (found quickly); for others with a larger common
# factor, a gcd of many-variable polynomials could take minutes, so D is factored once
# and N divided by its factors in turn.
mutable struct _QuotientReducer{P}
    D::P
    Ds::Sym
    factors::Union{Nothing,Vector}
end
_QuotientReducer(D) = _QuotientReducer(D, Sym(D), nothing)
const _CANCEL_MAX_WORK = 400            # terms of N times terms of D

function (r::_QuotientReducer)(N)
    iszero(N) && return ZERO
    length(N.monos) * length(r.D.monos) <= _CANCEL_MAX_WORK && return _cancel_sign(Sym(N), r.Ds)
    a, b = _primitive(_integer_scaled(N)), _primitive(_integer_scaled(r.D))
    _gcd_monomial(a, b) === nothing || return _cancel_sign(Sym(N), r.Ds)
    if r.factors === nothing
        _, fs = factor(r.D)
        r.factors = [f => m for (f, m) in fs if !_isconstpoly(f)]
    end
    D = r.D
    for (f, m) in r.factors
        for _ in 1:m
            _may_divide(N, f) || break
            ok, q = divides(N, f)
            ok || break
            N, D = q, divexact(D, f)
        end
    end
    g = _rat_content(N, D)
    n, d = Sym(N) / g, Sym(D) / g
    _from_ratfun_sym(expand(n), expand(d))
end
_isconstpoly(f) = all(m -> m == 0, f.monos)
# the gcd of the coefficients of N and D, as a Sym number
function _rat_content(N, D)
    cs = Rational{BigInt}[Rational{BigInt}(_numerator(c), _denominator(c)) for c in [N.coefs; D.coefs]]
    Sym(SymNumber(reduce(gcd, cs)))
end

_cancel_sign(n::Sym, d::Sym) = (q = cancel(n / d); nd = numer_denom(q); _from_ratfun_sym(nd[1], nd[2]))
function _from_ratfun_sym(n::Sym, d::Sym)
    if d.kind == ADD && !isempty(d.coefs) && d.coefs[1] < N0
        n, d = -n, -d
    end
    n / d
end

# a pivot candidate: nonzero in the field, and, with trigonometric or hyperbolic
# functions among its atoms, not 0 by their identities (sin² + cos² - 1 is a nonzero
# rational function in sin and cos; lu took it as a pivot and L divided by it; SymPy #11905)
function _pivot_ok(x, back)
    iszero(x) && return false
    x isa SymNumber && return true
    e = back(x)
    e isa Sym || return true
    _circ_nonzero(e)
end
# false when e, with trigonometric or hyperbolic functions, is 0 by their identities
_circ_nonzero(e::Sym)::Bool = !_has_fn(e, _CIRCFNS) || !iszero(simplify(e))

function _inv_field(A::AbstractMatrix{Sym})
    n = _square(A)
    M, back = _field_matrix(A)
    T = eltype(M)
    R = Matrix{T}(undef, n, n)
    for i in 1:n, j in 1:n
        R[i, j] = i == j ? one(T) : zero(T)
    end
    for k in 1:n
        p = findfirst(i -> _pivot_ok(M[i, k], back), k:n)
        p === nothing && throw(LinearAlgebra.SingularException(k))
        p += k - 1
        if p != k
            M[k, :], M[p, :] = M[p, :], M[k, :]
            R[k, :], R[p, :] = R[p, :], R[k, :]
        end
        piv = inv(M[k, k])
        for j in 1:n                      # (loops: a RatFun is not a broadcasting scalar)
            M[k, j] *= piv
            R[k, j] *= piv
        end
        for i in 1:n
            (i == k || iszero(M[i, k])) && continue
            f = M[i, k]
            for j in 1:n
                M[i, j] -= f * M[k, j]
                R[i, j] -= f * R[k, j]
            end
        end
    end
    Sym[back(r) for r in R]
end

"""
    lu(A::AbstractMatrix{Sym}; check = true)

The LU factorization of a matrix of expressions, `A[p, :] == L * U`, as a
`LinearAlgebra.LU`: computed exactly over rational functions in the entries' atoms,
pivoting on the first nonzero entry of each column (there is no magnitude to compare).
`F.L`, `F.U`, `F.p`, `det(F)` and `F \\ b` work as usual. A singular matrix throws a
`LinearAlgebra.SingularException` unless `check = false`; `NoPivot()` factors without
row exchanges.
"""
function LinearAlgebra.lu(A::AbstractMatrix{Sym}, pivot::Union{LinearAlgebra.RowMaximum,LinearAlgebra.RowNonZero,LinearAlgebra.NoPivot} = LinearAlgebra.RowNonZero();
                          check::Bool = true, allowsingular::Bool = false)
    m, n = size(A)
    F = pivot isa LinearAlgebra.NoPivot ? nothing : _float_numeric(A)
    if F !== nothing
        G = LinearAlgebra.lu(F, LinearAlgebra.RowMaximum(); check, allowsingular)
        return LinearAlgebra.LU{Sym,Matrix{Sym},Vector{Int}}(Sym.(G.factors), G.ipiv, G.info)
    end
    M, back = _field_matrix(A)
    ipiv = collect(1:min(m, n))
    info = 0
    for k in 1:min(m, n)
        p = pivot isa LinearAlgebra.NoPivot ? (iszero(M[k, k]) ? nothing : k) :
            (q = findfirst(i -> _pivot_ok(M[i, k], back), k:m); q === nothing ? nothing : q + k - 1)
        if p === nothing
            info == 0 && (info = k)
            continue
        end
        ipiv[k] = p
        if p != k
            M[k, :], M[p, :] = M[p, :], M[k, :]
        end
        piv = inv(M[k, k])
        for i in (k + 1):m
            iszero(M[i, k]) && continue
            M[i, k] *= piv
            f = M[i, k]
            for j in (k + 1):n
                M[i, j] -= f * M[k, j]
            end
        end
    end
    check && info > 0 && !allowsingular && throw(LinearAlgebra.SingularException(info))
    LinearAlgebra.LU{Sym,Matrix{Sym},Vector{Int}}(Sym[back(e) for e in M], ipiv, LinearAlgebra.BlasInt(info))
end

# A \ b exactly, through the LU factorization (Julia's generic `\` would pivot by
# comparing magnitudes)
function Base.:\(A::AbstractMatrix{Sym}, b::AbstractVecOrMat)
    # non-square, as Julia's \ for numbers: the least squares solution (more rows) or the
    # one of least norm (more columns), exactly, through the normal equations; a
    # consistent system's solution (SymPy #14548). Rank deficient: SingularException.
    if size(A, 1) > size(A, 2)
        Ah = adjoint(A)
        return Matrix{Sym}(Ah * A) \ (Ah * b)
    elseif size(A, 1) < size(A, 2)
        Ah = adjoint(A)
        return Ah * (Matrix{Sym}(A * Ah) \ b)
    end
    F = _float_numeric(A)
    if F !== nothing && (Fb = _float_numeric(b isa AbstractVector ? reshape(b, :, 1) : b; need_float = false)) !== nothing
        X = Sym.(F \ (b isa AbstractVector ? vec(Fb) : Fb))
        return X
    end
    # polynomial entries: Cramer's rule, by fraction-free elimination (Bareiss); the
    # rational functions of Gauss–Jordan took a gcd at every step (SymPy #25302, #24679,
    # #14694)
    # (rational entries: each row of [A b] times the lcm of its denominators first, which
    # leaves the solution as it is; SymPy #25009)
    r = _cramer_sym(hcat(A, b), size(A, 1))
    r === nothing || return b isa AbstractVector ? vec(r[1]) : r[1]
    M, back = _field_matrix(hcat(A, b))
    n = size(A, 1)
    k = size(M, 2) - n
    for c in 1:n
        p = findfirst(i -> _pivot_ok(M[i, c], back), c:n)
        p === nothing && throw(LinearAlgebra.SingularException(c))
        p += c - 1
        p != c && ((M[c, :], M[p, :]) = (M[p, :], M[c, :]))
        piv = inv(M[c, c])
        for j in 1:size(M, 2)
            M[c, j] *= piv
        end
        for i in 1:n
            (i == c || iszero(M[i, c])) && continue
            f = M[i, c]
            for j in 1:size(M, 2)
                M[i, j] -= f * M[c, j]
            end
        end
    end
    X = Sym[back(M[i, n + j]) for i in 1:n, j in 1:k]
    b isa AbstractVector ? vec(X) : X
end

## row reduction, rank, null space

# reduced row echelon form over the field: (R, pivot columns)
function _rref_field(A::AbstractMatrix)
    # exponentials of rational multiples of one u (and cosh, sinh, tanh of them): powers
    # of w = exp(u/N), so the relations among them are seen (exp(±q) with cosh(q/3);
    # SymPy #23531), w put back after
    E2, wback = _exp_powers(A)
    if wback !== nothing
        R, piv = _rref_field(E2)
        return Sym[simplify(subs(e, wback...)) for e in R], piv
    end
    M, back = _field_matrix(A)
    m, n = size(M)
    r = 1
    pivots = Int[]
    # floating-point numbers: the largest pivot, and entries at rounding level are 0 (a
    # singular float matrix reduced to the identity, rank 3 for rank 2; SymPy #17218)
    fl = eltype(M) <: SymNumber && any(t -> !isexact(t), M)
    tol = fl ? 64 * max(m, n) * eps(Float64) * maximum(t -> abs(Float64(t)), M; init = 0.0) : 0.0
    for c in 1:n
        r > m && break
        if fl
            p = argmax(i -> abs(Float64(M[i, c])), r:m)
            if abs(Float64(M[p, c])) <= tol
                for i in r:m
                    M[i, c] = zero(M[i, c])
                end
                continue
            end
        else
            # (not 0 by trigonometric identities either: rref of [1 1; 1 sin²+cos²] was
            # the identity; SymPy #10120)
            p = findfirst(i -> _pivot_ok(M[i, c], back), r:m)
            if p === nothing
                for i in r:m
                    M[i, c] = zero(M[i, c])
                end
                continue
            end
            p += r - 1
        end
        p != r && ((M[r, :], M[p, :]) = (M[p, :], M[r, :]))
        piv = inv(M[r, c])
        for j in 1:n
            M[r, j] *= piv
        end
        # (in floating point x·(1/x) can be 0.9999999999999999: the pivot is 1; SymPy #4227)
        fl && (M[r, c] = SymNumber(1.0))
        for i in 1:m
            (i == r || iszero(M[i, c])) && continue
            f = M[i, c]
            for j in 1:n
                M[i, j] -= f * M[r, j]
            end
            fl && (M[i, c] = zero(M[i, c]))
        end
        push!(pivots, c)
        r += 1
    end
    Sym[back(e) for e in M], pivots
end

# (A with its exponentials as powers of new symbols, the substitutions back), or (A, nothing)
# when there are no two exponentials of rational multiples of one argument
function _exp_powers(A::AbstractMatrix)
    S = Sym[Sym(a) for a in A]
    hyp = (sinh, cosh, tanh, coth, sech, csch)
    trig = (sin, cos, tan, cot, sec, csc)
    tnames = (:sin, :cos, :tan, :cot, :sec, :csc)
    any(e -> _has_fn(e, (:sinh, :cosh, :tanh, :coth, :sech, :csch)) || _has_epow(e) || _has_fn(e, tnames), S) || return S, nothing
    X = Sym[_has_fn(e, (:sinh, :cosh, :tanh, :coth, :sech, :csch)) ? rewrite(e, hyp => exp) : e for e in S]
    # trigonometric functions of linear combinations as exp(i u): cos(x/4 + y/4) and
    # cos(x/4 - y/4) are related through exp(ix/4), exp(iy/4), which a rank must see (a
    # singular 4×4 of such cosines had rank 4 and an empty null space; SymPy #15585). Only
    # when two arguments share an atom
    if any(e -> _has_fn(e, tnames), X) && _trig_args_related(X, tnames)
        X = Sym[_has_fn(e, tnames) ? expand(rewrite(e, trig => exp)) : e for e in X]
    end
    # the exponents as sums of c u with c rational (exp(a + b) is exp(a) exp(b): with a + b
    # its own atom, a zero pivot was taken; SymPy #17130), each u a generator
    groups = Dict{Sym,Vector{Rational{BigInt}}}()
    multi = Ref(false)
    for e in X
        _replace_walk(e) do t
            if t.kind == POW && t.args[1] === E
                ts, _ = _exp_terms(t.args[2])
                length(ts) > 1 && (multi[] = true)
                for (u, c) in ts
                    push!(get!(groups, u, Rational{BigInt}[]), c)
                end
            end
            nothing
        end
    end
    # (also a product holding e as a base: exp(q)^k is E^(kq) as built)
    multi[] || any(v -> length(unique(abs.(v))) >= 2 || any(c -> !isone(abs(c)), v), values(groups)) || return S, nothing
    ws = Dict{Sym,Tuple{Sym,BigInt}}()
    for (u, cs) in groups
        ws[u] = (Sym(Symbol("_expw", length(ws) + 1)), reduce(lcm, (denominator(c) for c in cs); init = big(1)))
    end
    to_w(e) = _replace_walk(e) do t
        t.kind == POW && t.args[1] === E || return nothing
        ts, rest = _exp_terms(t.args[2])
        all(((u, _),) -> haskey(ws, u), ts) || return nothing
        out = iszero(rest) ? ONE : exp(rest)
        for (u, c) in ts
            w, N = ws[u]
            out *= w^Int(c * N)
        end
        out
    end
    Y = Sym[cancel(to_w(e)) for e in X]
    any(e -> any(u -> has(e, u) && _has_epow(e), keys(ws)), Y) && return S, nothing
    Y, [w => exp(u / N) for (u, (w, N)) in ws]
end

# do the arguments of the trigonometric functions in the entries share a symbol, in
# different combinations?
function _trig_args_related(X::AbstractArray{Sym}, names)
    args = Set{Sym}()
    for e in X
        _replace_walk(e) do t
            t.kind == FN && t.name in names && length(t.args) == 1 && push!(args, expand(t.args[1]))
            nothing
        end
    end
    length(args) >= 2 || return false
    A = collect(args)
    any(i -> any(j -> !_eq(A[i], A[j]) && !isempty(intersect(free_symbols(A[i]), free_symbols(A[j]))), (i + 1):length(A)), eachindex(A))
end

# an exponent as (terms (u, c) with c rational, the rest): 2a - b/3 + 1 is
# ([(a, 2), (b, -1/3)], 1); a term with an inexact coefficient stays in the rest
function _exp_terms(g::Sym)
    ts = Tuple{Sym,Rational{BigInt}}[]
    rest = ZERO
    parts = g.kind == ADD ? [(c, t) for (c, t) in zip(g.coefs, g.args)] : [(N1, g)]
    g.kind == ADD && (rest = Sym(g.num))
    for (c, t) in parts
        k = t.kind == MUL ? t.num : N1
        u = t.kind == MUL ? t / Sym(k) : t
        q = c * k
        if isexact(q) && u.kind != NUMBER
            push!(ts, (u, Rational{BigInt}(_numerator(q), _denominator(q))))
        else
            rest += Sym(c) * t
        end
    end
    ts, rest
end

"""
    SymJ.rref(A::AbstractMatrix)

The reduced row echelon form of a matrix of expressions, exactly. As for linear
systems, a symbolic pivot is taken to be nonzero (the generic case): `rref([a 1; 1 1])`
divides by `a - 1`. Not exported (it is not a LinearAlgebra function).

```julia
SymJ.rref(Sym[1 2 3; 4 5 6; 7 8 9])     # [1 0 -1; 0 1 2; 0 0 0]
```
"""
rref(A::AbstractMatrix) = _rref_field(A)[1]

"""
    rank(A::AbstractMatrix{Sym}; generic = true)

The rank of a matrix of expressions: its number of pivots in exact elimination. For
symbolic entries this is the generic rank, that for all but special values of the
symbols. With `generic = false`, the rank is a [`SymJ.Cases`](@ref) value when it drops
for special values: the rank r holds where the r × r minors do not all vanish, and where
they do the matrix with those values has a smaller rank.

```julia
rank(Sym[1 2; 3 k])                    # 2
rank(Sym[1 2; 3 k]; generic = false)   # k == 6 => 1, k != 6 => 2
```
"""
function LinearAlgebra.rank(A::AbstractMatrix{Sym}; generic::Bool = true)
    (generic || !any(_hassymbol, A)) && return length(_rref_field(A)[2])
    with(_GENERIC => false) do
        _by_cases(_rank_cases(A), Assumptions())
    end
end
_rank_cases(A) = B -> _rank_case(Sym[Sym(a) for a in A], B)

# the rank in the case B: generic r where the gcd of the r × r minors is nonzero, else
# the rank with the vanishing factor's value substituted (SymPy #24613)
const _RANK_MINORS = 24
function _rank_case(A::Matrix{Sym}, B)
    sub = [k => v for (k, v) in B.subst]
    S = isempty(sub) ? A : Sym[cancel(subs(a, sub...)) for a in A]
    r = length(_rref_field(S)[2])
    (r == 0 || !any(_hassymbol, S)) && return r
    m, n = size(S)
    rows, cols = collect(Iterators.take(_combinations(m, r), 200)), collect(Iterators.take(_combinations(n, r), 200))
    # the minor on the pivot rows and columns first: nonzero (the first minors in order
    # all vanished for a 24 × 24 matrix, and it said rank 22 where it is 16; SymPy #6011)
    pairs = [(sort(_rref_field(permutedims(S))[2]), sort(_rref_field(S)[2]))]
    G = ZERO
    first = nothing
    # (a gcd of some of the minors is a multiple of theirs: its extra factors are cases
    # found again to have rank r; at most _RANK_MINORS nonzero minors, and none once the
    # gcd is constant: that matrix took ~200² minors of size 22)
    count = tried = 0
    for (I, J) in Iterators.flatten((pairs, ((I, J) for I in rows for J in cols)))
        (count >= _RANK_MINORS || tried >= 20 * _RANK_MINORS) && break
        !iszero(G) && !_hassymbol(G) && break
        tried += 1
        d = cancel(LinearAlgebra.det(S[I, J]))
        iszero(d) && continue
        count += 1
        nd = numer_denom(d)[1]
        _hassymbol(nd) || return r                   # a nonzero constant minor: rank r
        first === nothing && (first = nd)
        # (minors that are not polynomials: one minor's factors, extra cases giving r)
        G = iszero(G) ? nd : (try gcd(G, nd) catch err; err isa ArgumentError || rethrow(); G end)
    end
    # no common factor, yet the minors may vanish together (b and c at b = c = 0 in
    # [0 b; 0 c]: rank 0; it said 1; SymPy #7146): one minor's zero a case, the rank of
    # that case found again
    _hassymbol(G) || (G = something(first, G))
    _hassymbol(G) || return r
    ps = _degenerate_subst([G], B, Sym[])
    ps === nothing && return r
    _alternatives(ps) do p
        _rank_case(Sym[cancel(subs(a, p)) for a in S], B)
    end
end

# the r-subsets of 1:n, in order
function _combinations(n::Int, r::Int)
    out = Vector{Int}[]
    c = collect(1:r)
    r > n && return out
    while true
        push!(out, copy(c))
        i = r
        while i >= 1 && c[i] == n - r + i
            i -= 1
        end
        i == 0 && return out
        c[i] += 1
        for j in (i + 1):r
            c[j] = c[j - 1] + 1
        end
    end
end

"""
    nullspace(A::AbstractMatrix{Sym})

A basis of the null space of a matrix of expressions, as the columns of a matrix: one
column for each free variable of the reduced row echelon form (generic, as for
[`SymJ.rref`](@ref)).
"""
function LinearAlgebra.nullspace(A::AbstractMatrix{Sym})
    R, pivots = _rref_field(A)
    n = size(A, 2)
    free = [j for j in 1:n if !(j in pivots)]
    N = zeros(Sym, n, length(free))
    for (k, f) in enumerate(free)
        N[f, k] = ONE
        for (i, p) in enumerate(pivots)
            N[p, k] = -R[i, f]
        end
    end
    N
end

## dot and norm, entrywise as for numbers. (The generic methods iterate an entry, and an
## expression iterates as itself.) Symbols are complex: dot(u, v) = Σ conj(uᵢ) vᵢ and
## norm(v) = sqrt(Σ |vᵢ|²); for real symbols refine, under assumptions, removes the conj
## and the abs.

LinearAlgebra.dot(a::Sym, b::Sym) = conj(a) * b
LinearAlgebra.dot(a::Sym, b::Number) = conj(a) * b
LinearAlgebra.dot(a::Number, b::Sym) = conj(a) * b
LinearAlgebra.norm(a::Sym, p::Real = 2) = abs(a)
function LinearAlgebra.norm(v::AbstractArray{Sym}, p::Real = 2)
    isempty(v) && return ZERO
    p == 2 && return sqrt(_add_many(abs2(a) for a in v))
    p == 1 && return _add_many(abs(a) for a in v)
    p == Inf && return reduce(max, abs.(v))
    p == -Inf && return reduce(min, abs.(v))
    p > 0 || throw(ArgumentError("norm: p = $p is not supported for expressions"))
    _add_many(abs(a)^p for a in v)^(1 / Sym(p))
end
LinearAlgebra.normalize(v::AbstractArray{Sym}, p::Real = 2) = v ./ LinearAlgebra.norm(v, p)
# the 1- and ∞-norms: the largest column and row sums of |aᵢⱼ| (the generic methods add in
# Float64; SymPy #13985); others as LinearAlgebra computes them
function LinearAlgebra.opnorm(A::AbstractMatrix{Sym}, p::Real = 2)
    if p == 1 || p == Inf
        isempty(A) && return ZERO
        sums = p == 1 ? [_add_many(abs(A[i, j]) for i in axes(A, 1)) for j in axes(A, 2)] :
                        [_add_many(abs(A[i, j]) for j in axes(A, 2)) for i in axes(A, 1)]
        return reduce(max, sums)
    end
    invoke(LinearAlgebra.opnorm, Tuple{AbstractMatrix,Real}, A, p)
end

## eigenvalues and eigenvectors

"""
    SymJ.charpoly(A, λ)

The characteristic polynomial `det(λ*I - A)` of a square matrix of expressions, in `λ`.
Not exported.
"""
function charpoly(A::AbstractMatrix, λ::Sym)
    n = _square(A)
    c = _berkowitz(Sym[Sym(a) for a in A])
    expand(_add_many(c[k+1] * λ^(n - k) for k in 0:n))
end

# the coefficients of det(λI - A), highest power first, by Berkowitz's algorithm: no
# division, so no denominator to cancel (det(λI - A) by elimination over entries with
# i or radicals is a ratio whose cancellation can fail, and its numerator then has
# spurious roots: SymPy #28212, #28793)
function _berkowitz(A::Matrix{Sym})
    n = size(A, 1)
    n == 0 && return Sym[ONE]
    v = Sym[ONE, -A[1, 1]]
    for r in 2:n
        a, R, C, M = A[r, r], A[r, 1:r-1], A[1:r-1, r], A[1:r-1, 1:r-1]
        q = Sym[ONE, -a]
        w = C
        for _ in 0:(r - 2)
            wc = w                         # (a new binding: a reassigned capture is boxed)
            push!(q, -expand(sum(R[i] * wc[i] for i in eachindex(wc))))
            w = Sym[expand(sum(M[i, j] * wc[j] for j in eachindex(wc))) for i in eachindex(wc)]
        end
        # (r + 1) × r lower-triangular Toeplitz matrix with first column q, times v
        vc = v
        v = Sym[expand(_add_many(q[i - j + 1] * vc[j] for j in 1:min(i, r))) for i in 1:(r + 1)]
    end
    v
end

# (eigenvalue, algebraic multiplicity) pairs, from the factored characteristic polynomial
function _eigen_mult(A::AbstractMatrix)
    # a triangular matrix: its diagonal, without the characteristic polynomial (a 10×10 in
    # 20 symbols expanded to 312k characters and factoring it never finished; SymPy #15395)
    n = size(A, 1)
    # (from 5×5 up, where the polynomial gets large; small ones keep factor's order)
    if n == size(A, 2) && n >= 5
        T = Sym[Sym(a) for a in A]
        lower = all(iszero(T[i, j]) for i in 1:n for j in (i + 1):n)
        upper = all(iszero(T[i, j]) for j in 1:n for i in (j + 1):n)
        if lower || upper
            out = Pair{Sym,Int}[]
            for i in 1:n
                d = T[i, i]
                k = findfirst(q -> iszero(expand(q.first - d)), out)
                k === nothing ? push!(out, d => 1) : (out[k] = d => out[k].second + 1)
            end
            return out
        end
    end
    λ = Sym(Symbol("_eigλ"))
    p = factor(charpoly(A, λ))
    fs = p.kind == MUL ? collect(zip(p.args, p.exps)) : p.kind == POW ? [(p.args[1], p.args[2])] : [(p, ONE)]
    # floats with symbols: a cubic's or quartic's radical formula in floating point loses
    # every digit to cancellation (NaN at sample values; SymPy #22685), so refused
    S = Sym[Sym(a) for a in A]
    if any(e -> !_isexactex(e), S) && any(_hassymbol, S)
        for (f, _) in fs
            has(f, λ) || continue
            d = try degree(Poly{Sym}(expand(f), [λ]), λ) catch; 0 end
            d >= 3 && throw(ArgumentError("eigvals: with floating point numbers and symbols, the eigenvalues are roots of a polynomial of degree $d, whose radical formula has no accuracy in floating point; substitute numbers for the symbols first (the eigenvalues are then computed numerically), or use exact numbers"))
        end
    end
    out = Pair{Sym,Int}[]
    for (f, k) in fs
        has(f, λ) || continue
        m = Int(_numerator(k.num))
        for r0 in _eig_roots_unity(f, λ)
            # an exact matrix with numeric roots (its charpoly's coefficients radicals, as
            # for the DFT matrix): a root r with r or r² a small rational, verified exactly
            # (√5, i√5; SymPy #24082)
            r = _exact_eig_guess(f, λ, r0)
            i = findfirst(q -> iszero(expand(q.first - r)), out)
            i === nothing ? push!(out, r => m) : (out[i] = r => out[i].second + m)
        end
    end
    # constants in a definite order (by real part, then imaginary): the factors' order
    # is not the same on every Julia version
    if all(p -> !_hassymbol(p.first), out)
        key(p) = (v = _evalc(p.first); (real(v), imag(v)))
        sort!(out; by = key)
    end
    out
end

# with roots of unity in f's coefficients (a DFT matrix), its numeric roots guessed exactly
# when every one of them is verified; else the roots by radicals (Cardano's with
# exp(2πi/3) in the coefficients is exact but unreadable)
function _eig_roots_unity(f::Sym, λ::Sym)
    has_unity = Ref(false)
    _replace_walk(f) do t
        t.kind == POW && t.args[1] === E && _ipi_coeff(t.args[2]) !== nothing && (has_unity[] = true)
        nothing
    end
    has_unity[] || return _eig_roots(f, λ)
    P = try Poly{Sym}(expand(f), [λ]) catch; return _eig_roots(f, λ) end
    d = degree(P, λ)
    cs = [coeff(expand(f), λ, k) for k in 0:d]
    any(_hassymbol, cs) && return _eig_roots(f, λ)
    rs = _numeric_roots(cs)
    out = Sym[]
    for r in rs
        g = _exact_eig_guess(f, λ, r)
        _isexactex(g) || return _eig_roots(f, λ)
        push!(out, g)
    end
    out
end

function _exact_eig_guess(f::Sym, λ::Sym, r::Sym)
    (r.kind == NUMBER || has(r, IM)) || return r
    _isexactex(r) && return r
    _isexactex(f) || return r
    v = try ComplexF64(_evalc(r)) catch; return r end
    cands = Sym[]
    for (w, k) in ((v, 1), (v^2, 2))
        abs(imag(w)) < 1e-6 * max(1, abs(w)) || continue
        q = rationalize(real(w); tol = 1e-5)              # (verified exactly below)
        denominator(q) <= 1000 || continue
        if k == 1
            push!(cands, Sym(q))
        else
            s = sqrt(Sym(abs(q)))
            push!(cands, q >= 0 ? (real(v) >= 0 ? s : -s) : (imag(v) >= 0 ? IM * s : -IM * s))
        end
    end
    for c in cands
        abs(ComplexF64(_evalc(c)) - v) < 1e-4 * max(1, abs(v)) || continue
        d = try expand(subs(f, λ => c)) catch; continue end
        (iszero(d) || iszero(_unity_reduce(d)) || iszero(_unity_radicals(d))) && return c
    end
    r
end

# e with its roots of unity exp(iπr) as cos(πr) + i sin(πr), in radicals for small
# denominators (exp(2πi/3) = -1/2 + i√3/2), expanded
_unity_radicals(e::Sym) = expand(_replace_walk(e) do t
    t.kind == POW && t.args[1] === E || return nothing
    r = _ipi_coeff(t.args[2])
    r === nothing ? nothing : cos(Sym(r) * PI) + IM * sin(Sym(r) * PI)
end)

# e with its roots of unity exp(iπr) as powers of w = exp(2πi/N), reduced modulo Φ_N(w)
# (1 + ω + ω² + ω³ + ω⁴ = 0 for ω = exp(2πi/5)); e itself when it has none
function _unity_reduce(e::Sym)
    rs = Rational{BigInt}[]
    _replace_walk(e) do t
        t.kind == POW && t.args[1] === E && (r = _ipi_coeff(t.args[2]); r === nothing ||
            push!(rs, Rational{BigInt}(_numerator(r), _denominator(r))))
        nothing
    end
    isempty(rs) && return e
    # (im = exp(iπ/2), a root of unity too: N a multiple of 4)
    hasim = has(e, IM)
    hasim && push!(rs, Rational{BigInt}(1, 2))
    N = Int(reduce(lcm, (denominator(r / 2) for r in rs)))
    N <= 60 || return e
    w = Sym(Symbol("_unity_w"))
    g = expand(_replace_walk(e) do t
        t.kind == POW && t.args[1] === E || return nothing
        r = _ipi_coeff(t.args[2])
        # (w^N = 1: exponents mod N, so w⁻¹ is w^(N-1))
        r === nothing ? nothing : w^mod(Int(Rational{BigInt}(_numerator(r), _denominator(r)) * N / 2), N)
    end)
    hasim && (g = expand(subs(g, IM => w^(N ÷ 4))))
    has(g, w) || return g
    atoms = Set{Sym}()
    _poly_atoms!(atoms, g) || return e
    gens = [w; sort!([a for a in atoms if !_eq(a, w)]; lt = _lt)]
    P = try Poly{SymNumber}(g, gens) catch; return e end
    Φ = _add_many(Sym(SymNumber(c)) * w^(i - 1) for (i, c) in enumerate(_cyclotomic(N)))
    _, R = divrem(P, Poly{SymNumber}(expand(Φ), gens))
    Sym(R)
end

# the roots of a factor of the characteristic polynomial; a quadratic whose
# discriminant is minus a square, -u^2, has the roots (-b ± i u)/2a (rather than with
# sqrt(-u^2); both roots change together, so the pair is the same)
function _eig_roots(f::Sym, λ::Sym)
    P = try Poly{Sym}(expand(f), [λ]) catch; nothing end
    if P !== nothing && degree(P, λ) == 2
        c = Dict(ev[1] => cf for (ev, cf) in zip(exponent_vectors(P), coefficients(P)))
        a2, b1, c0 = get(c, 2, ZERO), get(c, 1, ZERO), get(c, 0, ZERO)
        u = _square_root(expand(4 * a2 * c0 - b1^2))           # -D = u^2
        u === nothing || return Sym[(-b1 - IM * u) / (2a2), (-b1 + IM * u) / (2a2)]
    end
    _solve_generic(f ~ 0, λ)
end
# u with e == u^2 (a square of a polynomial times a rational square), else nothing
function _square_root(e::Sym)::Union{Nothing,Sym}
    _hassymbol(e) || return nothing
    q = factor(e)
    fs = q.kind == MUL ? collect(zip(q.args, q.exps)) : q.kind == POW ? [(q.args[1], q.args[2])] : [(q, ONE)]
    c = q.kind == MUL ? Sym(q.num) : ONE
    out = ONE
    for (b, k) in fs
        (k.kind == NUMBER && isexact(k.num) && isone(_denominator(k.num)) && iseven(_numerator(k.num))) || return nothing
        out *= b^(k / 2)
    end
    c.kind == NUMBER && c.num > N0 || return nothing
    r = sqrt(c)
    r.kind == NUMBER || return nothing
    r * out
end

"""
    eigvals(A::AbstractMatrix{Sym})

The eigenvalues of a matrix of expressions, each repeated by its algebraic multiplicity:
the roots of the characteristic polynomial, exact where `solve` finds them exactly. A
matrix of numbers with a float among them is numeric: its eigenvalues (and, for
`eigvecs` and `eigen`, normalized eigenvectors) are LAPACK's, as floats.

```julia
eigvals(Sym[2 1; 1 2])       # [1, 3]
eigvals([a b; b a])          # [a - b, a + b]
```
"""
function LinearAlgebra.eigvals(A::AbstractMatrix{Sym})
    F = _float_eigen(A)
    F === nothing || return F.values
    Sym[v for (v, m) in _eigen_mult(A) for _ in 1:m]
end

# a matrix of numbers with a float among them: its values are floats, so its
# eigenvalues and eigenvectors are LAPACK's, in the order of the exact ones (by real
# part, then imaginary). Exactly, the roots of the characteristic polynomial come out
# inexact and A - λI has no null space (SymPy #24057).
function _float_eigen(A::AbstractMatrix{Sym}; inexact_values::Bool = false)
    _square(A)
    es = [Sym(a) for a in A]
    all(e -> !_hassymbol(e), es) || return nothing
    (inexact_values || any(e -> e.kind == NUMBER && isfloat(e.num), es)) || return nothing
    vs = try [_evalc(e) for e in es] catch; return nothing end
    M = all(v -> isreal(v), vs) ? Float64.(real.(vs)) : ComplexF64.(vs)
    F = LinearAlgebra.eigen(M; sortby = λ -> (real(λ), imag(λ)))
    real0(v) = Sym(isreal(v) ? real(v) : v)
    LinearAlgebra.Eigen(Sym[real0(v) for v in F.values], Sym[real0(v) for v in F.vectors])
end

"""
    eigvecs(A::AbstractMatrix{Sym})

Eigenvectors of a matrix of expressions as the columns of a matrix: a basis of each
eigenspace, the null space of `A - v*I`, eigenvalue by eigenvalue (in the order of
`eigvals`). A defective matrix has fewer columns than rows.
"""
function LinearAlgebra.eigvecs(A::AbstractMatrix{Sym})
    F = _float_eigen(A)
    F === nothing || return F.vectors
    n = _square(A)
    cols = Vector{Sym}[]
    # eigenvalues only numerically (an irreducible factor of degree ≥ 5) of a constant
    # matrix: the eigenvectors numerically too (exactly, the null space of A - λI with a
    # float λ failed; SymPy #20351)
    em = _eigen_mult(A)
    Fl = any(((v, _),) -> !_isexactex(v), em) ? _float_eigen(A; inexact_values = true) : nothing
    _check_eig_size(em)
    for (v, m) in em
        # (a float eigenvalue: the numeric eigenvector for it; exact ones exactly)
        if Fl !== nothing && !_isexactex(v)
            vv = ComplexF64(_evalc(v))                 # (N is a local below)
            j = argmin([abs(ComplexF64(_evalc(w)) - vv) for w in Fl.values])
            push!(cols, Fl.vectors[:, j])
            continue
        end
        u = _eigvec_adjugate(A, v, m)
        u === nothing || (push!(cols, u); continue)
        N = LinearAlgebra.nullspace(Sym[Sym(a) for a in A] - v * LinearAlgebra.I(n))
        for k in 1:size(N, 2)
            push!(cols, N[:, k])
        end
    end
    isempty(cols) ? zeros(Sym, n, 0) : reduce(hcat, cols)
end

# An eigenvector for a simple eigenvalue v of a constant matrix that is a root through
# cube roots or higher (Cardano's, Ferrari's), or in trigonometric form: a nonzero column of adj(A - tI) at t = v. A - vI has rank n - 1, so
# its adjugate's columns are multiples of the eigenvector; and the cofactors are
# polynomials in t, with v put in at the end. The null space of A - vI, its entries
# nested radicals (Ferrari's), took minutes (SymPy #24057). nothing otherwise.
function _eigvec_adjugate(A::AbstractMatrix, v::Sym, m::Int)
    # (square roots alone, as for a quadratic's roots, are fine through the null space)
    # with symbols: an eigenvalue in nested radicals (Ferrari's biquadratic case), the
    # column taken when it is nonzero at sample values of the symbols, as a symbolic pivot
    # is taken to be nonzero (the null space ran past 6 GB for a 4×4 in Δ, ω, G; SymPy
    # #17732)
    sym = _hassymbol(v)
    m == 1 && v.kind != NUMBER || return nothing
    if sym
        _nested_radical(v) || return nothing
    else
        (_has_high_root(v) || _hasfn(v, :cos) || _hasfn(v, :acos)) || return nothing
    end
    S = Sym[Sym(a) for a in A]
    !sym && any(_hassymbol, S) && return nothing
    n = size(S, 1)
    n >= 2 || return nothing
    t = Sym(Symbol("_eigt"))
    B = S - t * LinearAlgebra.I(n)
    syms = sym ? _sort_by_name!(collect(free_symbols(v) ∪ reduce(∪, (free_symbols(a) for a in S); init = Set{Sym}()))) : Sym[]
    samples = [[s => Sym(_SAMPLE_VALUES[mod1(k + 3j, length(_SAMPLE_VALUES))]) for (j, s) in enumerate(syms)] for k in 1:3]
    function nonzero(u)
        sym || return !all(c -> abs(_evalc(c)) < 1e-9 * max(1, abs(_evalc(v)))^n, u)
        for vals in samples
            ws = try [_evalc(subs(c, vals...)) for c in u] catch; continue end
            sc = try abs(_evalc(subs(v, vals...))) catch; continue end
            all(isfinite, ws) || continue
            any(w -> abs(w) > 1e-9 * max(1, sc)^n, ws) && return true
        end
        false
    end
    for j in 1:n
        col = Sym[(isodd(i + j) ? -1 : 1) * LinearAlgebra.det(B[setdiff(1:n, j), setdiff(1:n, i)]) for i in 1:n]
        u = Sym[expand(subs(c, t => v)) for c in col]
        nonzero(u) || continue
        return u
    end
    nothing
end
# a radical with a radical in its base (√(a + √b))
# (a radical is a power b^q or a product's factor with q a fraction)
_radical_bases(t::Sym) = t.kind == POW && _isfrac(t.args[2]) ? Sym[t.args[1]] :
    t.kind == MUL ? Sym[b for (b, q) in zip(t.args, t.exps) if _isfrac(q)] : Sym[]
_isfrac(q::Sym) = q.kind == NUMBER && isexact(q.num) && !isone(_denominator(q.num))
_nested_radical(e::Sym) = _has_node(e, t -> any(b -> _has_node(b, u -> !isempty(_radical_bases(u))), _radical_bases(t)))

# eigenvalues so large (a quartic's radicals in symbols, 100k characters) that their
# eigenvectors cannot usefully be formed: an error, not a computation that does not end
# (SymPy #15076)
function _check_eig_size(em)
    for (v, _) in em
        _hassymbol(v) && _nodes(v) > 3000 && throw(ArgumentError(
            "eigvecs: the eigenvalues are radical expressions too large ($(_nodes(v)) nodes) for symbolic eigenvectors; substitute numbers for the symbols first"))
    end
end

"""
    eigen(A::AbstractMatrix{Sym})

The eigenvalues and eigenvectors of a diagonalizable matrix of expressions, as a
`LinearAlgebra.Eigen` (`F.values`, `F.vectors`, with `A * F.vectors == F.vectors *
Diagonal(F.values)`). A defective matrix (too few eigenvectors) is an `ArgumentError`;
`eigvals` and `eigvecs` still apply.
"""
function LinearAlgebra.eigen(A::AbstractMatrix{Sym})
    F = _float_eigen(A)
    F === nothing || return F
    n = _square(A)
    vals, vecs = Sym[], Vector{Sym}[]
    # eigenvalues only numerically (an irreducible factor of degree ≥ 5) of a constant
    # matrix: the eigenvectors numerically too (exactly, the null space of A - λI with a
    # float λ failed; SymPy #20351)
    em = _eigen_mult(A)
    _check_eig_size(em)
    Fl = any(((v, _),) -> !_isexactex(v), em) ? _float_eigen(A; inexact_values = true) : nothing
    for (v, m) in em
        # (a float eigenvalue: the numeric eigenvector for it; exact ones exactly)
        if Fl !== nothing && !_isexactex(v)
            vv = ComplexF64(_evalc(v))                 # (N is a local below)
            j = argmin([abs(ComplexF64(_evalc(w)) - vv) for w in Fl.values])
            push!(vals, v); push!(vecs, Fl.vectors[:, j])
            continue
        end
        u = _eigvec_adjugate(A, v, m)
        if u !== nothing
            push!(vals, v)
            push!(vecs, u)
            continue
        end
        N = LinearAlgebra.nullspace(Sym[Sym(a) for a in A] - v * LinearAlgebra.I(n))
        size(N, 2) == m || throw(ArgumentError("the matrix is not diagonalizable: the eigenvalue $v has multiplicity $m but $(size(N, 2)) eigenvector$(size(N, 2) == 1 ? "" : "s"); use eigvals and eigvecs"))
        for k in 1:m
            push!(vals, v)
            push!(vecs, N[:, k])
        end
    end
    length(vals) == n || throw(ArgumentError("not all eigenvalues of the matrix were found"))
    LinearAlgebra.Eigen(vals, reduce(hcat, vecs))
end

## QR

"""
    SymQR

The QR factorization of a matrix of expressions from [`qr`](@ref LinearAlgebra.qr):
`F.Q` with orthonormal columns and `F.R` upper triangular, `A == Q * R`; `Q, R = F`
destructures it. Not exported.
"""
struct SymQR
    Q::Matrix{Sym}
    R::Matrix{Sym}
end
Base.iterate(F::SymQR, s = 1) = s == 1 ? (F.Q, 2) : s == 2 ? (F.R, 3) : nothing
Base.show(io::IO, ::MIME"text/plain", F::SymQR) = (println(io, "SymQR, Q:"); show(io, MIME"text/plain"(), F.Q);
    println(io, "\nR:"); show(io, MIME"text/plain"(), F.R))
# A x = b through the factorization, R x = Qᴴ b: the solution for a square A, the
# least-squares one for a tall A (qr(A) \ b was a MethodError, no adjoint of a SymQR;
# SymPy #4006)
Base.:\(F::SymQR, b::AbstractVecOrMat) = F.R \ (_adjoint(F.Q) * Sym.(b))

# the inner product of columns: symbols taken as real, numbers with im conjugated
_dot(u, v) = _add_many((_has_im(a) ? conj(a) : a) * b for (a, b) in zip(u, v))
_has_im(e::Sym) = has(e, IM)
_qrnorm(e::Sym)::Sym = (c = cancel(expand(e)); simplify(c))

"""
    qr(A::AbstractMatrix{Sym})

The (thin) QR factorization of a matrix of expressions with linearly independent
columns, by Gram–Schmidt with exact arithmetic: `Q` has orthonormal columns (their norms
are square roots), `R` is upper triangular with positive diagonal. Symbols are taken to
be real in the inner product. Returns a `SymJ.SymQR` (`F.Q`, `F.R`, or `Q, R = qr(A)`).

```julia
Q, R = qr(Sym[1 1; 1 0])          # Q = [1 1; 1 -1]/sqrt(2), R = [sqrt(2) 1/sqrt(2); 0 1/sqrt(2)]
```
"""
function LinearAlgebra.qr(A::AbstractMatrix{Sym})
    m, n = size(A)
    n <= m || throw(ArgumentError("qr of a matrix with more columns than rows is not supported"))
    Q = Matrix{Sym}(undef, m, n)
    R = zeros(Sym, n, n)
    for k in 1:n
        v = Sym[Sym(a) for a in A[:, k]]
        for j in 1:(k - 1)
            r = _qrnorm(_dot(Q[:, j], v))
            R[j, k] = r
            iszero(r) || (v = Sym[expand(v[i] - r * Q[i, j]) for i in 1:m])
        end
        n2 = _qrnorm(_dot(v, v))
        iszero(n2) && throw(ArgumentError("qr: the columns are linearly dependent (column $k)"))
        nv = simplify(sqrt(n2))
        R[k, k] = nv
        for i in 1:m
            Q[i, k] = simplify(v[i] / nv)
        end
    end
    SymQR(Q, R)
end

## Cholesky

"""
    cholesky(A::AbstractMatrix{Sym}, NoPivot(); check = true)

The Cholesky factorization `A = Uᴴ U` of a Hermitian positive definite matrix of
expressions, with exact arithmetic: `U` upper triangular with the square roots of the
pivots on its diagonal. Symbols are taken to be real, as in [`qr`](@ref
LinearAlgebra.qr), for `U` and for `L = Uᴴ` alike (`F.L * F.U == A`). A pivot that is
known not to be positive throws a `PosDefException` (with `check = false`, the
factorization stops there and `issuccess(F)` is false). Returns a
`LinearAlgebra.Cholesky` (`F.U`, `F.L`, `L, U = F`, `F \\ b`). Without square roots:
[`ldlt`](@ref LinearAlgebra.ldlt).

```julia
cholesky(Sym[4 2; 2 3]).U        # [2 1; 0 sqrt(2)]
cholesky(Sym[a 1; 1 a]).L        # [sqrt(a) 0; 1/sqrt(a) sqrt(a - 1/a)]
```
"""
function LinearAlgebra.cholesky(A::AbstractMatrix{Sym}, ::LinearAlgebra.NoPivot = LinearAlgebra.NoPivot(); check::Bool = true)
    n = LinearAlgebra.checksquare(A)
    H = _sym_hermitian_check(A, "cholesky")
    U = zeros(Sym, n, n)
    for j in 1:n
        p = _qrnorm(H[j, j] - _dot(U[1:(j - 1), j], U[1:(j - 1), j]))
        if iszero(p) || _decide_const(p ≦ 0)
            check && throw(LinearAlgebra.PosDefException(j))
            return LinearAlgebra.Cholesky(U, 'U', j)
        end
        d = simplify(sqrt(p))
        U[j, j] = d
        for i in (j + 1):n
            U[j, i] = _qrnorm((H[j, i] - _dot(U[1:(j - 1), j], U[1:(j - 1), i])) / d)
        end
    end
    LinearAlgebra.Cholesky(U, 'U', 0)
end
LinearAlgebra.cholesky(A::LinearAlgebra.Hermitian{Sym,Matrix{Sym}}, p::LinearAlgebra.NoPivot = LinearAlgebra.NoPivot(); check::Bool = true) =
    LinearAlgebra.cholesky(Matrix(A), p; check)
LinearAlgebra.cholesky(A::LinearAlgebra.Symmetric{Sym,Matrix{Sym}}, p::LinearAlgebra.NoPivot = LinearAlgebra.NoPivot(); check::Bool = true) =
    LinearAlgebra.cholesky(Matrix(A), p; check)
# the entries of A, checked Hermitian (symbols real: the transpose, numbers with im
# conjugated)
function _sym_hermitian_check(A::AbstractMatrix, name::String)
    n = size(A, 1)
    H = Sym[Sym(a) for a in A]
    for i in 1:n, j in (i + 1):n
        iszero(_qrnorm(H[i, j] - (_has_im(H[j, i]) ? conj(H[j, i]) : H[j, i]))) ||
            throw(ArgumentError("$name: the matrix is not Hermitian (entries $i,$j and $j,$i)"))
    end
    H
end
# L = Uᴴ with symbols real, as U was found (LinearAlgebra's adjoint conjugated the
# symbols: conj(sqrt(a)), so F.L * F.U was not A)
function Base.getproperty(F::LinearAlgebra.Cholesky{Sym,Matrix{Sym}}, d::Symbol)
    U = getfield(F, :factors)
    d === :U && return LinearAlgebra.UpperTriangular(getfield(F, :uplo) == 'U' ? U : _adjoint(U))
    d === :L && return LinearAlgebra.LowerTriangular(getfield(F, :uplo) == 'U' ? _adjoint(U) : U)
    d === :UL && return getfield(F, :uplo) == 'U' ? F.U : F.L
    getfield(F, d)
end
# A x = b as L y = b, U x = y (LinearAlgebra's ldiv! conjugated the symbols too)
Base.:\(F::LinearAlgebra.Cholesky{Sym,Matrix{Sym}}, b::AbstractVecOrMat) =
    (LinearAlgebra.issuccess(F) || throw(LinearAlgebra.PosDefException(F.info));
     map(_qrnorm, Matrix(F.U) \ map(_qrnorm, Matrix(F.L) \ Sym.(b))))

## LDLᵀ

"""
    SymJ.SymLDLt

The result of [`ldlt`](@ref LinearAlgebra.ldlt) for a matrix of expressions: `F.L` unit
lower triangular and `F.D` diagonal with `A = L D Lᴴ`. `L, D = F` destructures it, and
`F \\ b` solves `A x = b`.
"""
struct SymLDLt
    L::Matrix{Sym}
    D::Vector{Sym}
end
Base.getproperty(F::SymLDLt, d::Symbol) = d === :D ? LinearAlgebra.Diagonal(getfield(F, :D)) :
    d === :L ? LinearAlgebra.UnitLowerTriangular(getfield(F, :L)) : getfield(F, d)
Base.iterate(F::SymLDLt, s = 1) = s == 1 ? (F.L, 2) : s == 2 ? (F.D, 3) : nothing
Base.show(io::IO, ::MIME"text/plain", F::SymLDLt) = (println(io, "SymLDLt, L:"); show(io, MIME"text/plain"(), Matrix(F.L));
    println(io, "\nD:"); show(io, MIME"text/plain"(), Matrix(F.D)))
function Base.:\(F::SymLDLt, b::AbstractVecOrMat)
    L = Matrix(F.L)
    y = map(_qrnorm, L \ Sym.(b))
    z = map(_qrnorm, y ./ getfield(F, :D))
    map(_qrnorm, _adjoint(L) \ z)
end

"""
    ldlt(A::AbstractMatrix{Sym})

The factorization `A = L D Lᴴ` of a Hermitian matrix of expressions without square roots
(the cheaper alternative to [`cholesky`](@ref LinearAlgebra.cholesky) for solving; SymPy
#28477): `L` unit lower triangular, `D` diagonal. Symbols are taken to be real. A zero
pivot is an error (`ZeroPivotException`); `D` need not be positive. Returns a
`SymJ.SymLDLt` (`F.L`, `F.D`, `L, D = F`, `F \\ b`).

```julia
F = ldlt(Sym[4 2; 2 3])          # L = [1 0; 1/2 1], D = Diagonal([4, 2])
F \\ Sym[2, 1]                    # [1/2, 0]
```
"""
function LinearAlgebra.ldlt(A::AbstractMatrix{Sym})
    n = LinearAlgebra.checksquare(A)
    H = _sym_hermitian_check(A, "ldlt")
    L = Matrix{Sym}(LinearAlgebra.I(n))
    D = zeros(Sym, n)
    for j in 1:n
        D[j] = _qrnorm(H[j, j] - _add_many(L[j, k] * (_has_im(L[j, k]) ? conj(L[j, k]) : L[j, k]) * D[k] for k in 1:(j - 1)))
        iszero(D[j]) && throw(LinearAlgebra.ZeroPivotException(j))
        for i in (j + 1):n
            L[i, j] = _qrnorm((H[i, j] - _add_many(L[i, k] * (_has_im(L[j, k]) ? conj(L[j, k]) : L[j, k]) * D[k] for k in 1:(j - 1))) / D[j])
        end
    end
    SymLDLt(L, D)
end
LinearAlgebra.ldlt(A::LinearAlgebra.Hermitian{Sym,Matrix{Sym}}) = LinearAlgebra.ldlt(Matrix(A))
LinearAlgebra.ldlt(A::LinearAlgebra.Symmetric{Sym,Matrix{Sym}}) = LinearAlgebra.ldlt(Matrix(A))

# a constant relation known to hold (a pivot -1 ≤ 0); false when not known
_decide_const(r::Relation) = !_hassymbol(r.lhs - r.rhs) && (v = try _decide(r, Assumptions()) catch; false end; v === true)

## SVD

# Aᴴ: the transpose, entries with i conjugated (symbols taken to be real, as in _dot)
_adjoint(A::AbstractMatrix) = Sym[(e = Sym(A[i, j]); _has_im(e) ? conj(e) : e) for j in axes(A, 2), i in axes(A, 1)]

# orthonormal columns spanning those of B (Gram–Schmidt, as in qr), dependent ones dropped
function _orthonormal(B::AbstractMatrix{Sym}, others::Vector{Vector{Sym}} = Vector{Sym}[])
    out = Vector{Sym}[]
    for k in axes(B, 2)
        v = Sym[Sym(a) for a in B[:, k]]
        for q in Iterators.flatten((others, out))
            r = _qrnorm(_dot(q, v))
            iszero(r) || (v = Sym[expand(v[i] - r * q[i]) for i in eachindex(v)])
        end
        n2 = _qrnorm(_dot(v, v))
        iszero(n2) && continue
        nv = simplify(sqrt(n2))
        push!(out, Sym[simplify(x / nv) for x in v])
    end
    out
end

# (σ, v) for the nonzero singular values, largest first when they are numbers: σ² an
# eigenvalue of AᴴA, v orthonormal eigenvectors (each eigenspace orthonormalized; the
# eigenspaces of the Hermitian AᴴA are orthogonal to each other)
function _svd_parts(A::AbstractMatrix{Sym})
    B = map(_qrnorm, _adjoint(A) * A)
    n = size(B, 1)
    # roots of a cubic or higher (Cardano's, with complex cube roots for real roots) make
    # null spaces that do not finish: refused
    λ = Sym(Symbol("_svdλ"))
    p = factor(charpoly(B, λ))
    for (f, _) in (p.kind == MUL ? collect(zip(p.args, p.exps)) : p.kind == POW ? [(p.args[1], p.args[2])] : [(p, ONE)])
        has(f, λ) || continue
        d = degree(Poly{Sym}(expand(f), [λ]), λ)
        d <= 2 || throw(ArgumentError("svd: the squared singular values are roots of an irreducible polynomial of degree $d; use svd on numbers (e.g. svd(N.(A)))"))
    end
    parts = Tuple{Sym,Vector{Sym}}[]
    for (λ, _) in _eigen_mult(B)
        λ = _qrnorm(λ)
        iszero(λ) && continue
        N = LinearAlgebra.nullspace(B - λ * LinearAlgebra.I(n))
        σ = _hassymbol(λ) ? refine(sqrt(λ)) : simplify(sqrt(λ))   # (refine: the assumptions in force)
        for v in _orthonormal(N)
            push!(parts, (σ, v))
        end
    end
    if all(p -> !_hassymbol(p[1]), parts)
        sort!(parts; by = p -> -real(_evalc(p[1])))
    end
    parts
end

"""
    svd(A::AbstractMatrix{Sym}; full = false)
    svdvals(A::AbstractMatrix{Sym})

The singular value decomposition of a matrix of expressions, exactly, as a
`LinearAlgebra.SVD` (`F.U`, `F.S`, `F.Vt`, or `U, S, V = svd(A)`), with
`A == F.U * Diagonal(F.S) * F.Vt`. The singular values are the square roots of the
eigenvalues of `A'A` (largest first when they are numbers), the columns of `V`
orthonormal eigenvectors of `A'A`, and those of `U` are `A v / σ`. As for `svd` on
numbers, `U` and `V` have `min(m, n)` columns, completed (for zero singular values) by
orthonormal bases of the null spaces; with `full = true`, `U` and `V` are square.
Symbols are taken to be real in `A'A`. A singular value with a symbol, such as
`sqrt(a^2)`, is refined under the assumptions (`assume`, or an [`assuming`](@ref)
block): `a` for `a > 0`, `abs(a)` for real `a`, and left as it is otherwise. The roots of
the characteristic polynomial of `A'A` must be found, and nested square roots are
common, so this is for small matrices.

```julia
F = svd(Sym[3 0; 4 5])           # F.S == [3*sqrt(5), sqrt(5)]
svdvals(Sym[1 1; 0 0])           # [sqrt(2), 0]
svdvals(Sym[a 0; 0 b])           # [sqrt(b^2), sqrt(a^2)]
svdvals(Sym[a 0; 0 b]; assume = @assume(a > 0, b > 0))   # [b, a]
```
"""
function LinearAlgebra.svd(A::AbstractMatrix{Sym}; full::Bool = false, assume = nothing)
    # an empty matrix: empty factors, as for numbers (reduce over no columns; SymPy #10768)
    if isempty(A)
        m, n = size(A)
        return LinearAlgebra.SVD(Matrix{Sym}(undef, m, 0), Sym[], Matrix{Sym}(undef, 0, n))
    end
    Ac = A
    assume === nothing || return assuming(() -> LinearAlgebra.svd(Ac; full), _assumptions(assume))
    m, n = size(A)
    if m < n                                     # through A' (the smaller of A'A, AA')
        F = LinearAlgebra.svd(_adjoint(A); full)
        return LinearAlgebra.SVD(Matrix(_adjoint(F.Vt)), F.S, Matrix(_adjoint(F.U)))
    end
    A = Sym[Sym(a) for a in A]
    # numbers with floats among them: numerically (the singular values of a float 4×4,
    # roots of a quartic, were refused; SymPy #17332, #17333)
    if !any(_hassymbol, A) && any(e -> !_isexactex(e), A)
        Z = map(_evalc, A)
        F = LinearAlgebra.svd(all(z -> iszero(imag(z)), Z) ? real.(Z) : Z; full)
        return LinearAlgebra.SVD(map(Sym, F.U), map(Sym, F.S), map(Sym, F.Vt))
    end
    parts = _svd_parts(A)
    r = length(parts)
    vs = [p[2] for p in parts]
    us = [Sym[simplify(x / σ) for x in A * v] for (σ, v) in parts]
    k = full ? m : n
    # completed by the null spaces of A (for V) and of A' (for U)
    append!(vs, _orthonormal(LinearAlgebra.nullspace(A), vs))
    length(us) < k && append!(us, _orthonormal(_complement_basis(us, m), us))
    S = Sym[[p[1] for p in parts]; zeros(Sym, min(m, n) - r)]
    U = reduce(hcat, us[1:k])
    V = reduce(hcat, vs[1:n])
    LinearAlgebra.SVD(U, S, Matrix(_adjoint(V)))
end

# the columns of the identity and a basis of the orthogonal complement of us, enough to
# complete them (the null space of the matrix with rows us')
_complement_basis(us::Vector{Vector{Sym}}, m::Int) =
    isempty(us) ? Matrix{Sym}(LinearAlgebra.I(m)) : LinearAlgebra.nullspace(reduce(vcat, (permutedims(_adjoint(reshape(u, :, 1))[1, :]) for u in us)))

LinearAlgebra.svdvals(A::AbstractMatrix{Sym}; assume = nothing) = LinearAlgebra.svd(A; assume).S

## Jordan form

"""
    SymJ.jordan_form(A)

`(P, J)` with `A == P * J * inv(P)` and `J` the Jordan form of the square matrix of
expressions `A`: a block for each Jordan chain, the eigenvalue on the diagonal and ones
above it. The chains are built from the kernels of `(A - λI)^k`, exactly. Not exported.

```julia
P, J = SymJ.jordan_form(Sym[1 1; 0 1])     # J = [1 1; 0 1]
```
"""
function jordan_form(A::AbstractMatrix)
    n = _square(A)
    S = Sym[Sym(a) for a in A]
    Id = Matrix{Sym}(LinearAlgebra.I(n))
    blocks = Tuple{Sym,Int}[]
    cols = Vector{Sym}[]
    for (λ, m) in _eigen_mult(S)
        # a simple root in radicals or cos/acos (Cardano's trigonometric form): its
        # eigenvector from the adjugate (the null space did not finish; SymPy #24942)
        u = _eigvec_adjugate(S, λ, m)
        if u !== nothing
            push!(cols, u)
            push!(blocks, (λ, 1))
            continue
        end
        B = S - λ * Id
        # kernels of B^k until their dimension is the multiplicity
        Bk, kers = Id, Matrix{Sym}[zeros(Sym, n, 0)]
        while size(kers[end], 2) < m
            Bk = map(_algnorm, Bk * B)
            push!(kers, LinearAlgebra.nullspace(Bk))
            length(kers) > n + 1 && throw(ArgumentError("jordan_form: could not find the generalized eigenvectors of $λ"))
        end
        p = length(kers) - 1
        chosen = [Vector{Sym}[] for _ in 1:p]        # the chain vectors at each level
        for k in p:-1:1
            nblocks = size(kers[k+1], 2) - size(kers[k], 2)       # chains of length ≥ k
            have = length(chosen[k])
            for c in 1:size(kers[k+1], 2)
                have >= nblocks && break
                v = kers[k+1][:, c]
                span = hcat(kers[k], chosen[k]..., v)
                LinearAlgebra.rank(span) > size(kers[k], 2) + length(chosen[k]) || continue
                # a new chain v, Bv, ..., B^(k-1)v, from level k down to 1
                w = v
                chain = Vector{Sym}[]
                for lev in k:-1:1
                    push!(chosen[lev], w)
                    pushfirst!(chain, w)
                    w = Sym[_algnorm(e) for e in B * w]
                end
                append!(cols, chain)
                push!(blocks, (λ, k))
                have += 1
            end
        end
    end
    length(cols) == n || throw(ArgumentError("jordan_form: not all eigenvalues of the matrix were found"))
    J = zeros(Sym, n, n)
    i = 1
    for (λ, k) in blocks
        for j in 0:(k - 1)
            J[i + j, i + j] = λ
            j < k - 1 && (J[i + j, i + j + 1] = ONE)
        end
        i += k
    end
    reduce(hcat, cols), J
end

## matrix functions

# f(A) through the Jordan form: on a block for λ of size k, f(J) has f^(j)(λ)/j! on its
# j-th superdiagonal
# (a, B) with A = a B, B constant and a the symbolic factor of A's first nonzero entry
# when every entry is a constant multiple of it; (1, A) otherwise
function _scalar_multiple(A::AbstractMatrix{Sym})
    S = Sym[Sym(e) for e in A]
    any(_hassymbol, S) || return ONE, S
    i = findfirst(!iszero, S)
    i === nothing && return ONE, S
    e = S[i]
    a = e.kind == MUL ? e / Sym(e.num) : e
    B = Sym[cancel(x / a) for x in S]
    any(_hassymbol, B) ? (ONE, S) : (a, B)
end

function _matfun(f, A::AbstractMatrix{Sym})
    n = _square(A)
    # a multiple a B of a constant matrix: through B's Jordan form, f(a J) block by block,
    # so the eigenvalues are a λ (not sqrt(5 s^2) for exp(-s B); review of SymPy #24057)
    a, B = _scalar_multiple(A)
    # eigenvalues that are an irreducible cubic's or quartic's radicals (Cardano's cube
    # roots, large): the Jordan basis and its inverse in them did not finish in minutes
    # (a 4×4 with entries ±i, i√2, 1/2; SymPy #19565). Refused, as the SVD is.
    for (λ, _) in _eigen_mult(B)
        _has_high_root(λ) && _nodes(λ) > 40 && throw(ArgumentError(
            "exp, sin, cos of a matrix: an eigenvalue is a root of an irreducible cubic or quartic, $(first(string(λ), 80))…; the closed form is not supported (substitute numbers and use a Float64 matrix)"))
    end
    P, J = jordan_form(B)
    t = Sym(Symbol("_matfun_t"))
    F = zeros(Sym, n, n)
    i = 1
    while i <= n
        λ = J[i, i]
        k = 1
        while i + k <= n && J[i + k - 1, i + k] == ONE
            k += 1
        end
        d = f(t)
        for j in 0:(k - 1)
            v = subs(d, t => a * λ) * a^j / factorial(j)
            for r in i:(i + k - 1 - j)
                F[r, r + j] = v
            end
            d = diff(d, t)
        end
        i += k
    end
    R = map(simplify, P * F * inv(P))
    # a real constant B: exp, sin and cos of a B have real power series in a, so the
    # complex eigenvalues' terms are the real parts' (e cos 1, not exp(1 - i)/2 + exp(1 + i)/2;
    # SymPy #14330), found for a real stand-in for a and continued
    if (f === exp || f === sin || f === cos) && (isone(a) || _isnamed(a)) &&
       !any(e -> _hassymbol(e) || has(e, IM), B) && any(e -> has(e, IM), R)
        s = isone(a) ? a : Sym(Symbol("_matfun_s"))
        R = map(R) do e
            r = isone(a) ? simplify(real(e)) : simplify(real(subs(e, a => s)); assume = (s ∈ ℝ,))
            has(r, IM) || _hasfn(r, :real) ? e : (isone(a) ? r : subs(r, s => a))
        end
    end
    R
end

"""
    exp(A::AbstractMatrix{Sym}), sin(A), cos(A)

The matrix exponential (sine, cosine) of a square matrix of expressions, exactly,
through its Jordan form. `exp(t*A)` solves `x' = A x`.

```julia
exp(t * Sym[0 1; -1 0])          # [cos(t) sin(t); -sin(t) cos(t)]
```
"""
Base.exp(A::StridedMatrix{Sym}) = _matfun(exp, A)
Base.exp(A::AbstractMatrix{Sym}) = _matfun(exp, A)
Base.sin(A::StridedMatrix{Sym}) = _matfun(sin, A)
Base.cos(A::StridedMatrix{Sym}) = _matfun(cos, A)

"""
    A^n for a matrix of expressions and a symbolic exponent `n`

`A^n` through the Jordan form, for `n` a symbol (taken to be an integer for a defective
matrix): `Sym[1 1; 1 0]^n` gives the Fibonacci numbers.
"""
Base.:^(A::AbstractMatrix{Sym}, n::Sym) = _matfun(λ -> λ^n, A)
Base.:^(A::StridedMatrix{Sym}, n::Sym) = _matfun(λ -> λ^n, A)

# a function with a branch point at 0 (sqrt, log, fractional powers) has no value, or
# not enough derivatives, at a zero eigenvalue
function _matfun_branch(f, A::AbstractMatrix{Sym}, name)
    try
        _matfun(f, A)
    catch err
        err isa DivisionByZero || rethrow()
        throw(ArgumentError("$name is not defined for this matrix: its function is not " *
                            "defined (or not differentiable enough) at the eigenvalue 0"))
    end
end

"""
    sqrt(A::AbstractMatrix{Sym}), log(A), A^p for a non-integer number p

The principal square root (logarithm, power) of a square matrix of expressions, exactly,
through its Jordan form (as for [`exp`](@ref)): `sqrt(A)^2 == A`. An error when the
function is not defined at an eigenvalue (log, or a negative power, at 0; sqrt or a
fractional power at 0 in a Jordan block larger than 1).

```julia
sqrt(Sym[4 1; 0 4])          # [2 1/4; 0 2]
Sym[4 1; 0 4]^(3//2)         # [8 3; 0 8]
```
"""
Base.sqrt(A::StridedMatrix{Sym}) = _matfun_branch(sqrt, A, "sqrt")
Base.sqrt(A::AbstractMatrix{Sym}) = _matfun_branch(sqrt, A, "sqrt")
Base.log(A::StridedMatrix{Sym}) = _matfun_branch(log, A, "log")
Base.log(A::AbstractMatrix{Sym}) = _matfun_branch(log, A, "log")
function Base.:^(A::StridedMatrix{Sym}, p::Union{Rational,AbstractFloat,AbstractIrrational})
    isinteger(p) && return A^Integer(p)
    q = p isa Rational ? Sym(p) : p isa AbstractIrrational ? Sym(p) : p
    _matfun_branch(λ -> λ^q, A, "A^($p)")
end

"""
    pinv(A::AbstractMatrix{Sym})

The Moore–Penrose pseudoinverse of a matrix of expressions, exactly, from the rank
factorization `A = C F` (`C` the pivot columns, `F` the nonzero rows of the reduced row
echelon form): `pinv(A) = F' (F F')⁻¹ (C' C)⁻¹ C'`. Symbols are complex, so `'` conjugates;
the rank is generic, as for [`SymJ.rref`](@ref).

```julia
pinv(Sym[1 2; 2 4])          # [1/25 2/25; 2/25 4/25]
```
"""
function LinearAlgebra.pinv(A::AbstractMatrix{Sym})
    # an invertible square matrix: its inverse (the determinant fraction-free, where
    # row reduction over rational functions took minutes; SymPy #25032)
    if size(A, 1) == size(A, 2) && !iszero(LinearAlgebra.det(A))
        return inv(A)
    end
    R, pivots = _rref_field(A)
    r = length(pivots)
    r == 0 && return zeros(Sym, size(A, 2), size(A, 1))
    C = Matrix{Sym}(A[:, pivots])
    F = R[1:r, :]
    ct(M) = Sym[conj(M[j, i]) for i in axes(M, 2), j in axes(M, 1)]
    map(cancel, ct(F) * inv(F * ct(F)) * inv(ct(C) * C) * ct(C))
end

# Hermitian(A) and isposdef for symbolic matrices (Sym is not a Number, so LinearAlgebra's
# generic hermitian_type did not apply; SymPy #19547). Positive definite by Sylvester's
# criterion: A Hermitian and each leading principal minor positive, decided exactly; an
# undecided sign (a symbol of unknown sign) is an error.
LinearAlgebra.hermitian_type(::Type{Sym}) = Sym
LinearAlgebra.hermitian(a::Sym, ::Symbol) = a              # a diagonal entry, as given
LinearAlgebra.symmetric_type(::Type{Sym}) = Sym
LinearAlgebra.symmetric(a::Sym, ::Symbol) = a              # (Symmetric(A) and SymTridiagonal printed)
function LinearAlgebra.isposdef(A::AbstractMatrix{Sym})
    n = LinearAlgebra.checksquare(A)
    LinearAlgebra.ishermitian(A) || return false
    for k in 1:n
        d = simplify(LinearAlgebra.det(Matrix(A[1:k, 1:k])))
        s = _hassymbol(d) ? (m = _signs(d, Assumptions()); m === nothing ? nothing :
                             m == _POS ? 1 : m & _POS == 0 ? -1 : nothing) : _csign(d)
        s === nothing && throw(ArgumentError("isposdef: the sign of the leading minor $d is not decided; substitute values or use refine"))
        s > 0 || return false
    end
    true
end
LinearAlgebra.isposdef(A::LinearAlgebra.Hermitian{Sym}) = LinearAlgebra.isposdef(Matrix(A))

# symmetry by value, not by form: im*(im + 1) and its conjugate's adjoint -1 + im are
# one number, so ishermitian(im*A) for an anti-Hermitian A was false (== is structural;
# SymPy #9478). Entries equal when their difference expands (or cancels) to 0.
_sym_same(a::Sym, b::Sym) = a == b || iszero(expand(a - b)) || iszero(cancel(a - b))
function LinearAlgebra.ishermitian(A::AbstractMatrix{Sym})
    m, n = size(A)
    m == n || return false
    all(_sym_same(A[i, j], conj(A[j, i])) for j in 1:n for i in j:n)
end
function LinearAlgebra.issymmetric(A::AbstractMatrix{Sym})
    m, n = size(A)
    m == n || return false
    all(_sym_same(A[i, j], A[j, i]) for j in 1:n for i in (j + 1):n)
end

## Permanent

# rows i..m of M, the columns in `used` (a bit set) taken (for permanent)
function _permanent_per(memo, M, m, n, i::Int, used::Int)
    i > m && return ONE
    get(memo, used, nothing) isa Sym && return memo[used]
    terms = Sym[]
    for j in 1:n
        (used >> (j - 1)) & 1 == 1 && continue
        iszero(M[i, j]) && continue
        push!(terms, M[i, j] * _permanent_per(memo, M, m, n, i + 1, used | (1 << (j - 1))))
    end
    memo[used] = expand(_add_many(terms))
end

"""
    SymJ.permanent(A)

The permanent of `A`: `Σ_σ Π_i A[i, σ(i)]` over the injections σ of the rows into the
columns, like the determinant without signs. A matrix with more rows than columns has
the permanent of its transpose, and one with no rows (or no columns) has permanent 1
(SymPy #28539). By recursion over the rows with the used columns as a set, `m C(n, m)`
steps.

```julia
SymJ.permanent(Sym[a b; c d])       # a*d + b*c
```
"""
function permanent(A::AbstractMatrix)
    m, n = size(A)
    m > n && return permanent(permutedims(A))
    m == 0 && return ONE
    n > 30 && throw(ArgumentError("permanent: at most 30 columns"))
    M = Sym[Sym(a) for a in A]
    memo = Dict{Int,Sym}()
    _permanent_per(memo, M, m, n, 1, 0)
end

## Rotation matrices

"""
    SymJ.rotation_matrix(θ)
    SymJ.rotation_matrix(θ, axis)

The matrix of the rotation by the angle `θ` (counterclockwise, the right-hand rule; SymPy
#24528), acting on column vectors: in the plane `[cos θ -sin θ; sin θ cos θ]`; in space
about `axis`, which is `1`, `2`, `3` (or `:x`, `:y`, `:z`) for a coordinate axis, or a
vector `u` for the axis along it (Rodrigues' formula `cos θ I + sin θ [u]ₓ + (1 - cos θ)
u uᵀ`, `u` normalized; its components taken to be real).

```julia
SymJ.rotation_matrix(θ)              # [cos(θ) -sin(θ); sin(θ) cos(θ)]
SymJ.rotation_matrix(θ, :z)          # [cos(θ) -sin(θ) 0; sin(θ) cos(θ) 0; 0 0 1]
SymJ.rotation_matrix(PI/2, [1, 1, 1])
```
"""
function rotation_matrix(θ)
    c, s = cos(Sym(θ)), sin(Sym(θ))
    Sym[c -s; s c]
end
function rotation_matrix(θ, axis::Union{Integer,Symbol})
    k = axis isa Symbol ? findfirst(==(axis), (:x, :y, :z)) : Int(axis)
    (k isa Int && 1 <= k <= 3) || throw(ArgumentError("rotation_matrix: the axis is 1, 2, 3, :x, :y, :z or a vector of length 3"))
    c, s = cos(Sym(θ)), sin(Sym(θ))
    R = Matrix{Sym}(LinearAlgebra.I(3))
    i, j = k == 1 ? (2, 3) : k == 2 ? (3, 1) : (1, 2)   # (y, z), (z, x), (x, y): right-handed
    R[i, i], R[i, j], R[j, i], R[j, j] = c, -s, s, c
    R
end
function rotation_matrix(θ, axis::AbstractVector)
    length(axis) == 3 || throw(ArgumentError("rotation_matrix: the axis is 1, 2, 3, :x, :y, :z or a vector of length 3"))
    v = Sym[Sym(a) for a in axis]
    r2 = _add_many(a^2 for a in v)
    iszero(r2) && throw(ArgumentError("rotation_matrix: the axis vector is zero"))
    u = map(a -> simplify(a / sqrt(r2)), v)
    c, s = cos(Sym(θ)), sin(Sym(θ))
    K = Sym[0 -u[3] u[2]; u[3] 0 -u[1]; -u[2] u[1] 0]
    map(simplify, c * Matrix{Sym}(LinearAlgebra.I(3)) + s * K + (1 - c) * (u * permutedims(u)))
end

## Schur

"""
    schur(A::AbstractMatrix{Sym})

The Schur decomposition `A = Z T Zᴴ` of a matrix of expressions: `Z` unitary, `T` upper
triangular with the eigenvalues on its diagonal (in the order of `eigvals`), with exact
arithmetic (SymPy #28255). Column by column, an eigenvector of the trailing block is
completed to an orthonormal basis (Gram–Schmidt, symbols taken to be real as in
[`qr`](@ref LinearAlgebra.qr)) and the block deflated. The eigenvalues must be found
exactly; a matrix of floats goes to Julia's numeric `schur` (in complex arithmetic).
Returns a `LinearAlgebra.Schur` (`F.T`, `F.Z`, `F.values`, `T, Z, values = F`).

```julia
F = schur(Sym[1 2; 3 4])
F.T                          # [(5 - √33)/2  1; 0  (5 + √33)/2]
```
"""
function LinearAlgebra.schur(A::AbstractMatrix{Sym})
    n = LinearAlgebra.checksquare(A)
    Fl = _float_numeric(A)
    if Fl !== nothing
        S = LinearAlgebra.schur(complex(Fl))
        return LinearAlgebra.Schur(Sym.(S.T), Sym.(S.Z), Sym.(S.values))
    end
    T = Sym[Sym(a) for a in A]
    Z = Matrix{Sym}(LinearAlgebra.I(n))
    LinearAlgebra.istriu(T) && return LinearAlgebra.Schur(T, Z, Sym[T[i, i] for i in 1:n])
    λs = LinearAlgebra.eigvals(T)
    length(λs) == n || throw(ArgumentError("schur: the eigenvalues were not all found exactly"))
    # roots of an irreducible cubic or higher: cube roots (Cardano) or, for three real
    # roots, constants through cos(acos(…)/3); Gram–Schmidt on their eigenvectors does not
    # simplify in reasonable time
    hard(λ) = _has_node(λ, t -> (t.kind == POW && t.args[2].kind == NUMBER && _denominator(t.args[2].num) >= 3) ||
                                (t.kind == MUL && any(p -> p.kind == NUMBER && _denominator(p.num) >= 3, t.exps))) ||
              (!_hassymbol(λ) && _has_node(λ, t -> t.kind == FN))
    any(hard, λs) &&
        throw(ArgumentError("schur: the eigenvalues are roots of a cubic or higher; for a numeric decomposition use schur(N.(A))"))
    for k in 1:(n - 1)
        m = n - k + 1
        B = T[k:n, k:n]
        N = LinearAlgebra.nullspace(map(_qrnorm, B - λs[k] * Matrix{Sym}(LinearAlgebra.I(m))))
        size(N, 2) == 0 && throw(ArgumentError("schur: no eigenvector found for the eigenvalue $(λs[k])"))
        Q = _orthonormal(hcat(N[:, 1:1], Matrix{Sym}(LinearAlgebra.I(m))))
        length(Q) == m || throw(ArgumentError("schur: no orthonormal basis found"))
        W = Matrix{Sym}(LinearAlgebra.I(n))
        W[k:n, k:n] = reduce(hcat, Q)
        T = map(_qrnorm, _adjoint(W) * T * W)
        Z = map(_qrnorm, Z * W)
    end
    for j in 1:n, i in (j + 1):n
        iszero(T[i, j]) || iszero(simplify(T[i, j])) ||
            throw(ArgumentError("schur: entry $i,$j of T did not simplify to 0: $(T[i, j])"))
        T[i, j] = ZERO
    end
    LinearAlgebra.Schur(T, Z, Sym[T[i, i] for i in 1:n])
end
