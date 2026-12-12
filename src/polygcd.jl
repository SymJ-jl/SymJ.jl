# Polynomial GCD over the integers (rational inputs are scaled to integer ones).
#
# Recursive primitive PRS: a polynomial is treated as univariate in its most significant
# active generator x_i, with coefficients that are polynomials in the remaining
# generators (the same `Poly` type, with field i cleared). Because generators before i
# are absent, lex order groups the terms by their power of x_i, so coefficients are
# contiguous runs. Then
#     gcd(a, b) = gcd(cont(a), cont(b)) * pp(PRS(pp(a), pp(b)))
# where cont is the gcd of the coefficients (recursion on fewer generators), pp is the
# primitive part, and each pseudo-remainder is made primitive to control coefficient
# growth.

# most significant generator present in p or q (0 if both are constants)
function _mainvar(p::Poly, q::Poly)
    all = reduce(|, p.monos; init = zero(eltype(p.monos))) | reduce(|, q.monos; init = zero(eltype(q.monos)))
    n = length(p.gens)
    for i in 1:n
        (all >> _shift(p.layout, n, i)) & _fieldmask(p.layout, i) != 0 && return i
    end
    0
end

_deg_in(p::Poly, i::Int) = isempty(p.monos) ? -1 : _exponent(p.monos[1], p.layout, length(p.gens), i)

# coefficients of p as a polynomial in x_i (generators before i absent), highest first
function _coeffs_in(p::Poly{C}, i::Int) where {C}
    n = length(p.gens)
    clear = ~(eltype(p.monos)(_fieldmask(p.layout, i)) << _shift(p.layout, n, i))   # in the word's own width
    out = typeof(p)[]
    k = 1
    while k <= length(p.monos)
        e = _exponent(p.monos[k], p.layout, n, i)
        j = k
        while j < length(p.monos) && _exponent(p.monos[j+1], p.layout, n, i) == e
            j += 1
        end
        push!(out, Poly{C}(p.gens, p.layout, p.monos[k:j] .& clear, p.coefs[k:j]))
        k = j + 1
    end
    out
end

_lc_in(p::Poly{C}, i::Int) where {C} = first(_coeffs_in(p, i))

_positive(p::Poly) = !iszero(p) && sign(p.coefs[1]) < 0 ? -p : p
_isunit(p::Poly) = length(p.monos) == 1 && p.monos[1] == 0 && abs(p.coefs[1]) == 1

function _content_in(p::Poly, i::Int)
    g = zero(p)
    for c in _coeffs_in(p, i)
        g = _gcd(g, c)
        _isunit(g) && break
    end
    g
end

# pseudo-remainder of a by b in x_i, up to a factor that is a power of lc(b)
function _prem(a::Poly{C}, b::Poly{C}, i::Int) where {C}
    db, lcb = _deg_in(b, i), _lc_in(b, i)
    M = eltype(b.monos)
    unit = one(M) << _shift(b.layout, length(b.gens), i)
    r = a
    while !iszero(r) && (dr = _deg_in(r, i)) >= db
        r = lcb * r - _lc_in(r, i) * _mul_term(b, unit * M(dr - db), one(C))
    end
    r
end

function _primpart_in(p::Poly, i::Int)
    c = _content_in(p, i)
    _positive(_isunit(c) ? p : divexact(p, c))
end

# gcd of integer-coefficient polynomials over the same generators, positive lc
function _gcd(a::Poly{C}, b::Poly{C}) where {C}
    a, b = _unify(a, b)
    iszero(a) && return _positive(b)
    iszero(b) && return _positive(a)
    q = _gcd_constant_quick(a, b)
    q === nothing || return q
    i = _mainvar(a, b)
    if i == 0
        g = gcd(_numerator(a.coefs[1]), _numerator(b.coefs[1]))
        return _constpoly(C, a.gens, a.layout, SymNumber(g), _monotype(a))
    end
    _deg_in(a, i) == 0 && return _gcd(a, _content_in(b, i))   # a is free of x_i
    _deg_in(b, i) == 0 && return _gcd(_content_in(a, i), b)
    ca, cb = _content_in(a, i), _content_in(b, i)
    c = _gcd(ca, cb)
    pa = _isunit(ca) ? a : divexact(a, ca)
    pb = _isunit(cb) ? b : divexact(b, cb)
    _deg_in(pa, i) < _deg_in(pb, i) && ((pa, pb) = (pb, pa))
    while true
        _check_deadline()
        r = _prem(pa, pb, i)
        iszero(r) && break
        if _deg_in(r, i) == 0                  # gcd of the primitive parts is 1
            pb = one(pb)
            break
        end
        pa, pb = pb, _primpart_in(r, i)
    end
    _positive(c * _primpart_in(pb, i))
end

# a gcd known to be a constant without the PRS: when a has a generator v that b lacks
# and a coefficient of a in v is a number, the gcd (free of v) divides that number, so it
# is the gcd of all the coefficients (gcd(Q, B - w), w only in the second: the dense
# recursive PRS over the other generators took minutes; SymPy #13126). nothing otherwise.
function _gcd_constant_quick(a::Poly{C}, b::Poly{C}) where {C}
    n = length(a.gens)
    used(p) = reduce(|, p.monos; init = zero(eltype(p.monos)))
    ua, ub = used(a), used(b)
    for (p, up, uo) in ((a, ua, ub), (b, ub, ua))
        for v in 1:n
            sh, fm = _shift(p.layout, n, v), _fieldmask(p.layout, v)
            ((up >> sh) & fm != 0 && (uo >> sh) & fm == 0) || continue
            # the monomials of p by their power of v: one alone, and that a pure power?
            cnt = Dict{Int,Int}()
            pure = Dict{Int,Bool}()
            for m in p.monos
                e = Int((m >> sh) & fm)
                cnt[e] = get(cnt, e, 0) + 1
                pure[e] = (m & ~(eltype(p.monos)(fm) << sh)) == 0
            end
            any(e -> cnt[e] == 1 && pure[e], keys(cnt)) || continue
            g = big(0)
            for c in Iterators.flatten((a.coefs, b.coefs))
                g = gcd(g, big(_numerator(c)))
                isone(g) && break
            end
            return _constpoly(C, a.gens, a.layout, SymNumber(g), _monotype(a))
        end
    end
    nothing
end

# gcd(p, c·m), m a monomial, of integer polynomials: gcd(c, the content of p) times each
# generator of m to the least of its powers in m and in p's terms, in O(terms) (cancel's
# commonest case, a denominator that is a product of powers; the PRS on such a pair, in
# BigInt words, ran for hours). nothing unless one argument is a single nonzero term.
function _gcd_one_term(p::Poly{C}, q::Poly{C}) where {C}
    (iszero(p) || iszero(q)) && return nothing
    length(p.monos) == 1 || ((p, q) = (q, p))
    length(p.monos) == 1 || return nothing
    n, L = length(p.gens), p.layout
    M = eltype(p.monos)
    m = zero(M)
    for i in 1:n
        e = _exponent(p.monos[1], L, n, i)
        e == 0 && continue
        for t in q.monos
            e = min(e, _exponent(t, L, n, i))
            e == 0 && break
        end
        e > 0 && (m |= M(e) << _shift(L, n, i))
    end
    c = big(_numerator(p.coefs[1]))
    for a in q.coefs
        isone(abs(c)) && break
        c = gcd(c, big(_numerator(a)))
    end
    Poly{C}(p.gens, L, [m], [SymNumber(abs(c))])
end

function _integer_scaled(p::Poly{SymNumber})
    any(isfloat, p.coefs) && throw(ArgumentError("gcd is not defined for floating point coefficients"))
    all(_isint, p.coefs) && return p
    l = reduce(lcm, (_denominator(c) for c in p.coefs); init = 1)
    _scale(p, SymNumber(l))
end

"""
    gcd(p::Poly, q::Poly; method = :auto)

Greatest common divisor of polynomials with numeric (exact) coefficients. For integer
inputs the result is the integer gcd, including the gcd of the integer contents, with a
positive leading coefficient. If either input has non-integer rational coefficients,
the result is monic.

The method is Brown's modular algorithm (`method = :dense`), or that with Zippel's
sparse interpolation (`method = :zippel`): much faster when the inputs have few terms
relative to their degrees, as with many variables, and slower when they are dense. The
default `method = :auto` chooses between them by estimating the dense cost. The result
is the same either way (it is verified by division).

`maxtime = s` limits the computation to about `s` seconds, throwing
[`SymJ.TimeLimitExceeded`](@ref) after that (see [`SymJ.with_time_limit`](@ref)).
"""
_check_gcd_method(m::Symbol) = m in (:auto, :dense, :zippel) ? m :
    throw(ArgumentError("the gcd method must be :auto, :dense or :zippel, not :$m"))

# :auto chooses Zippel when the dense method's work, about Π (deg_i + 1) univariate
# gcds over all but the main variable, is large against the size of the inputs: that
# measures sparsity. Measured: dense inputs have ratios near 1 (where Brown is up to 30x
# faster), sparse or many-variable ones 4 and up (where Zippel is 3-100x faster).
function _use_zippel(p::Poly, q::Poly)
    dp, dq = _maxdegs(p), _maxdegs(q)
    act = [i for i in eachindex(dp) if dp[i] > 0 || dq[i] > 0]
    length(act) >= 3 || return false              # bivariate images are dense anyway
    est = prod(Float64(min(dp[i], dq[i]) + 1) for i in act[2:end]; init = 1.0)
    est > 256 && est > 3 * max(length(p.monos), length(q.monos))
end

Base.gcd(p::Poly{SymNumber}, q::Poly{SymNumber}; method::Symbol = :auto, maxtime = nothing) =
    _within(() -> _with_widening(_gcd_poly, p, q; method), maxtime)

# the gcd within the packing of p and q (internal callers: type-stable)
function _gcd_poly(p::Poly{SymNumber}, q::Poly{SymNumber}; method::Symbol = :auto)
    _check_gcd_method(method)
    p, q = _unify(p, q)
    # a monomial argument needs no algorithm; the modular gcd works on UInt64 and UInt128
    # words, BigInt ones take the PRS
    gm = _gcd_one_term(_integer_scaled(p), _integer_scaled(q))
    g = gm !== nothing ? gm : _monotype(p) !== BigInt ?
        _gcd_modular(_integer_scaled(p), _integer_scaled(q);
                     sparse = method === :zippel || (method === :auto && _use_zippel(p, q))) :
        _gcd(_integer_scaled(p), _integer_scaled(q))
    rational = !all(_isint, p.coefs) || !all(_isint, q.coefs)
    rational && !iszero(g) ? _scale(g, inv(g.coefs[1])) : g
end

"""
    lcm(p::Poly, q::Poly; method = :auto)

Least common multiple, normalized like [`gcd`](@ref), whose `method` it takes.
"""
Base.lcm(p::Poly{SymNumber}, q::Poly{SymNumber}; method::Symbol = :auto) =
    _with_widening(_lcm_poly, p, q; method)
function _lcm_poly(p::Poly{SymNumber}, q::Poly{SymNumber}; method::Symbol = :auto)
    p, q = _unify(p, q)
    (iszero(p) || iszero(q)) && return zero(p)
    _positive(divexact(p * q, _gcd_poly(p, q; method)))
end

# (two exact rational numbers: Julia's gcd and lcm of rationals, gcd(2//7, 11//14) =
# 1//14, not the polynomial gcd over ℚ, 1, as for Base.gcd; SymPy #4900)
_isexactnum(a::Sym) = a.kind == NUMBER && isexact(a.num)

"""
    gcd(a::Sym, b::Sym; method = :auto, maxtime = nothing, extension = nothing)
    lcm(a::Sym, b::Sym; method = :auto, extension = nothing)

GCD and LCM of expressions that are polynomials with numeric coefficients in their
symbols, computed through [`Poly`](@ref); `method` and `maxtime` as for polynomials.
Coefficients that are roots of rational numbers (`sqrt(Sym(2))`, `Sym(12)^(1//3)`) are
adjoined to the rationals, as with `extension`: the gcd and the lcm are over the field
the coefficients generate, so `gcd((x + sqrt(2))*(x - 1), (x + sqrt(2))*(x + 3))`, expanded,
is `x + sqrt(2)`.

With `extension` (as for [`factor`](@ref): `im`, a root of a rational number, or a tuple
of them) the gcd and the lcm are over the rationals with those numbers added:
`gcd(x^2 + 1, x^3 + im; extension = im)` is `x - im`, and
`gcd(x^2 - 2, x^2 - 2sqrt(Sym(2))*x + 2; extension = sqrt(Sym(2)))` is `x - sqrt(2)`.
"""
function Base.gcd(a::Sym, b::Sym; method::Symbol = :auto, maxtime = nothing, extension = nothing)
    exts = _extension_list(extension)
    exts === nothing && (exts = _coefficient_extension(a, b))
    exts === nothing || return _within(() -> _with_widening(_gcd_ext, a, b, exts), maxtime)
    _isexactnum(a) && _isexactnum(b) && return Sym(SymNumber(gcd(_rat(a.num), _rat(b.num))))
    _within(() -> _with_widening(() -> Sym(_gcd_poly(_poly_pair(a, b)...; method))), maxtime)
end
function Base.lcm(a::Sym, b::Sym; method::Symbol = :auto, extension = nothing)
    exts = _extension_list(extension)
    exts === nothing && (exts = _coefficient_extension(a, b))
    exts === nothing || return _with_widening(_lcm_ext, a, b, exts)
    _isexactnum(a) && _isexactnum(b) && return Sym(SymNumber(lcm(_rat(a.num), _rat(b.num))))
    _with_widening(() -> Sym(_lcm_poly(_poly_pair(a, b)...; method)))
end

Base.gcd(a::Sym, b::Number; kws...) = gcd(a, Sym(b); kws...)
Base.gcd(a::Number, b::Sym; kws...) = gcd(Sym(a), b; kws...)
Base.lcm(a::Sym, b::Number; kws...) = lcm(a, Sym(b); kws...)
Base.lcm(a::Number, b::Sym; kws...) = lcm(Sym(a), b; kws...)
# three or more, or a vector, folded pairwise as Base's (gcd(2, 4, x) was a MethodError;
# SymPy #5135)
Base.gcd(a::Sym, b::Union{Sym,Number}, c::Union{Sym,Number}, ds::Union{Sym,Number}...; kws...) =
    foldl((u, v) -> gcd(u, v; kws...), (b, c, ds...); init = a)
Base.lcm(a::Sym, b::Union{Sym,Number}, c::Union{Sym,Number}, ds::Union{Sym,Number}...; kws...) =
    foldl((u, v) -> lcm(u, v; kws...), (b, c, ds...); init = a)
Base.gcd(v::AbstractVector{Sym}; kws...) = isempty(v) ? ZERO : foldl((u, w) -> gcd(u, w; kws...), v)
Base.lcm(v::AbstractVector{Sym}; kws...) = isempty(v) ? ONE : foldl((u, w) -> lcm(u, w; kws...), v)

# polynomials with symbolic coefficients (sqrt(2), parameters): through cancel, monic
function Base.gcd(p::Poly, q::Poly)
    gs = _unify_gens(p, q)
    P, Q = Sym(p), Sym(q)
    iszero(P) && return _monic(Q, gs)
    iszero(Q) && return _monic(P, gs)
    a, _ = numer_denom(cancel(P / Q))
    _monic(cancel(P / a), gs)
end
function Base.lcm(p::Poly, q::Poly)
    gs = _unify_gens(p, q)
    (iszero(p) || iszero(q)) && return Poly{Sym}(ZERO, gs)
    G = Sym(gcd(p, q))
    _monic(cancel(Sym(p) * Sym(q) / G), gs)
end
function _monic(e::Sym, gs::Vector{Sym})
    g = Poly{Sym}(expand(e), gs)
    iszero(g) ? g : Poly{Sym}(expand(cancel(Sym(g) / g.coefs[1])), gs)
end

# the roots of rational numbers among the coefficients of a and b (√2, 12^(1/3),
# (-1)^(1/3)), as an `extension` list, when a and b are polynomials in their symbols
# with those numbers in the coefficients; nothing when the coefficients are rational
# (the plain path), or when another kind of atom appears (sin(x): the plain path's error)
function _coefficient_extension(a::Sym, b::Sym)
    gs = Set{Sym}()
    (_numpoly_symbols!(gs, a) && _numpoly_symbols!(gs, b)) && return nothing
    atoms = Set{Sym}()
    (_poly_atoms!(atoms, a) && _poly_atoms!(atoms, b)) || return nothing
    rs = Sym[]
    for t in atoms
        _isnamed(t) && continue
        _is_radical_number(t) || return nothing
        push!(rs, t)
    end
    isempty(rs) ? nothing : Any[r for r in _display_sort(rs)]
end

function _poly_pair(a::Sym, b::Sym)
    gs = Set{Sym}()
    (_numpoly_symbols!(gs, a) && _numpoly_symbols!(gs, b)) ||
        throw(ArgumentError("gcd requires polynomials with numeric coefficients"))
    g = sort!(collect(gs); lt = _lt)
    Poly{SymNumber}(a, g), Poly{SymNumber}(b, g)
end
