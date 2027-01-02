# RootOf: a root of a polynomial as an object, where radicals do not say it (degree 5 and
# above) or are not wanted. Two meanings, as Maple's:
#
#   RootOf(p, x, k)  the k-th root of p, a number: p has rational coefficients, and its
#                    roots are counted with the real ones first, in increasing order, then
#                    the others by real part, then by the size of the imaginary part,
#                    the negative imaginary part before the positive (multiple roots
#                    repeated);
#   RootOf(p, x)     some root of p, not said which: an algebraic object, known only by
#                    p(α) = 0. p's coefficients may have symbols.
#
# The node is the function RootOf of p's coefficients, the highest degree first, and the
# index last (0 for some root): no bound variable, so substitution and free symbols need
# no care. An indexed root is stored against its minimal polynomial, the irreducible
# factor of p it belongs to, with its index among that factor's roots: equal roots are
# equal expressions. A rational root is the number, and a root of a quadratic factor is
# written with a square root.

const _ROOTVAR = Sym(:_Z)                              # the variable RootOf is printed with
_isrootof(e::Sym) = e.kind == FN && e.name === :RootOf
_rootof_index(e::Sym) = _toint(e.args[end].num)
# the coefficients, the constant first
_rootof_coefs(e::Sym) = reverse(e.args[1:(end-1)])
_rootof_poly(e::Sym, x::Sym) = (c = _rootof_coefs(e); _add_many(Sym[c[k] * x^(k - 1) for k in eachindex(c)]))

# p's coefficients in its one generator, the constant first
function _dense_coefs(P::Poly{C}) where {C}
    c = fill(ZERO, degree(P) + 1)
    for (m, q) in zip(P.monos, P.coefs)
        c[_exponent(m, P.layout, 1, 1)+1] = Sym(q)
    end
    c
end

# the roots of the squarefree polynomial with integer coefficients c (the constant first)
# to about 70 digits, a real root with imaginary part 0, in RootOf's order. Kept: a value
# is asked for at every occurrence of a RootOf in an expression, and again at each
# precision N tries.
const _ROOTS_CACHE = Dict{Vector{BigInt},Vector{Complex{BigFloat}}}()
const _ROOTS_LOCK = ReentrantLock()
function _ordered_roots(c::Vector{BigInt})
    z = lock(() -> get(_ROOTS_CACHE, c, nothing), _ROOTS_LOCK)
    z === nothing || return z
    z = _ordered_roots_compute(c)
    lock(_ROOTS_LOCK) do
        length(_ROOTS_CACHE) >= 512 && empty!(_ROOTS_CACHE)
        _ROOTS_CACHE[copy(c)] = z
    end
    z
end
function _ordered_roots_compute(c::Vector{BigInt})
    setprecision(BigFloat, 256) do
        C = Complex{BigFloat}
        n = length(c) - 1
        m = C[C(a) / c[end] for a in c]
        # as _numeric_roots: the iteration in Float64 unless the coefficients are out of
        # its range or the degree is high, then Newton's method at 256 bits
        nzm = [abs(b) for b in m if !iszero(b)]
        wide = any(b -> !(1e-290 < b < 1e290), nzm) || maximum(nzm) / minimum(nzm) > 1e80 || n >= 16
        z = (wide ? _aberth(m, 1e-60) : C.(_aberth(ComplexF64.(m), 1e-15)))::Vector{C}
        dm = C[k * m[k+1] for k in 1:n]
        for k in eachindex(z)
            for _ in 1:12
                _check_deadline()
                d = evalpoly(z[k], dm)
                iszero(d) && break
                δ = evalpoly(z[k], m) / d
                z[k] -= δ
                abs(δ) <= big(2.0)^-240 * max(1, abs(z[k])) && break
            end
            abs(imag(z[k])) <= big(10.0)^-40 * max(1, abs(z[k])) && (z[k] = C(real(z[k])))
        end
        sort!(z; lt = _root_lt)
    end
end
function _root_lt(a::Complex{BigFloat}, b::Complex{BigFloat})
    ra, rb = iszero(imag(a)), iszero(imag(b))
    ra != rb && return ra
    ra && return real(a) < real(b)
    tol = big(10.0)^-30 * max(1, abs(a), abs(b))
    abs(real(a) - real(b)) > tol && return real(a) < real(b)
    abs(abs(imag(a)) - abs(imag(b))) > tol && return abs(imag(a)) < abs(imag(b))
    imag(a) < imag(b)
end

# the j-th root of the irreducible f (integer coefficients, positive leading coefficient)
function _rootof_node(f::Poly{SymNumber}, j::Int)
    c = _dense_coefs(f)
    n = length(c) - 1
    n == 1 && return -c[1] / c[2]
    if n == 2
        D = c[2]^2 - 4 * c[3] * c[1]
        return (-c[2] + (j == 1 ? -1 : 1) * sqrt(D)) / (2 * c[3])
    end
    _mkfn_node(:RootOf, Sym[reverse(c); Sym(j)])
end

"""
    SymJ.RootOf(p, x, k)
    SymJ.RootOf(p, x)

A root of the polynomial `p` in `x`, as an object. Not exported.

`RootOf(p, x, k)` is the `k`-th root, a number. `p` has rational coefficients; its roots
are counted with the real ones first, in increasing order, then the others by real part,
by the size of the imaginary part, and the negative imaginary part before the positive.
The result is kept against the root's minimal polynomial, so equal roots are equal:
`RootOf((x^5 - x - 1)*(x - 2), x, 1) == RootOf(x^5 - x - 1, x, 1)`. A rational root is
that number, and a root of a quadratic factor is written with a square root.
[`N`](@ref) and [`SymJ.evalf`](@ref) give its value, and
[`SymJ.minimal_polynomial`](@ref) its polynomial.

`RootOf(p, x)` is some root of `p`, not said which, as Maple's `RootOf`: known only by
`p(α) = 0`, and with no numeric value. The coefficients of `p` may have symbols.

[`expand`](@ref) and [`simplify`](@ref) reduce a power of a root, from the degree of its
polynomial on, by the polynomial: `expand(r^5)` is `r + 1` for the `r` below. A power is
not reduced when it is written, and `1/r` is kept (`cancel(1/r; extension = r)` writes it
as a polynomial in `r`).

Either may be given to [`factor`](@ref), [`gcd`](@ref), [`cancel`](@ref) and
[`apart`](@ref) as `extension` (the second when `p` is irreducible over the rationals).

```julia
r = SymJ.RootOf(x^5 - x - 1, x, 1)       # RootOf(_Z^5 - _Z - 1, 1), the real root
N(r)                                     # 1.1673039782614187
SymJ.RootOf(x^2 - 2, x, 1)               # -sqrt(2)
factor(x^5 - x - 1; extension = r)       # (x - r)*(a quartic in x and r)
SymJ.RootOf(x^3 + a*x + 1, x)            # RootOf(_Z^3 + a*_Z + 1)
```
"""
function RootOf(p, x::Sym, k::Integer)
    _isnamed(x) || throw(ArgumentError("RootOf: $x is not a symbol"))
    P = try
        Poly{SymNumber}(expand(Sym(p)), Sym[x])
    catch err
        err isa ArgumentError || rethrow()
        throw(ArgumentError("RootOf: with an index, $p must be a polynomial in $x with rational coefficients"))
    end
    (all(isexact, P.coefs) && degree(P) >= 1) ||
        throw(ArgumentError("RootOf: with an index, $p must be a polynomial in $x with rational coefficients"))
    n = degree(P)
    1 <= k <= n || throw(ArgumentError("RootOf: the index $k is not in 1:$n"))
    _, facs = _factor_poly(_integer_scaled(P))
    found = Tuple{Complex{BigFloat},Int,Int}[]           # (root, factor, index within the factor)
    for (i, (f, m)) in enumerate(facs)
        zs = _ordered_roots(BigInt[big(_numerator(c.num)) for c in _dense_coefs(f)])
        for (j, z) in enumerate(zs), _ in 1:m
            push!(found, (z, i, j))
        end
    end
    sort!(found; lt = (u, v) -> _root_lt(u[1], v[1]))
    _, i, j = found[k]
    _rootof_node(facs[i].first, j)
end
function RootOf(p, x::Sym)
    _isnamed(x) || throw(ArgumentError("RootOf: $x is not a symbol"))
    P = Poly(expand(Sym(p)), x)
    degree(P) >= 1 || throw(ArgumentError("RootOf: $p has no $x"))
    if P isa Poly{SymNumber} && all(isexact, P.coefs)
        P = _integer_scaled(P)
        g = reduce(gcd, (big(_numerator(c)) for c in P.coefs))
        P = _scale(P, SymNumber((sign(P.coefs[1]) < 0 ? -1 : 1) // g))
    end
    c = _dense_coefs(P)
    length(c) == 2 && return -c[1] / c[2]
    _mkfn_node(:RootOf, Sym[reverse(c); ZERO])
end

"""
    SymJ.allvalues(ex)

The values of `ex` for each root of each `RootOf(p, x)` in it (some root, not said which),
as a vector. For `RootOf(p, x)` itself, all the roots of `p`, in the order of
`RootOf(p, x, k)` for `k = 1, 2, …`: the real ones first, in increasing order, then the
others (see [`SymJ.RootOf`](@ref)); a multiple root is repeated. An expression with
several such roots gives a value for each combination of their roots, the first root (in
SymJ's order of expressions) changing slowest. An expression with none is its own one
value. The polynomials must have rational coefficients. Not exported.

The name is Maple's: its `allvalues` turns an expression with `RootOf`s into the list of
its possible values in the same way, and `RootOf(p, x)` follows Maple's `RootOf`. (SymPy's
nearest is `Poly.all_roots`, for a polynomial's roots alone.)

```julia
@syms x
v = SymJ.RootOf(x^5 - x - 1, x)      # some root
SymJ.allvalues(v)                    # [RootOf(_Z^5 - _Z - 1, 1), …, RootOf(_Z^5 - _Z - 1, 5)]
SymJ.allvalues(SymJ.RootOf(x^2 - 2, x) + 1)    # [1 - sqrt(2), 1 + sqrt(2)]
```
"""
function allvalues(ex)
    e = Sym(ex)
    found = Sym[]
    _some_roots!(found, e)
    isempty(found) && return Sym[e]
    sort!(found; lt = _lt)
    vals = [_rootof_all(r) for r in found]
    out = Sym[]
    # the first root changing slowest: the product over the roots in reverse
    for combo in Iterators.product(reverse(vals)...)
        vs = reverse(combo)
        push!(out, replace(e, (found[i] => vs[i] for i in eachindex(found))...))
    end
    out
end

# the distinct RootOf(p, x) (no index) in e, pushed to found
function _some_roots!(found::Vector{Sym}, e::Sym)
    if _isrootof(e)
        _rootof_index(e) == 0 && !any(f -> _eq(f, e), found) && push!(found, e)
        return found
    end
    foreach(a -> _some_roots!(found, a), e.args)
    found
end

# all the roots of the polynomial of the RootOf node r (no index), in RootOf's order
function _rootof_all(r::Sym)
    c = _rootof_coefs(r)
    all(ci -> ci.kind == NUMBER && isexact(ci.num), c) ||
        throw(ArgumentError("allvalues: $r has a polynomial without rational coefficients; its roots cannot be ordered"))
    p = _rootof_poly(r, _ROOTVAR)
    Sym[RootOf(p, _ROOTVAR, k) for k in 1:(length(c)-1)]
end

# the value: the arguments are the node's, numbers (the integers as integers)
function _rootof_value(args...)
    k = Int(real(args[end]))
    k == 0 && throw(DomainError(k, "RootOf without an index is some root, not said which: it has no value"))
    all(a -> isinteger(real(a)) && iszero(imag(a)), args) || throw(DomainError(args, "RootOf: the coefficients are not integers"))
    c = BigInt[big(real(a) isa Integer ? real(a) : round(BigInt, real(a))) for a in reverse(args[1:(end-1)])]
    z = _ordered_roots(c)[k]
    T = any(a -> a isa Union{BigFloat,Complex{BigFloat}}, args) ? BigFloat : Float64
    # at a precision beyond the kept roots' (N raising it to decide a zero): Newton's
    # method from the kept root, at that precision
    if T === BigFloat && precision(BigFloat) > 250
        isreal0 = iszero(imag(z))
        z = Complex{BigFloat}(z)
        dc = BigInt[j * c[j+1] for j in 1:(length(c)-1)]
        tol = big(2.0)^(8 - precision(BigFloat))
        for _ in 1:20
            δ = evalpoly(z, c) / evalpoly(z, dc)
            z -= δ
            abs(δ) <= tol * max(1, abs(z)) && break
        end
        isreal0 && (z = Complex{BigFloat}(real(z)))
    end
    iszero(imag(z)) && !any(a -> a isa Complex, args) ? T(real(z)) : Complex{T}(z)
end
register_function!(:RootOf; julia = _rootof_value)

_show_rootof(io::IO, x::Sym) = (k = _rootof_index(x);
    print(io, "RootOf(", sprint(_show, _rootof_poly(x, _ROOTVAR), 0), k == 0 ? "" : ", $k", ")"))

## arithmetic: powers reduced by the polynomial

# the product of u and v, polynomials in α of degree below n as coefficient vectors (the
# constant first), where α^n = Σ red[k] α^(k-1)
function _rootof_mul(u::Vector{Sym}, v::Vector{Sym}, red::Vector{Sym})
    n = length(red)
    w = fill(ZERO, n)
    s = v
    for k in 1:n
        _eq(u[k], ZERO) || (w = Sym[_expand(w[j] + u[k] * s[j]) for j in 1:n])
        k == n && break
        t = s[n]                                           # s times α
        s = Sym[ZERO; s[1:(n-1)]]
        _eq(t, ZERO) || (s = Sym[_expand(s[j] + t * red[j]) for j in 1:n])
    end
    w
end
# α^e for the RootOf α, as a polynomial in α of degree below its polynomial's; nothing
# where it is not reduced (a leading coefficient with symbols; an inverse of a root that
# may be zero)
function _rootof_power(α::Sym, e::Int)
    c = _rootof_coefs(α)
    n = length(c) - 1
    c[end].kind == NUMBER || return nothing
    red = Sym[_expand(-c[k] / c[end]) for k in 1:n]
    v = fill(ZERO, n)
    if e >= 0
        v[2] = ONE                                         # α (n is at least 2)
    else
        (c[1].kind == NUMBER && iszero(c[1].num)) && return nothing
        c[1].kind == NUMBER || all(_isnamed, free_symbols(c[1])) || return nothing
        for k in 1:n                                       # 1/α = -(c₁ + c₂ α + …)/c₀
            v[k] = _expand(-c[k+1] / c[1])
        end
    end
    r = fill(ZERO, n)
    r[1] = ONE
    m = abs(e)
    while m > 0
        _check_deadline()
        isodd(m) && (r = _rootof_mul(r, v, red))
        m >>= 1
        m > 0 && (v = _rootof_mul(v, v, red))
    end
    _add_many(Sym[r[k] * α^(k - 1) for k in 1:n])
end

# ex with each power of a RootOf from its degree on reduced by its polynomial, and the
# result expanded; with inverses, the negative powers too (a polynomial in the root)
function _rootof_reduce(ex::Sym; inverses::Bool = false)::Sym
    cache = Dict{Tuple{Sym,Int},Union{Sym,Nothing}}()
    for _ in 1:4
        changed = false
        new = _replace_walk(ex) do t
            (t.kind == POW && _isrootof(t.args[1]) && t.args[2].kind == NUMBER && _isint(t.args[2].num)) || return nothing
            α = t.args[1]
            abs(t.args[2].num) <= 10^6 || return nothing
            e = _toint(t.args[2].num)
            (e >= length(α.args) - 2 || (inverses && e < 0)) || return nothing
            v = get!(() -> _rootof_power(α, e), cache, (α, e))
            v === nothing || (changed = true)
            v
        end
        changed || return ex
        ex = _expand(new)
    end
    ex
end
