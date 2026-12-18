# Printing. Output is valid Julia syntax where possible (`im`, `π`, `ℯ`, `sqrt`, `exp`).
#
# Printing does no algebra: no factor, expand, subs, simplify or the like; what needs
# them is worked out when the expression is made. Error messages everywhere interpolate
# expressions, so whatever show calls, `sin` and `expand` may call too as far as the
# compiler knows: with factor and subs here, a package that invalidates any of that code
# (ForwardDiff, Plots) made the first `sin(x)` recompile for seconds.

const P_ADD, P_MUL, P_POW, P_ATOM = 1, 2, 3, 4

# (on Julia 1.12, behind an inference barrier: error messages all over SymJ interpolate
# expressions, and with a direct call show tied Base's printing code into SymJ's large
# recursive cycle. A package loaded before SymJ that adds an AbstractArray method (Test's
# GenericArray `similar`, JSON) invalidated that printing code in SymJ's package image,
# and 1.12 re-inferred the whole cycle: minutes for the first call, or a dependent
# package's precompile that never finished; #230. Not on 1.13, which has no such problem,
# and where the barrier made the RischIntegrate extension's precompile with code coverage
# take 15 times as long: over CI's hour on macOS.)
@static if VERSION < v"1.13-"
    Base.show(io::IO, x::Sym) = Base.inferencebarrier(_show_entry)(io, x)
else
    Base.show(io::IO, x::Sym) = _show_entry(io, x)
end
_show_entry(io::IO, x::Sym) = _SHOW_MEMO[] === nothing ?
    with(() -> _show(io, x, 0), _SHOW_MEMO => (IdDict{Sym,String}(), IdDict{Sym,Float64}(), IdDict{Sym,String}())) : _show(io, x, 0)

# within one show: the subexpressions' strings and degrees that order terms, each found
# once (sorting a sum's terms printed each subexpression again at every level above it:
# exponential for a deep tower of radicals; SymPy #24565)
# (the third: a term's sort key, its printed form as a product without the coefficient,
# by the sum's key for the term: the term itself is built anew at each printing, and its
# key printed again at every level above made the time double with each level of nesting)
const _SHOW_MEMO = ScopedValue{Union{Nothing,Tuple{IdDict{Sym,String},IdDict{Sym,Float64},IdDict{Sym,String}}}}(nothing)
function _memo_str(x::Sym)
    m = _SHOW_MEMO[]
    m === nothing ? sprint(_show, x, 0) : get!(() -> sprint(_show, x, 0), m[1], x)
end

# a bound symbol printed as another (DifferenceRoot's recurrence, in the variable it is
# applied to): the kept strings are by subexpression, so they start anew under a renaming
const _SHOW_RENAME = ScopedValue{Union{Nothing,Pair{Sym,Sym}}}(nothing)
function _shown(x::Sym)
    r = _SHOW_RENAME[]
    r !== nothing && x.kind == SYMBOL && _eq(x, r.first) ? r.second : x
end
function _show_renamed(f, r::Pair{Sym,Sym})
    r = r.first => _shown(r.second)                # (inside another renaming)
    _eq(r.first, r.second) && return f()
    with(f, _SHOW_RENAME => r, _SHOW_MEMO => (IdDict{Sym,String}(), IdDict{Sym,Float64}(), IdDict{Sym,String}()))
end
Base.show(io::IO, ::MIME"text/plain", x::Sym) = show(io, x)

# (_isneg, from patterns.jl: false for NaN, whose sign is not an integer)
_negexp(e::Sym) = (e.kind == NUMBER || e.kind == MUL) && _isneg(e.num)
_ishalf(e::Sym) = e.kind == NUMBER && !isfloat(e.num) && e.num == SymNumber(1 // 2)

# precedence of the printed form of x
function _prec(x::Sym)
    k = x.kind
    if k == NUMBER
        _isneg(x.num) && return P_ADD
        return _isint(x.num) || isfloat(x.num) ? P_ATOM : P_MUL
    end
    k == ADD && return P_ADD
    k == MUL && return _isneg(x.num) ? P_ADD : P_MUL
    if k == POW
        b, e = x.args
        _negexp(e) && return P_MUL
        (b === E || _ishalf(e)) && return P_ATOM
        return P_POW
    end
    P_ATOM
end

function _show(io::IO, x::Sym, p::Int)
    wrap = _prec(x) < p
    wrap && print(io, "(")
    k = x.kind
    if k == NUMBER
        _show_num(io, x.num)
    elseif k == SYMBOL || k == PARAMETER
        print(io, _shown(x).name)
    elseif k == CONSTANT
        print(io, x.name === :pi ? "π" : x.name === :E ? "ℯ" : x.name)
    elseif k == ADD
        _show_add(io, x)
    elseif k == MUL
        _show_mul(io, x.num, x.args, x.exps)
    elseif k == POW
        b, e = x.args
        _negexp(e) ? _show_mul(io, N1, x.args[1:1], x.args[2:2]) : _show_pow(io, b, e)
    elseif x.name === :piecewise
        _show_piecewise(io, x)
    elseif x.name === :RootOf && length(x.args) >= 3
        _show_rootof(io, x)
    elseif x.name === :DifferenceRoot && length(x.args) >= 8
        _show_droot(io, x)
    elseif _iscond(x)
        _show_cond(io, x)
    elseif x.name === :_slot
        print(io, ("~", "~!", "~~", "~~~")[_toint(x.args[2].num)], x.args[1].name)
    elseif x.name === :_hslot
        print(io, "(~", x.args[1].name, ")(")
        join(io, (sprint(_show, a, 0) for a in x.args[2:end]), ", ")
        print(io, ")")
    elseif (d = _deriv_at(x)) !== nothing
        print(io, d[1], "'"^d[2], "(", sprint(_show, d[3], 0), ")")
    elseif x.name === :Derivative && length(x.args) == 3
        # the derivative in v taken at v = a, as the call that makes it: Derivative(f, v, a)
        # read as SymPy's a-th derivative (#26958)
        f, v, a = (sprint(_show, t, 0) for t in x.args)
        print(io, "Derivative(", f, ", ", v, ")(", v, " => ", a, ")")
    elseif _isdefint(x)                         # as integrate takes it: Integral(f, (y, a, b))
        f, v, a, b = (sprint(_show, t, 0) for t in x.args)
        print(io, "Integral(", f, ", (", v, ", ", a, ", ", b, "))")
    else
        print(io, x.name === :atan2 ? :atan : x.name, "(")
        join(io, (sprint(_show, a, 0) for a in x.args), ", ")
        print(io, ")")
    end
    wrap && print(io, ")")
    nothing
end

# Derivative(f(v), v, a), Derivative(Derivative(f(v), v), v, a), …: (f, k, a), printed
# f'(a), f''(a) as the SymFunction derivative notation
function _deriv_at(x::Sym)
    (x.kind == FN && x.name === :Derivative && length(x.args) == 3) || return nothing
    f, v, a = x.args
    k = 1
    while f.kind == FN && f.name === :Derivative && length(f.args) == 2 && _eq(f.args[2], v)
        f, k = f.args[1], k + 1
    end
    (f.kind == FN && length(f.args) == 1 && _eq(f.args[1], v)) || return nothing
    f.name, k, a
end

function _show_num(io::IO, n::SymNumber)
    # (each float type on its own: a print of Union{Float64, BigFloat} reached Base's float
    # printing through an abstract IOBuffer, and a package adding lastindex methods, as
    # JSON does, then discarded every compiled show and what calls it, on Julia 1.14)
    if _isbigfloat(n)
        print(io, n.big::BigFloat)
    elseif isfloat(n)
        print(io, n.f)
    elseif _isint(n)
        print(io, _numerator(n))
    else
        print(io, _numerator(n), "/", _denominator(n))
    end
end

function _show_pow(io::IO, b::Sym, e::Sym)
    if b === E
        print(io, "exp(")
        _show(io, e, 0)
        print(io, ")")
    elseif _ishalf(e)
        if b == MINUS_ONE
            print(io, "im")
        else
            print(io, "sqrt(")
            _show(io, b, 0)
            print(io, ")")
        end
    else
        _show(io, b, P_ATOM)
        print(io, "^")
        _show(io, e, P_ATOM)
    end
end

_factor_str(b::Sym, e::Sym) = _isone(e) ? sprint(_show, b, P_MUL) : sprint(_show_pow, b, e)

function _show_mul(io::IO, c::SymNumber, bases::Vector{Sym}, exps::Vector{Sym})
    num, den = String[], String[]
    for (b, e) in _display_sort_pairs(bases, exps)
        _negexp(e) ? push!(den, _factor_str(b, -e)) : push!(num, _factor_str(b, e))
    end
    neg = _isneg(c)
    c = abs(c)
    if isfloat(c)
        # always shown: 1.0*k is not k, and printing it as k hid that (SymPy #27198)
        pushfirst!(num, _isbigfloat(c) ? string(c.big::BigFloat) : string(c.f))
    else
        isone(_numerator(c)) || pushfirst!(num, string(_numerator(c)))
        isone(_denominator(c)) || pushfirst!(den, string(_denominator(c)))
    end
    neg && print(io, "-")
    print(io, isempty(num) ? "1" : join(num, "*"))
    if !isempty(den)
        print(io, "/")
        length(den) == 1 ? print(io, den[1]) : print(io, "(", join(den, "*"), ")")
    end
end

function _show_add(io::IO, x::Sym)
    terms = Sym[_with_coef(x.coefs[i], x.args[i]) for i in eachindex(x.args)]
    # (as _display_sort, the sort keys kept by the sum's own keys)
    keys = [(-_degree(terms[i]), _sortstring(terms[i], x.args[i])) for i in eachindex(terms)]
    terms = terms[sortperm(keys)]
    iszero(x.num) || push!(terms, Sym(x.num))
    for (i, t) in enumerate(terms)
        s = sprint(_show, t, P_ADD)
        if i == 1
            print(io, s)
        elseif startswith(s, "-")
            print(io, " - ", chop(s; head = 1, tail = 0))
        else
            print(io, " + ", s)
        end
    end
end

## display order: higher degree first, then by printed form

function _degree(x::Sym)::Float64
    m = _SHOW_MEMO[]
    m === nothing ? _degree_raw(x) : get!(() -> _degree_raw(x), m[2], x)
end
function _degree_raw(x::Sym)::Float64
    k = _shown(x).kind
    k == SYMBOL && return 1.0
    k == PARAMETER && return 0.0      # order terms by the variables: a*x^2 + b*x + c
    (k == NUMBER || k == CONSTANT || k == FN) && return 0.0
    k == ADD && return maximum(_degree, x.args)
    if k == MUL
        return sum(_degree(_mkpow(x.args[i], x.exps[i])) for i in eachindex(x.args))
    end
    b, e = x.args
    _degree(b) * (e.kind == NUMBER ? Float64(e.num) : 1.0)
end

function _display_sort(xs::Vector{Sym})::Vector{Sym}
    keys = [(-_degree(x), _sortstring(x)) for x in xs]
    xs[sortperm(keys)]
end

function _display_sort_pairs(bases::Vector{Sym}, exps::Vector{Sym})
    keys = [(bases[i].kind == NUMBER ? 0 : 1, _memo_str(bases[i])) for i in eachindex(bases)]
    p = sortperm(keys)
    zip(bases[p], exps[p])
end

# sort key that ignores a leading coefficient, so `2x` sorts with `x`
function _sortstring(x::Sym)
    x.kind == MUL || return _memo_str(x)
    m = _SHOW_MEMO[]
    m === nothing ? sprint(_show_mul, N1, x.args, x.exps) : get!(() -> sprint(_show_mul, N1, x.args, x.exps), m[3], x)
end
# the same for the term t of a sum, the coefficient times key: kept by key
function _sortstring(t::Sym, key::Sym)
    (t === key || t.kind != MUL) && return _sortstring(t)
    m = _SHOW_MEMO[]
    m === nothing ? sprint(_show_mul, N1, t.args, t.exps) : get!(() -> sprint(_show_mul, N1, t.args, t.exps), m[3], key)
end
