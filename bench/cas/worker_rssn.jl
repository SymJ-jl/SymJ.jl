# RSSN (a Rust CAS) through its Julia bindings, v0.3.1 from the GitHub release archive
# (not registered: `Pkg.develop(path = ".../RSSN")` into env_rssn, see README). Requests go
# to RSSN as text, `op(args...)`, and are reduced by `compute`; answers come back as text,
# read as Julia expressions for the counts the checks need and for their values.
const T_START = time()
using RSSN
const S = Session()
const NAMES = (:x, :y, :z, :w, :t, :a, :b, :c, :d, :n,
               :v1, :v2, :v3, :v4, :v5, :v6, :v7, :v8, :v9, :v10, :v11, :v12)
const VAR = Dict{Symbol,Any}(v => sym(S, string(v)) for v in NAMES)
VAR[:π], VAR[:ℯ] = parse_term(S, "pi"), parse_term(S, "E")
EXACT(k) = k isa Integer || k isa Rational ? RSSN.term(S, k) : parse_term(S, string(k))
tx(e) = e isa RSSN.Term ? RSSN.text(e) : e isa Real && isinf(e) ? (e > 0 ? "oo" : "-oo") : string(e)
# op(args...) reduced, as a term
call(op, args...) = compute(parse_term(S, string(op, "(", join(map(tx, args), ", "), ")"))).term

EXPAND(f) = call(:expand, f)
GCD(f, g) = call(:pgcd, f, g, VAR[:x])
CANCEL(f) = call(:cancel, f)
APART(f, x) = call(:apart, f, x)
DIFF(f, x, n) = call(:diffn, f, x, n)
INTEGRATE(f, x) = call(:integral, f, x)
function LIMIT(f, x, x0, dir)
    x0 isa Real && isinf(x0) || dir === :both ? call(:limit, f, x, x0) :
        call(:limit, f, x, x0, dir === :+ ? "plus" : "minus")
end
# solutions: the elements of list(...)
elements(t) = (e = jl(RSSN.text(t)); e isa Expr && e.head === :call && e.args[1] === :list ?
    [rt(a) for a in e.args[2:end]] : [t])
SOLVE(l, r, x) = elements(call(:solve, "($(tx(l))) - ($(tx(r)))", x))
function LINSOLVE(eqs, vars)
    out = call(:solve, "list(" * join(("($(tx(l))) - ($(tx(r)))" for (l, r) in eqs), ", ") * ")",
               "list(" * join(map(tx, vars), ", ") * ")")
    e = jl(RSSN.text(out))
    # list(x = 1, y = 2), list(1, 2) or list(list(1, 2))
    (e isa Expr && e.args[1] === :list) || error("no solution: $(RSSN.text(out))")
    xs = e.args[2:end]
    length(xs) == 1 && xs[1] isa Expr && xs[1].args[1] === :list && (xs = xs[1].args[2:end])
    [rt(a isa Expr && a.head === :(=) ? a.args[2] : a) for a in xs]
end
function FACTOR(f)
    e = jl(RSSN.text(call(:factor, f)))
    unit, fs = big(1), Tuple{Any,Int}[]
    # (a leading minus: -(f), a unit -1)
    if e isa Expr && e.head === :call && e.args[1] === :- && length(e.args) == 2
        unit, e = big(-1), e.args[2]
    end
    for q in (e isa Expr && e.head === :call && e.args[1] === :* ? e.args[2:end] : [e])
        b, m = q isa Expr && q.head === :call && q.args[1] === :^ && q.args[3] isa Integer ? (q.args[2], q.args[3]) : (q, 1)
        if b isa Number
            unit *= b^m
        else
            push!(fs, (rt(b), m))
        end
    end
    (EXACT(unit), fs)
end
# an answer left as the request (integral(...), limit(...), ...) is unsolved
const OPNAME = Dict(:integrate => "integral", :limit => "limit", :gcd => "pgcd", :cancel => "cancel",
                    :apart => "apart", :expand => "expand", :diff => "diffn", :factor => "factor")
function UNSOLVED(op, out)
    out isa RSSN.Term || return false
    s = RSSN.text(out)
    haskey(OPNAME, op) && occursin(OPNAME[op] * "(", s) && return true
    op === :limit && occursin(r"undefined|nan|zoo", s)
end

# a Julia expression (read from RSSN's text) back as RSSN text: explicit * (Julia prints
# 2x), and RSSN's ln, E, pi, I
rstr(e::Symbol) = e === :ℯ ? "E" : e === :π ? "pi" : e === :im ? "I" : e === :Inf ? "oo" : string(e)
rstr(e::Number) = e isa Rational ? "($(numerator(e))/$(denominator(e)))" : e < 0 ? "($e)" : string(e)
function rstr(e::Expr)
    e.head === :call || error("unexpected $(e.head)")
    f, as = e.args[1], map(rstr, e.args[2:end])
    f in (:+, :*, :/, :^) && length(as) >= 2 && return "(" * join(as, " $f ") * ")"
    f === :- && return length(as) == 1 ? "(-$(as[1]))" : "(" * join(as, " - ") * ")"
    string(f === :log && length(as) == 1 ? "ln" : f, "(", join(as, ", "), ")")
end
rt(e) = parse_term(S, rstr(e))
Base.inv(t::RSSN.Term) = EXACT(1) / t

# RSSN's text read as Julia: ln, E, pi, I as Julia's
jl(s::AbstractString) = Meta.parse(replace(s, r"\bln\(" => "log(", r"\bE\b" => "ℯ", r"\bpi\b" => "π",
                                            r"\bI\b" => "im", r"\boo\b" => "Inf"))
const EVMOD = Module()
Core.eval(EVMOD, :(using SpecialFunctions))
Core.eval(EVMOD, :(erfi(z) = -im * erf(im * z); ei(z) = expinti(z); li(z) = expinti(log(z))))
function EVAL(ex, vals)
    ex isa Number && return ex
    if ex isa RSSN.Term
        v = try
            if all(x -> x isa Real, values(vals))
                eval_term(ex, Dict(string(k) => Float64(x) for (k, x) in vals))
            else
                eval_term(ex, Dict(string(k) => ComplexF64(x) for (k, x) in vals))
            end
        catch
            nothing
        end
        v isa Number && !isnan(abs(v)) && return v
    end
    e = jl(RSSN.text(ex))
    for conv in (p -> big(complex(p)), p -> complex(Float64(real(p)), Float64(imag(p))))
        body = Expr(:let, Expr(:block, (:($(Symbol(v)) = $(conv(p))) for (v, p) in vals)...), e)
        u = try Core.eval(EVMOD, body) catch; nothing end
        u isa Number && !isnan(abs(u)) && return u
    end
    nothing
end
# the terms of a sum: + and binary - flattened (a - b + c parses as (a - b) + c)
nterms(e) = e isa Expr && e.head === :call && (e.args[1] === :+ || (e.args[1] === :- && length(e.args) == 3)) ?
    sum(nterms, e.args[2:end]) : 1
NTERMS(ex) = nterms(jl(RSSN.text(ex)))
function DENDEG(ex, x)
    e = jl(RSSN.text(ex))
    (e isa Expr && e.head === :call && e.args[1] === :/) || return 0
    d = call(:degree, rt(e.args[3]), x)
    parse(Int, RSSN.text(d))
end
CLEARCACHE() = nothing
VERSIONS() = [("RSSN", string(pkgversion(RSSN)))]
include("core.jl")
