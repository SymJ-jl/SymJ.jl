# Inference leaks into SymJ from code outside it

## The problem

SymJ's methods call one another in one large cycle (`>` → `_sign_of_difference` →
simplify → solve → limit; see the load-time notes). Inferring any entry into that cycle
means inferring most of the package: minutes, at run time.

Julia's inference, at a call whose argument types it does not know (`f(::Any)`),
follows every method that could match, as long as there are at most 3 of them (the
default `max_methods`). So when SymJ adds a method to a Base function that has only one
or two methods of its own, code anywhere (Base, Pkg, the REPL) that calls that
function on a value of unknown type now infers into SymJ, and the first such call after
`using SymJ` stalls while that code is recompiled.

Found on Julia 1.13.5 (2026-12-11): Pkg's REPL prompt took ~3 min to first appear after
`using SymJ`. Path: `promptf` → reading Project.toml → `Base._replace_(::Any, …)` →
`floor(Int, ::Any)`, where Base has one method and SymJ added
`floor(::Type{T<:Integer}, ::Sym)`. Fixed by calling through `Base.inferencebarrier`
in that method (and `ceil`, `trunc`, `round` likewise): 182 s to 0.12 s. The barrier
on `_apply_float` (#227, dropped from Julia 1.13.5 on in #307) had been cutting this
path before.

## When adding a method to another module's function

If the function has few methods of its own (check
`length(methods(f, (Any,)))`, or the scan below), and the SymJ method can reach the
cycle (anything that simplifies, compares, solves or takes limits), make the method a
thin wrapper that calls through `Base.inferencebarrier(_impl)(args...)::T`. Stopping
inference costs a dynamic dispatch per call, nothing more.

A barrier helps only when the cost is inference wandering into SymJ. When the cost is
re-inferring the outside code that the new method invalidated, it does not help, and
only not having the method does (below: `>` and `>=`).

How to check a reported stall: time the first call of the stalled function in a fresh
session with and without `using SymJ`, then find the path with SnoopCompile:
`tinf = @snoop_inference f()`, and walk `tinf.children` by `inclusive` time down to the
first frame in SymJ (script used: `~/julia/claude-scratch/pf/pf.jl`).

Inferring a fresh function (`code_typed(x -> floor(Int, x), (Any,))`) does not show a
leak: it took 0.1 s even before the `floor` fix. What does:

- `invs = @snoop_invalidations using SymJ`, then `invalidation_trees(invs)`: for each
  SymJ method, the compiled outside code it invalidated; `precompile(mi.specTypes)` on
  those instances times the re-inference.
- Code loaded *after* SymJ (Pkg) is not in those trees: its cached code is checked as
  it loads, and rejected where it calls an invalidated Base method.
  `invs = @snoop_invalidations using Pkg` (with SymJ loaded) logs these in
  `invs.logedges` as `(instance, "verify_methods", cause)` triples.
- End to end: the first `Pkg.status()` in a fresh session, with and without SymJ.

## Measured (2026-12-11, Julia 1.13.5)

First `Pkg.status()` in a fresh session: 0.27 s without SymJ; 2.6 s with SymJ before
this change; 1.8 s after removing SymJ's `>` and `>=` methods (Base's `>(x, y) = y < x`
reaches SymJ's `<`; they invalidated 410 compiled methods, 255 of them in the compiler,
and a barrier in them saved only ~0.7 s of ~9 s); 1.49 s after also removing
`convert(::Type{Sym}, ::Sym)` (Base's `convert(::Type{T}, ::T)` does the same).

The `>`/`>=` removal is for Julia 1.13 on only (`@static if VERSION < v"1.13-"` keeps
the methods on 1.12): without them, 1.12's inference in SymJ's own precompile ran away
(CI's 1.12 job timed out on #309; locally with CI's flags, `main` 300 s, the removal
alone > 1200 s, the `convert` removal alone 353 s, at load ~7). A sample of the stuck
process showed only `abstract_call_known` and full GCs.

The rest: Pkg loads after SymJ and 490 of its cached instances are rejected. The causes
are `hash` and `convert` methods on `Sym`, `Poly` and `Relation`, which invalidate
Base's `hash(::Function, ::UInt)` and `convert(::Type{<:Function}, ::Function)` because
`AbstractSymbolic <: Function`, and `ifelse(::Union{Relation,…,Sym}, a, b)`
(Base's `add12` calls `ifelse(::Any, …)`).

`AbstractSymbolic` is no longer `<: Function` (expressions stay callable; broadcasting
takes them as scalars through `broadcastable`; plotting takes `lambdify(ex)`,
or `plot(ex, a, b)` through the RecipesBase extension, #311): first `Pkg.status()` 1.49 s → 0.46 s, and of the 490 rejected Pkg
instances 299 remain. `Base.ifelse` then became `SymJ.ifelse` (47 invalidations at
`using SymJ` gone; Pkg: 297 rejected, 0.38–0.44 s). Of those 297, 278 come from
`floor(::Type{T}, ::Sym)` (#308's barrier stops the slow inference, not the
invalidation of `floor(::Type{Int64}, ::Any)` in Pkg's `show_progress` and Base's
`_replace_`), 19 from DataStructures' `keys(::SortedDict)` (through QuadGK; not ours).
These causes are logged as `insert_backedges_callee` entries in `invs.logedges`, not
`verify_methods`; count both. Dropping the subtype also changed inference
elsewhere: an untyped comprehension in `_conj_pairs_to_abs` stopped being a
`Vector{Sym}`, and `prod` on it made ~2900 SymJ instances depend on
`lastindex(::AbstractArray{BigInt})` (test/compile.jl caught it; typed `Sym[…]`).

## Candidates (scan of 2026-12-11)

The scan widens each `Sym` argument of SymJ's methods on Base/LinearAlgebra functions to
`Any` and counts the methods that match: 77 of 606 match 3 or fewer. Not all are real
risks: a call reaches the SymJ method only where the other arguments' types match too,
and only methods whose bodies reach the cycle are costly. Most worth a look, as
signatures widened to `Any` (count of matching methods):

- `>(::Any, ::Real)`, `>(::Real, ::Any)`, `>=` likewise (2): removed, see above.
- `floor(::Any)`, `ceil(::Any)`, `trunc(::Any)` (2): the one-argument forms, still
  without a barrier.
- `ifelse(::Any, ::Any, ::Any)` (2).
- `hypot(::Any)`, `mod2pi(::Any)`, `reim(::Any)`, `secd`/`cscd`/`cotd(::Any)`,
  `cosc(::Any)` (2); `angle`, `cispi`, `sinc`, `clamp`, `acotd`/`acscd`/`asecd` (3).
- `\(::Any, ::Number)` (2), `gcd`/`lcm` with 3+ arguments (2).
- `replace(::Any, ::Rule)` (2; `replace` with a `Rule` is unlikely outside SymJ).

None of the rest has been seen to stall anything yet; in the invalidation trees of
`using SymJ` only `ifelse` (47 instances, 0.05–0.3 s) shows among them. The `floor(::Type, …)` methods still
show in the scan, since it counts methods and does not see the barrier.

## Re-checked on main (2026-12-11, after #308–#312, Julia 1.13.5)

First calls in a fresh session, with SymJ and without (noisy: other jobs running):
`Pkg.status()` 0.83–0.91 s and 0.43–0.61 s; Pkg's prompt 0.03–0.04 s and 0.00 s;
printing TOML 0.44 s and 0.39–0.46 s. Loading Pkg after SymJ rejects 278 of its
cached instances through `floor(::Type{T}, ::Sym)` (kept) and 19 through
DataStructures (not ours).

`using SymJ` invalidates little outside SymJ: TermInterface's own `is_operation(f)(::Any)`
and `node_count(::Any)` (through `iscall`/`isexpr` on `Relation`; SymJ never calls them,
and packages that do, such as SymbolicUtils, add enough `iscall` methods of their own
that inference does not reach SymJ's), and 7 instances through `convert` to `SymNumber`
(0.03 s). None of the candidates above shows up: no code in Base, the stdlibs or Pkg
calls them on an argument of unknown type. They could still matter for some other
package that does; the fix above applies then.

Scan script (run with SymJ loaded):

```julia
using SymJ, LinearAlgebra
const S = SymJ.Sym
hassym(T) = T === S || (T isa DataType && any(p -> p isa Type && hassym(p), T.parameters)) ||
            (T isa Union && (hassym(T.a) || hassym(T.b)))
widen1(T) = hassym(T) ? Any : T
world = Base.get_world_counter(); seen = Set{Any}(); res = []
for (M, name) in [[(Base, n) for n in names(Base; all = true)];
                  [(LinearAlgebra, n) for n in names(LinearAlgebra; all = true)]]
    isdefined(M, name) || continue
    f = getfield(M, name); f isa Function || f isa Type || continue
    for m in methods(f)
        (m.module === SymJ || parentmodule(m.module) === SymJ) || continue
        m in seen && continue; push!(seen, m)
        sig = Base.unwrap_unionall(m.sig); sig isa DataType || continue
        ps = sig.parameters; any(hassym, ps[2:end]) || continue
        ms = Base._methods_by_ftype(Tuple{ps[1], map(widen1, ps[2:end])...}, -1, world)
        ms === nothing && continue
        length(ms) <= 3 && push!(res, (length(ms), string(m.sig), string(m.file, ":", m.line)))
    end
end
foreach(println, sort(res))
```
