# REPL completion without inference of calls: an opt-in workaround for the REPL waiting
# while it type-infers a SymJ call for TAB completion or a hint (JuliaLang/julia#65676,
# #65667, #65220). It adds a method to an internal function of the REPL, so it is tested
# against the Julia versions named in the docstring and checks that the function is there.

# does the expression contain a call (a function call, a macro call, a do block or a
# broadcast f.(x))?
_repl_hascall(ex) = ex isa Expr && (ex.head in (:call, :macrocall, :do) ||
    (ex.head === :. && length(ex.args) == 2 && ex.args[2] isa Expr && ex.args[2].head === :tuple) ||
    any(_repl_hascall, ex.args))

# the REPL's completion module, or an error saying why there is none
function _repl_completions_module()
    R = Base.REPL_MODULE_REF[]
    R === Base && throw(ArgumentError("SymJ.repl_fast_completion: the REPL is not loaded (call it from the REPL, or in atreplinit)"))
    C = isdefined(R, :REPLCompletions) ? getfield(R, :REPLCompletions) : nothing
    ok = C isa Module && isdefined(C, :repl_eval_ex) &&
         hasmethod(getfield(C, :repl_eval_ex), Tuple{Any,Module})
    ok || throw(ArgumentError("SymJ.repl_fast_completion: this Julia's REPL has no REPLCompletions.repl_eval_ex(ex, mod), which it changes; it was tested on Julia 1.12 to 1.14"))
    C
end

"""
    SymJ.repl_fast_completion(on::Bool = true)

Make TAB completion and REPL hints skip the type inference of function calls, for this
session. Call it at the REPL after `using SymJ`, or have it run at startup (see below).

For TAB after a call (`simplify(ex).`, `diff(x + 1, `) and for hints, the REPL infers the
calls in the line. For SymJ expressions this can take minutes, cannot be interrupted, and
holds up TAB, Ctrl-R and `exit()` (JuliaLang/julia#65676). After this call the REPL does
not infer an expression that contains a call: TAB still completes names, the fields of
variables, module members and method lists, but offers nothing after a call such as
`split("a b").`, in any package's code. `repl_fast_completion(false)` restores the REPL's
own behaviour. An inference already running when it is called runs to the end.

It adds a method to an internal function of the REPL (`REPLCompletions.repl_eval_ex`),
and is tested on Julia 1.12, 1.13 and 1.14; on a version without that function it raises
an error and changes nothing. Not exported.

```julia
using SymJ
SymJ.repl_fast_completion()
```
"""
function repl_fast_completion(on::Bool = true)
    C = _repl_completions_module()
    f = getfield(C, :repl_eval_ex)
    if on
        # once: a second definition would replace the first, and deleting it bring that back
        Base.invokelatest(_repl_fast_completion_on, f) && return nothing
        Core.eval(C, :(function repl_eval_ex(ex::Expr, m::Module; kws...)
            $_repl_hascall(ex) && return nothing
            return invoke(repl_eval_ex, Tuple{Any,Module}, ex, m; kws...)
        end))
    else
        # (in the latest world: the method may be newer than the caller)
        Base.invokelatest(_repl_fast_completion_off, f)
    end
    nothing
end

# is the method for Expr there (in the world this runs in)?
_repl_fast_completion_on(f) = which(f, Tuple{Expr,Module}).sig == Tuple{typeof(f),Expr,Module}

# delete the method added for Expr and its keyword form, until neither is there (deleting
# a method that replaced an earlier definition brings that one back)
function _repl_fast_completion_off(f)
    for (g, T) in ((f, Tuple{Expr,Module}), (Core.kwcall, Tuple{NamedTuple,typeof(f),Expr,Module}))
        for _ in 1:100
            hasmethod(g, T) || break
            m = which(g, T)
            m.sig == Tuple{typeof(g),T.parameters...} || break
            Base.delete_method(m)
        end
    end
end
