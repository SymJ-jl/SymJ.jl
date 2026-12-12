# Plotting an expression in one variable as a function: plot(sin(x)^2, 0, 2pi), and the
# other forms that Plots offers for a Julia function. A symbolic expression is callable
# but not a `Function` (a subtype of Function would make each `hash` or `convert` method
# on it invalidate Base's methods on `::Function`), so these recipes hand Plots
# `t -> ex(t)`, which its own function recipes then plot.
module SymJRecipesBaseExt

using SymJ
using RecipesBase

_fn(ex::Sym) = t -> ex(t)

@recipe f(ex::Sym) = _fn(ex)
@recipe f(ex::Sym, a::Number, b::Number) = _fn(ex), a, b
@recipe f(ex::Sym, xs::AbstractVector) = _fn(ex), xs
@recipe f(exs::AbstractVector{Sym}) = map(_fn, exs)
@recipe f(exs::AbstractVector{Sym}, a::Number, b::Number) = map(_fn, exs), a, b
# a parametric curve (ex1(t), ex2(t)) for t from a to b
@recipe f(ex1::Sym, ex2::Sym, a::Number, b::Number) = _fn(ex1), _fn(ex2), a, b

end
