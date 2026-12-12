# RischIntegrate builds its answers on a symbolic term type with the type's own operations
# and TermInterface's `maketerm`, which keeps constants exact (cos(1), not 0.5403…). It
# recognized SymJ's expressions as `Function`s until they stopped being one (#310); SymJ
# now declares them with RischIntegrate's trait. (A method on RischIntegrate's function for
# SymJ's own type: it invalidates nothing in Base.)
module SymJRischIntegrateExt

using SymJ
using RischIntegrate

RischIntegrate.symbolic_term_type(::Type{<:SymJ.AbstractSymbolic}) = true

end
