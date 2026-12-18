using SymJ
using Documenter, MaterialDocs
using Latexify      # results in the examples are shown typeset (SymJLatexifyExt)

DocMeta.setdocmeta!(SymJ, :DocTestSetup, :(using SymJ); recursive=true)

# The reference, one page per topic in the tutorial's order. A page lists the source
# files whose docstrings it shows: they appear in the order of the files, and within a
# file by kind (module, type, function, macro), then by name. `first` puts some names at
# the top, in the order given (each must be documented in one file only; a name with
# docstrings in several files, such as `solve` or `diff`, stays with its files). `see`
# links to names documented on other pages (a docstring is shown on one page only).
#
# (Pages match by the end of a path: a file named so that another listed name ends it,
# as timelimit.jl and limit.jl, would be collected by both pages, duplicate docs.)
# A new docstring in a listed file needs nothing here. A new source file with docstrings
# is added to a page; until it is, `makedocs` fails (`checkdocs = :all`) naming the
# docstrings not shown anywhere. A page with a submodule's docstrings names the modules
# (`modules`; SymJ alone otherwise). The pages are written to src/reference/ at each build
# (not committed).
const REFERENCE = [
    (title = "Expressions and evaluation", file = "expressions",
     files = ["SymJ.jl", "types.jl", "numbers.jl", "functions.jl", "fresnel.jl", "arithmetic.jl", "relations.jl",
              "manipulation.jl", "identify.jl", "lambdify.jl", "commands.jl", "appellf1.jl", "hypergeometric_accurate.jl", "repl.jl"],
     modules = ["SymJ", "SymJ.Commands", "SymJ.All", "SymJ.AccuratePFQ"],
     first = ["SymJ", "@syms", "Sym", "SymFunction", "subs", "N"]),
    (title = "Polynomials", file = "polynomials",
     files = ["poly.jl", "polydiv.jl", "polygcd.jl", "squarefree.jl", "factor.jl", "primes.jl", "decompose.jl", "resultant.jl", "minpoly.jl", "groebner.jl",
              "realroots.jl", "rootof.jl", "deadline.jl"]),
    (title = "Rational functions", file = "rational",
     files = ["rational.jl", "apart.jl"]),
    (title = "Simplification", file = "simplification",
     files = ["simplify.jl", "factortrig.jl", "trigcombine.jl", "gammasimp.jl", "rewrite.jl", "radsimp.jl"],
     first = ["simplify", "refine"]),
    (title = "Assumptions", file = "assumptions",
     files = ["assumptions.jl", "cases.jl"]),
    (title = "Solving equations", file = "solving",
     files = ["solve.jl", "linsolve.jl", "intervals.jl", "ineqsystems.jl", "solveset.jl", "fsolve.jl", "chebzeros.jl"],
     modules = ["SymJ", "SymJ.ChebZeros"],
     see = ["rsolve", "dsolve"]),
    (title = "Sums and recurrences", file = "sums",
     files = ["summation.jl", "recurrence.jl"]),
    (title = "Matrices", file = "matrices",
     files = ["linalg.jl", "normalforms.jl"]),
    (title = "Piecewise functions", file = "piecewise",
     files = ["piecewise.jl"]),
    (title = "Calculus", file = "calculus",
     files = ["limit.jl", "calculus.jl", "series.jl", "integrate.jl", "definite.jl", "laplace.jl"]),
    (title = "Differential equations", file = "ode",
     files = ["ode.jl"]),
    (title = "Pattern matching", file = "patterns",
     files = ["patterns.jl"],
     first = ["pattern", "@pattern", "rule", "@rule"]),
]

function write_reference(dir)
    rm(dir; force = true, recursive = true)
    mkpath(dir)
    meta = "```@meta\nCurrentModule = SymJ\nEditURL = nothing\n```\n"
    for p in REFERENCE
        isempty(p.files) && error("reference page $(p.title): no files (an empty list would mean all of them)")
        first_ = get(p, :first, String[])
        io = IOBuffer()
        println(io, "# ", p.title, "\n\n", meta)
        see = get(p, :see, String[])
        isempty(see) || println(io, "See also ", join(("[`$n`](@ref)" for n in see), ", "), ".\n")
        isempty(first_) || println(io, "```@docs\n", join(first_, "\n"), "\n```\n")
        objs = join(("getfield(SymJ, Symbol(\"$n\"))" for n in first_), ", ")
        # (a page's submodules, as SymJ.ChebZeros, listed in `modules`)
        println(io, "```@autodocs\nModules = [", join(get(p, :modules, ["SymJ"]), ", "), "]\nPages = [", join(repr.(p.files), ", "), "]")
        isempty(first_) || println(io, "Filter = t -> !any(o -> t === o, ($objs,))")
        println(io, "```")
        write(joinpath(dir, p.file * ".md"), take!(io))
    end
    write(joinpath(dir, "index.md"), """
        # Reference

        $meta
        Every documented name, by page. The pages follow the tutorial's order.

        ```@index
        Pages = [$(join((repr(p.file * ".md") for p in REFERENCE), ", "))]
        ```
        """)
end
write_reference(joinpath(@__DIR__, "src", "reference"))

makedocs(;
    modules=[SymJ],
    authors="jverzani <jverzani@gmail.com> and contributors",
    sitename="SymJ.jl",
    format=Material3(;
        theme=:default,
        dark_mode=:toggle,
        prettyurls=get(ENV, "CI", nothing) == "true",
        edit_link="main",
    ),
    checkdocs=:all,
    pages=[
        "Home" => "index.md",
        "Tutorial" => [
            "tutorial/expressions.md",
            "tutorial/solving.md",
            "tutorial/calculus.md",
            "tutorial/matrices.md",
        ],
        "Implementation" => "implementation.md",
        "Design notes" => ["design/index.md", "design/algebra.md", "design/calculus.md"],
        "Reference" => ["reference/index.md"; ["reference/$(p.file).md" for p in REFERENCE]],
    ],
)

deploydocs(;
    repo="github.com/SymJ-jl/SymJ.jl",
    devbranch="main",
)
