# Solving equations (included by runtests.jl)

@testset "solve" begin
    # a candidate from squaring is dropped when it fails for every sampled parameter
    # value (SymPy #27381); one valid for some parameter values is kept
    let a = Sym(:a), b = Sym(:b), x = Sym(:x)
        @test solve(a * (2sqrt(1 - b^2) + 1) - b * (2sqrt(1 - a^2) + 1) ~ 0, b) == [a]
        @test solve(sqrt(x) ~ a, x) == [a^2]
        @test length(solve(sqrt(x + 1) ~ x - a, x)) == 2
    end
    # a system's components where a divisor of its solutions vanishes (SymPy #27008, #27458)
    let (x0, x1, x2, x3, x4, x5) = Sym.([:x0, :x1, :x2, :x3, :x4, :x5]), (x, y, z) = Sym.([:x, :y, :z])
        r = solve([x0 * x1 - x2 ~ 0, x3 + x4 - x5 ~ 0, x0 - x5 ~ 1], [x0, x1, x2, x3, x4, x5])
        @test length(r) == 2
        @test any(s -> s[x5] == -1 && s[x0] == 0 && s[x2] == 0 && s[x1] == x1, r)
        @test length(solve([x * y ~ 0, x + z ~ 1], [x, y, z])) == 2
    end
    # unknowns that are function calls or derivatives (implicit differentiation)
    let (a, b, c, d) = Sym.((:a, :b, :c, :d)), u = SymFunction(:u), v = SymFunction(:v)
        ex2 = diff(x * u(x) - (a * x^3 + b * x^2 + c * x + d), x)
        du = diff(u(x), x)
        @test solve(ex2 ~ 0, du) == [(3a * x^2 + 2b * x + c - u(x)) / x]
        @test solve(diff(x^2 + u(x)^2 - 1, x) ~ 0, du) == [-x / u(x)]
        @test solve(x * u(x) + sin(x) ~ 1, u(x)) == [(1 - sin(x)) / x]
        @test solve(du + u(x) ~ x, u(x)) == [x - du]                 # the derivative is held
        @test solve([u(x) + v(x) ~ 3, u(x) - v(x) ~ 1], [u(x), v(x)]) == [Dict(u(x) => 2, v(x) => 1)]
        @test solve(u(x)^2 ~ 4, u(x); assume = @assume(u(x) ≫ 0)) == [2]
        @test (@assuming u(x) ≫ 0 begin solve(u(x)^2 ~ 4, u(x)) end) == [2]
        @test_throws ArgumentError solve(x ~ 1, x + 1)
    end
    # several logarithms of x: combined (rational coefficients), candidates checked
    @test solve(log(x) + log(x - 1) ~ log(Sym(6)), x) == [3]       # not -2 (complex logs)
    @test solve(2log(x) - log(x + 2) ~ 0, x) == [2]
    @test solve(log(x) + log(x + 3) ~ 2log(Sym(2)), x) == [1]
    @test solve(log(x^2) - log(x) ~ log(Sym(5)), x) == [5]
    @test solve(log(x) - log(x - 1) ~ 1, x) == [Sym(ℯ) / (Sym(ℯ) - 1)]
    @test_throws ArgumentError solve(log(x) + sin(x) ~ 1, x)
    @test_throws ArgumentError solve(x * log(x) + log(x - 1) ~ 1, x)
    @test solve(exp(x) ~ -1, x) == [IM * PI]
    # N outside the real domain, with an exact integer argument
    @test N(log(Sym(-3))) ≈ log(complex(-3.0)) && N(log(Sym(-2)) + log(Sym(-3)) - log(Sym(6))) ≈ 2π * im
    @parameters a b c
    satisfies(eq, rs) = all(r -> abs(N(subs(lhs(eq) - rhs(eq), x => r))) < 1e-8 * max(1, abs(N(r))), rs)
    cases = [(2x + 3 ~ 0, 1), (x^2 - 2 ~ 0, 2), (x^2 ~ -1, 2), (x^2 + x + 1 ~ 0, 2), (x^4 ~ 1, 4),
             (x^5 ~ 2, 5), (x^3 - 2x - 5 ~ 0, 3), (x^3 - 3x + 1 ~ 0, 3), (x^4 + x + 1 ~ 0, 4),
             (x^4 - 4x^3 + x + 7 ~ 0, 4), (x^4 + 1 ~ 0, 4), (x^4 - 10x^2 + 1 ~ 0, 4),
             ((x^2 - 1) / (x - 1) ~ 0, 1), (1 / x ~ 0, 0), (x^6 - 1 ~ 0, 6), (0.5x^2 - 1 ~ 0, 2),
             ((x - 1)^3 * (x + 2) ~ 0, 2), (x^3 ~ x, 3), (2x^2 ~ x + 1, 2)]
    for (eq, nroots) in cases
        r = solve(eq, x)
        @test length(r) == nroots
        @test satisfies(eq, r)
    end
    # an irreducible quintic: no roots in radicals; its roots as RootOf objects, which say
    # which root each is (the real ones first), and numeric roots from N or fsolve
    r5 = solve(x^5 - x - 1 ~ 0, x)
    @test r5 == [SymJ.RootOf(x^5 - x - 1, x, k) for k in 1:5]
    @test N(r5[1]) ≈ 1.1673039782614187
    @test all(r -> abs(N(subs(x^5 - x - 1, x => r))) < 1e-12, r5)
    @test solve((x^5 - x - 1) * (x - 2) ~ 0, x) == [r5[1], Sym(2), r5[2:5]...]
    @test length(SymJ.fsolve(x^5 - x - 1 ~ 0, x; domain = ℂ)) == 5
    @test solve(x^5 + x + 3 ~ 0, x)[1] == SymJ.RootOf(x^5 + x + 3, x, 1)       # S₅ too
    @test solve(x^6 + x + 1 ~ 0, x) == [SymJ.RootOf(x^6 + x + 1, x, k) for k in 1:6]
    @test solve(x^16 - 2x - 2 ~ 0, x)[16] == SymJ.RootOf(x^16 - 2x - 2, x, 16)
    @test_throws ArgumentError solve(x^17 - 2x - 2 ~ 0, x)                   # (above degree 16)
    @test solve(x^5 - x - 1 ~ 0, x; assume = (x ∈ ℝ,)) == [r5[1]]
    @test string(SymJ.solveset(x^5 - x - 1 ~ 0, x)) == "{RootOf(_Z^5 - _Z - 1, 1)}"
    @test length(collect(SymJ.solveset(x^5 - x - 1 ~ 0, x; domain = ℂ))) == 5
    # a solvable quintic (Galois group in F₂₀): its roots in radicals, each one a root
    for f in (x^5 - 5x + 12, x^5 + 15x + 12, 2x^5 - 10x + 24, x^5 - 5x^3 + 5x - 3, x^5 - 10x^3 + 20x - 12)
        r = solve(f ~ 0, x)
        @test length(r) == 5
        @test all(q -> abs(N(subs(f, x => q))) < 1e-9, r)
        @test length(unique(round.(ComplexF64.(N.(r)); digits = 8))) == 5
    end
    let r = solve(x^5 - 5x + 12 ~ 0, x)
        @test N(r[1]) ≈ -1.8420859661902544                              # the real root, first
        @test SymJ._nodes(r[1]) < 200
    end
    @test solve(x^2 - 2 ~ 0, x) == [-sqrt(Sym(2)), sqrt(Sym(2))]      # exact, sorted
    @test solve(x^2 ~ -1, x) == [-IM, IM]
    @test solve(2x^2 ~ x + 1, x) == [Sym(-1 // 2), Sym(1)]
    @test solve(x^3 - 3x + 1 ~ 0, x) == [2cos(10PI / 9), 2cos(4PI / 9), 2cos(2PI / 9)]  # real form
    @test all(r -> imag(N(r)) == 0, solve(x^3 - 3x + 1 ~ 0, x))
    # a triple root, and Δ0 = 0, without Cardano's 0/0 (coefficients in im and y)
    @test solve((x - 2IM * y)^3 ~ 0, x) == [2IM * y]
    @test solve((x - 2IM * y)^3 * (x + y) ~ 0, x) == [-y, 2IM * y]
    @test solve(x^3 + 3x^2 + 3x + 1 - y ~ 0, x)[1] == -(-y)^(1 // 3) - 1
    @test all(r -> !SymJ._hassymbol(r) && N(r) isa Number, SymJ.fsolve(x^5 - x - 1 ~ 0, x; domain = ℂ))  # numeric (a + b*im)
    # symbolic coefficients: generic values (an expression in the parameters alone is
    # nonzero unless assumed zero; decided 2026-11-14)
    @test solve(a * x + b ~ 0, x) == [-b / a]
    @test solve(a * x + b ~ 0, x; assume = (a ~ 0,)) == Sym[]
    @test solve(a * x + b ~ 0, x; assume = (a ≫ 0,)) == [-b / a]
    @test solve(x^2 ~ a, x) == [-sqrt(a), sqrt(a)]
    @test solve(exp(a * x) ~ 2, x) == [log(Sym(2)) / a]
    @test solve(x / a ~ 1, x) == [a]
    @test solve(a * x^2 + b * x + c ~ 0, x; assume = (a ~ 0,)) == [-c / b]
    # a root valid for some parameter values: kept with no condition for complex
    # parameters, by cases on the sign for real ones (SymPy #10398; decided 2026-11-14)
    @test solve(sqrt(x) ~ a, x) == [a^2]
    let r = solve(sqrt(x) ~ a, x; assume = (a ∈ ℝ,))
        @test r isa SymJ.Cases
        @test length(r) == 2
        @test r(a => 4) == [16]
        @test r(a => -1) == Sym[]
        @test r(a => 0) == [0]
    end
    @test solve(sqrt(x) + 1 ~ a, x; assume = (a ∈ ℝ,))(a => 3) == [4]
    @test solve(sqrt(x) + 1 ~ a, x; assume = (a ∈ ℝ,))(a => 0) == Sym[]
    # floats converted to rationals and retried, the numbers floats again: inequalities
    # and linear systems with a parameter as for equations (decided 2026-11-14)
    let S = solve(1.5x ≫ 1, x)
        @test S(1)
        @test !S(0.5)
        @test N(only(S.intervals).lo) ≈ 2 / 3
    end
    @test solve(x^2 - 2.25 ≧ 0, x)(1.5)
    @test !solve(x^2 - 2.25 ≧ 0, x)(1.0)
    let eqs = [0.1x + 0.2y + 0.3c ~ a, 0.4x + 0.5y + 0.6c ~ 1, 0.7x + 0.8y + 1.9c ~ 2],
        d = only(solve(eqs, [x, y, c]))
        @test all(e -> abs(N(subs(subs(e.lhs - e.rhs, d...), a => 3))) < 1e-9, eqs)
    end
    q = solve(a * x^2 + b * x + c ~ 0, x)
    @test length(q) == 2
    @test all(r -> iszero(cancel(subs(a * x^2 + b * x + c, x => r))) ||
                   abs(N(subs(a * x^2 + b * x + c, x => r, a => 2, b => 3, c => -5))) < 1e-12, q)
    @test solve(x^2 - a^2 ~ 0, x) == [-a, a] || Set(solve(x^2 - a^2 ~ 0, x)) == Set([-a, a])
    # errors
    @test_throws ArgumentError solve(x^2 + 1, x)          # an equation is required
    @test string(solve(x ≪ 1, x)) == "(-∞, 1)"            # inequalities: sets
    @test_throws ArgumentError solve(x ~ x, x)
    # through one function of x: substitute, solve, invert; extraneous roots dropped
    @test solve(sin(x) ~ 1 // 2, x) == [PI / 6, 5PI / 6]
    @test solve(cos(x) ~ 0, x) == [PI / 2, 3PI / 2]
    @test solve(tan(x) ~ 1, x) == [PI / 4]
    # the solutions in [0, 2π], each once (0 brings 2π)
    @test solve(cos(x) ~ 1, x) == [0, 2PI]
    @test solve(cos(x) ~ -1, x) == [PI]
    @test solve(cos(x) ~ -1 // 2, x) == [2PI / 3, 4PI / 3]
    @test solve(sin(x) ~ -1, x) == [3PI / 2]
    @test solve(sin(x) ~ 0, x) == [0, PI, 2PI]
    @test solve(sin(x) ~ -1 // 2, x) == [7PI / 6, 11PI / 6]
    @test solve(diff(sin(x) - x, x) ~ 0, x) == [0, 2PI]
    @test solve(sin(2x) ~ 1, x) == [PI / 4]
    @test solve(sin(x)^2 ~ 1 // 4, x) == [PI / 6, 5PI / 6, 7PI / 6, 11PI / 6]
    @test solve(exp(x) ~ 2, x) == [log(Sym(2))] && solve(log(x) ~ 2, x) == [exp(Sym(2))]
    @test solve(exp(x) ~ a, x) == [log(a)]
    @test solve(sqrt(x) ~ 3, x) == [Sym(9)] && solve(sqrt(x) ~ -1, x) == Sym[]
    @test solve(2^x ~ 8, x) == [Sym(3)]                     # an exact integer log
    # powers of one exponential, also with integer bases that are powers of one integer
    @test solve(exp(2x) - 3exp(x) + 2 ~ 0, x) == [Sym(0), log(Sym(2))]
    @test solve(exp(x) + exp(-x) ~ 2, x) == [Sym(0)]
    @test solve(4^x - 3 * 2^x + 2 ~ 0, x) == [Sym(0), Sym(1)] && solve(8^x ~ 2 * 4^x, x) == [Sym(1)]
    # a square root mixed with x: squared, extraneous roots dropped
    @test solve(sqrt(x + 1) ~ x - 1, x) == [Sym(3)]                # 0 is extraneous
    @test solve(sqrt(x) + x ~ 6, x) == [Sym(4)] && solve(x - sqrt(x) ~ 0, x) == [Sym(0), Sym(1)]
    # sin, cos, tan, … of one argument: through t = tan(x/2), solutions in [0, 2π) (SymPy #29745)
    @test solve(sin(x) + cos(x) ~ 1, x) == [0, PI / 2]
    # x = π (t = ∞) only where it is a solution (SymPy #28213)
    @test solve(sin(x) + cos(x) ~ -1, x) == [PI, 3PI / 2]
    @test !any(r -> isequal(r, PI), solve(sin(x) + a * cos(x) ~ a, x))
    @test !any(r -> isequal(r, PI), solve(sin(x) + 2cos(x) * abs(a) ~ 1, x))
    # a float or symbolic exponent: the principal root (SymPy #28772), for a symbolic
    # exponent where it is nonzero (SymPy #12774)
    @test solve(x^a ~ b, x; assume = (a ≶ 0,)) == [b^(1 / a)]
    @test N(solve(x^1.11 ~ 2, x)[1])^1.11 ≈ 2
    # abs for a real unknown: ±r, or the cases of the argument's sign (SymPy #28742)
    @test solve(abs(x) ~ 1, x; assume = (x ∈ ℝ,)) == [-1, 1]
    @test solve(abs(x - 2) ~ 3, x; assume = (x ∈ ℝ,)) == [-1, 5]
    @test solve(abs(2x + 1) ~ x + 4, x; assume = (x ∈ ℝ,)) == [-5 // 3, 3]
    @test solve(abs(x - 1) + abs(x + 1) ~ 4, x; assume = (x ∈ ℝ,)) == [-2, 2]
    @test solve(abs(x) ~ a, x; assume = (x ∈ ℝ, a ∈ ℝ))(a => -1) == Sym[]
    @test_throws ArgumentError solve(abs(x) ~ 1, x)                   # a circle in ℂ
    # a root where a denominator vanishes for some parameter values: kept for generic
    # values, dropped where the facts make it vanish
    @test solve(sin(x) / (cos(x) - a) ~ 0, x) == [0, PI, 2PI]
    @test solve(sin(x) / (cos(x) - a) ~ 0, x; assume = (a ~ 1,)) == [PI]
    @test solve(sin(x) / (cos(x) - a) ~ 0, x; assume = (a ~ -1,)) == [0, 2PI]
    @test solve(x / (x - a) ~ 0, x) == [0]
    @test solve(x / (x - a) ~ 0, x; assume = (a ~ 0,)) == Sym[]
    # a vanishing leading coefficient in tan(x/2): x = π is a root then (b + c = 0)
    let (b, c) = Sym.((:b, :c))
        @test length(solve(a * sin(x) + b * cos(x) ~ c, x)) == 2
        @test solve(a * sin(x) + b * cos(x) ~ c, x; assume = (a ~ 1, b ~ 2, c ~ -2))[1] == PI
        @test solve(a * sin(x) + b * cos(x) ~ c, x; assume = (a ~ 0, b ~ 2, c ~ -2)) == [PI]
    end
    # leading coefficients in one function of x: c cos(x) = -c, a eˣ = 1
    let c = Sym(:c)
        @test solve(c * cos(x) ~ -c, x) == [PI]
        @test_throws ArgumentError solve(c * cos(x) ~ -c, x; assume = (c ~ 0,))      # every x
    end
    @test solve(a * exp(x) ~ 1, x; assume = (a ~ 0,)) == Sym[]
    @test solve(2sin(x) - 2sqrt(Sym(3)) * cos(x) + sqrt(Sym(3)) * tan(x) - 3 ~ 0, x) == [PI / 3, 5PI / 6, 7PI / 6, 4PI / 3]
    @test solve(tan(x) + cot(x) ~ 2, x) == [PI / 4, 5PI / 4]
    @test solve(sin(2x) + cos(2x) ~ 1, x) == [0, PI / 4]
    @test solve(sin(x) + cos(2x) ~ 1, x) == [0, PI / 6, 5PI / 6, PI]    # multiple angles
    @test solve(2cos(4PI * x) - 4cos(2PI * x) + 3 ~ 0, x) == [Sym(1) // 6, Sym(5) // 6]   # of 2πx
    # Lambert W: (αx + β) e^(γx + δ) = K, both real branches when there are two
    @test solve(x * exp(x) ~ 1, x) == [lambertw(Sym(1))] && solve(x ~ exp(-x), x) == [lambertw(Sym(1))]
    @test Set(solve(x * exp(x) ~ -1 // 5, x)) == Set([lambertw(Sym(-1 // 5)), lambertw(Sym(-1 // 5), -1)])
    @test solve(x * exp(x) ~ 0, x) == [Sym(0)]
    for eq in (2^x ~ 3x, exp(x) ~ x + 2, (2x + 1) * exp(3x) ~ 4)
        rs = solve(eq, x)
        @test !isempty(rs) && satisfies(eq, rs)
    end
    @test_throws ArgumentError solve(x * exp(x^2) ~ 1, x)       # not a Lambert form

    # linear systems: one Dict in a vector; free variables omitted; [] when inconsistent
    holds(eqs, d) = all(eq -> cancel(subs(lhs(eq) - rhs(eq), d)) == 0 ||
                              abs(N(subs(lhs(eq) - rhs(eq), d))) < 1e-12, eqs)
    @test solve([x + y ~ 3, x - y ~ 1], [x, y]) == [Dict(x => 2, y => 1)]
    # not polynomial but triangular: one unknown at a time (SymPy #28064)
    @test solve([exp(x) ~ 2, x + y ~ 3], [x, y]) == [Dict(x => log(Sym(2)), y => 3 - log(Sym(2)))]
    @test solve([sin(x) ~ 0, x * y ~ 1], [x, y]) == [Dict(x => PI, y => 1 / PI), Dict(x => 2PI, y => 1 / (2PI))]
    let (T, p, h, c) = Sym.((:T, :p, :h, :c))
        @test solve([T * c ~ h, log(p) ~ 2T], [T, p]; assume = (c ~ 2,)) == [Dict(T => h / 2, p => exp(h))]
    end
    @test solve([(x^2 - 1) / (x - 1) ~ 2, y ~ x], [x, y]) == Dict{Sym,Sym}[]   # x = 1 is not in the domain
    @test solve([(x^2 - 1) / (x - 1) ~ 3, x + y ~ 3], [x, y]) == [Dict(x => 2, y => 1)]
    sys3 = [2x + 3y - z ~ 1, x - y + 2z ~ 4, 3x + y + z ~ 6]
    @test solve(sys3, [x, y, z]) == [Dict(x => Sym(11 // 5), y => Sym(-1), z => Sym(2 // 5))]
    @test solve([x + y + z ~ 1, x - z ~ 0], [x, y, z]) == [Dict(x => z, y => 1 - 2z, z => z)]
    @test solve([x + y ~ 1, x + y ~ 2], [x, y]) == Dict{Sym,Sym}[]
    @test solve([x + y ~ 1, 2x + 2y ~ 2], [x, y]) == [Dict(x => 1 - y, y => y)]
    @test solve([x + y ~ 1, x - y ~ 2], [x, y]; assume = (x ≫ 0,)) == [Dict(x => Sym(3) // 2, y => -Sym(1) // 2)]
    @test solve([x + y ~ 1, x - y ~ 2], [x, y]; assume = (x ≪ 0,)) == Dict{Sym,Sym}[]   # filtered
    @test solve((x + y ~ 3, x - y ~ 1), (x, y)) == [Dict(x => 2, y => 1)]       # tuples
    for (eqs, vs) in (([a * x + y ~ 1, x - y ~ b], [x, y]), ([a * x + b * y ~ 1, b * x - a * y ~ 0], [x, y]),
                      ([x / 2 + y / 3 ~ 1, x ~ y], [x, y]), ([x + y ~ sin(a), x - y ~ cos(a)], [x, y]),
                      ([x + 2y + z ~ a, y - z ~ b, x + z ~ 0], [x, y, z]))
        ds = solve(eqs, vs)
        ds isa SymJ.Cases && (ds = last(ds.cases).second)       # the generic case
        @test length(ds) == 1 && length(ds[1]) == length(vs) && holds(eqs, ds[1])
    end
    @test solve([a * x + b * y ~ 1, b * x - a * y ~ 0], [x, y]) == [Dict(x => a / (a^2 + b^2), y => b / (a^2 + b^2))]
    # pivots: generic, the special values when assumed (SymPy #30224: a = 0)
    @test solve([a * x + y ~ 1, x - y ~ 2], [x, y]; assume = (a ~ 0,)) == [Dict(x => 3, y => 1)]
    @test solve([a * x + y ~ 1, x - y ~ 2], [x, y]; assume = (a ~ -1,)) == Dict{Sym,Sym}[]
    @test solve([a * x + y ~ 1, x - y ~ 2], [x, y]; assume = (a ~ 1,)) == [Dict(x => Sym(3 // 2), y => Sym(-1 // 2))]
    @test solve([x + y ~ 1, x + y ~ a], [x, y]) == Dict{Sym,Sym}[]
    @test solve([x + y ~ 1, x + y ~ a], [x, y]; assume = (a ~ 1,)) == [Dict(x => 1 - y, y => y)]
    @test Set(solve([a * x + b * y ~ 0, x^2 + y^2 ~ 1], [x, y]; assume = (a ~ 0, b ~ 1))) ==
          Set([Dict{Sym,Sym}(x => -1, y => 0), Dict{Sym,Sym}(x => 1, y => 0)])
    d = only(solve([0.5x + y ~ 1, x - y ~ 0.25], [x, y]))
    @test N(d[x]) ≈ 5 / 6 && N(d[y]) ≈ 7 / 12

    # nonlinear systems: through a lex Gröbner basis
    sameset(A, B) = length(A) == length(B) && all(a -> any(b -> keys(a) == keys(b) &&
                                                     all(k -> iszero(expand(a[k] - b[k])), keys(a)), B), A)
    @test sameset(solve([x^2 + y^2 ~ 1, x ~ y], [x, y]),
                  [Dict(x => sqrt(Sym(2)) / 2, y => sqrt(Sym(2)) / 2), Dict(x => -sqrt(Sym(2)) / 2, y => -sqrt(Sym(2)) / 2)])
    @test sameset(solve([x * y ~ 1, x + y ~ 3], [x, y]),
                  [Dict(x => (3 + sqrt(Sym(5))) / 2, y => (3 - sqrt(Sym(5))) / 2),
                   Dict(x => (3 - sqrt(Sym(5))) / 2, y => (3 + sqrt(Sym(5))) / 2)])
    @test length(solve([x^2 ~ 1, y^2 ~ 1], [x, y])) == 4                     # not in shape position
    # an algebraic number in the coefficients is not a parameter (SymPy #29750)
    let (s, c) = (Sym(:s), Sym(:c)), r3 = sqrt(Sym(3))
        eqs = [2s * c - 2r3 * c^2 + r3 * s - 3c ~ 0, s^2 + c^2 - 1 ~ 0]
        sols = solve(eqs, [s, c])
        @test length(sols) == 4
        @test all(d -> all(e -> iszero(simplify(subs(e.lhs - e.rhs, d...))), eqs), sols)
        @test_throws ArgumentError groebner([e.lhs for e in eqs], s, c)
    end
    # (sqrt(2)*sqrt(3) unmerged: compared after simplify)
    @test sameset(map(d -> Dict(k => simplify(v) for (k, v) in d), solve([x^2 + y^2 ~ 1, x ~ sqrt(Sym(2)) * y], [x, y])),
                  [Dict(x => sqrt(Sym(6)) / 3, y => sqrt(Sym(3)) / 3), Dict(x => -sqrt(Sym(6)) / 3, y => -sqrt(Sym(3)) / 3)])
    # float solutions refined by Newton's method: small components keep their relative
    # accuracy (SymPy #29140)
    let
        @syms H c1 c2 c3 NaOH Na OH
        K1, K2, Kw = Sym(10)^(-189 // 20), Sym(10)^(-64 // 5), Sym(10)^(-14)
        eqs = [K1 * c1 ~ H * c2, K2 * c2 ~ H * c3, OH * Na ~ NaOH, H * OH ~ Kw,
               Na + H ~ OH + c2 + 2c3, c1 + c2 + c3 ~ 9 // 2000, NaOH + Na ~ 1 // 8]
        sols = SymJ.fsolve(eqs, [H, c1, c2, c3, NaOH, Na, OH])          # (a quintic in it: fsolve's)
        phys = only(filter(s -> all(v -> N(s[v]) > 0, (H, c1, c2, c3, NaOH, Na, OH)), sols))
        @test isapprox(N(phys[H]), 9.458052236307555e-14; rtol = 1e-10)
        @test isapprox(N(phys[H] * phys[OH]), 1e-14; rtol = 1e-10)
    end
    @test sameset(solve([x^2 + y^2 ~ 4, (x - 1)^2 + y^2 ~ 4], [x, y]),
                  [Dict(x => 1 // 2, y => sqrt(Sym(15)) / 2), Dict(x => 1 // 2, y => -sqrt(Sym(15)) / 2)])
    @test isempty(solve([x^2 + y^2 ~ 1, x^2 + y^2 ~ 4], [x, y]))
    @test sameset(solve([x^2 + y^2 ~ 1], [x, y]), [Dict(x => sqrt(1 - y^2), y => y), Dict(x => -sqrt(1 - y^2), y => y)])   # y free
    @test sameset(solve([1 / x + 1 / y ~ 1, x ~ y], [x, y]), [Dict(x => 2, y => 2)])         # rational
    # transcendental systems: unknowns through generators of their own, or given explicitly
    @test sameset(solve([x + y ~ 4, 2^x + 2^y ~ 10], [x, y]), [Dict(x => 1, y => 3), Dict(x => 3, y => 1)])   # SymPy #29315
    @test solve([2^x * 3^y ~ 12, x + y ~ 3], [x, y]) == [Dict(x => 2, y => 1)]
    @test sameset(solve([2^x + 2^y ~ 6, 2^(x + y) ~ 8], [x, y]), [Dict(x => 1, y => 2), Dict(x => 2, y => 1)])
    let (p, q) = Sym.((:p, :q))
        d = only(solve([p * exp(-90q) ~ 33, p * exp(-92q) ~ 66], [p, q]))   # SymPy #24060
        @test d[p] == Sym(33) / 2^45
        @test simplify(d[q] + log(Sym(2)) / 2) == 0
    end
    @test sameset(solve([sin(x) + cos(y) ~ 1, sin(x) - cos(y) ~ 0], [x, y]),
                  [Dict(x => PI / 6, y => PI / 3), Dict(x => PI / 6, y => 5PI / 3), Dict(x => 5PI / 6, y => PI / 3), Dict(x => 5PI / 6, y => 5PI / 3)])
    @test sameset(solve([sin(x) + cos(x) ~ 1, y ~ sin(x)], [x, y]), [Dict(x => 0, y => 0), Dict(x => PI / 2, y => 1), Dict(x => 2PI, y => 0)])   # [0, 2π], as for one equation
    @test solve([log(x) + log(y) ~ 1, log(x) - log(y) ~ 0], [x, y]) == [Dict(x => exp(Sym(1) // 2), y => exp(Sym(1) // 2))]
    @test sameset(solve([x * exp(y) ~ 2, y ~ log(x)], [x, y]),
                  [Dict(x => sqrt(Sym(2)), y => log(sqrt(Sym(2)))), Dict(x => -sqrt(Sym(2)), y => log(-sqrt(Sym(2))))])
    @test solve([x + y ~ PI / 2, sin(x) ~ cos(y)], [x, y]) == [Dict(x => PI / 2 - y, y => y)]
    let (s, c) = Sym.((:s, :c))
        # a free unknown's special values: the component where a basis element's content
        # (c - s) vanishes (the points were lost; SymPy #26070)
        sols = solve([x^2 + y^2 + 2x * y * s ~ 25, y^2 + 2x^2 - 2x * y * c + 2x * y * s ~ 25, 4x^2 + y^2 - 4x * y * c ~ 25, s^2 + c^2 ~ 1], [x, y, s, c])
        @test count(d -> d[c] == sqrt(Sym(2)) / 2, sols) == 2
        @test count(d -> d[y] == sqrt(Sym(5)), sols) == 2
        sols = solve([x^2 + y^2 + 2x * y * sin(a) ~ 25, y^2 + 2x^2 - 2x * y * cos(a) + 2x * y * sin(a) ~ 25, 4x^2 + y^2 - 4x * y * cos(a) ~ 25], [x, y, a])
        @test Dict(x => sqrt(Sym(10)), y => sqrt(Sym(5)), a => PI / 4) in map(d -> Dict(k => simplify(v) for (k, v) in d), sols)
        @test Dict(x => 0, y => 5, a => a) in sols                         # any a
        @test length(sols) == 6
    end
    @test sameset(solve([y ~ x^2 / (x - 1), x * (x - 1) ~ 0], [x, y]), [Dict(x => 0, y => 0)])   # pole dropped
    @test length(solve([x + y + z ~ 0, x * y + y * z + z * x ~ 0, x * y * z ~ 1], [x, y, z])) == 6
    @test length(solve([x^2 + y^2 ~ a^2, x ~ y], [x, y])) == 2                # a parameter
    for (eqs, vs, n) in (([x^2 + x * y + y^2 ~ 3, x^2 - y^2 ~ x - 1], [x, y], 4),
                         ([x^2 + y^2 + z^2 ~ 6, x * y ~ 2, y + z ~ 3], [x, y, z], 4),
                         ([0.5x^2 + y^2 ~ 1.5, x ~ 2y], [x, y], 2),                     # floats
                         ([x + 2y + 2z ~ 1, x^2 + 2y^2 + 2z^2 ~ x, 2x * y + 2y * z ~ y], [x, y, z], 4))
        ds = solve(eqs, vs)
        @test length(ds) == n && all(d -> holds(eqs, d), ds)
    end
    # a quintic in a system: its roots as RootOf objects; fsolve's numeric ones
    let ds5 = solve([y ~ x^5 - x - 1, y ~ 0], [x, y])
        @test length(ds5) == 5
        @test ds5[1][x] == SymJ.RootOf(x^5 - x - 1, x, 1)
    end
    @test length(SymJ.fsolve([y ~ x^5 - x - 1, y ~ 0], [x, y]; domain = ℂ)) == 5
    @test_throws ArgumentError solve([sin(x) ~ y, x ~ y^2], [x, y])
    @test solve([1 / x ~ 1], [x]) == [Dict(x => 1)]
    # the call's form fixes the result's: one equation and one unknown, or vectors of both
    @test solve(x ~ 2, x) == [Sym(2)]
    @test solve([x ~ 2], [x]) == [Dict(x => 2)]
    @test_throws ArgumentError solve(x ~ 2, [x])
    @test_throws ArgumentError solve([x ~ 2], x)
    @test_throws ArgumentError solve((x ~ 2,), x)
    @test_throws ArgumentError solve(x + y ~ 2, x, y)
    @test string(solve([x ≪ 1], [x])) == "(-∞, 1)"                # a one-unknown system

    # < and friends compare constants as numbers; with symbols, a pointer to ≪
    @test sqrt(Sym(2)) < 2 && Sym(π) > 3 && !(2 ≥ sqrt(Sym(5))) && Sym(1 // 3) <= 0.5
    @test sort([Sym(3), sqrt(Sym(2)), Sym(π)]) == [sqrt(Sym(2)), Sym(3), Sym(π)]
    @test_throws ArgumentError x + y < 2
    @test_throws ArgumentError x >= 1
    @test occursin("≪", (try x < 1 catch e; sprint(showerror, e) end))
    @test occursin("≧", (try x >= 1 catch e; sprint(showerror, e) end))
    # `x > 0` reaches SymJ as `0 < x` (from Julia 1.13 on); the message also names the
    # direction typed
    @test occursin("x ≫ 0", (try x > 0 catch e; sprint(showerror, e) end))
    @test occursin("x ≧ 1", (try x >= 1 catch e; sprint(showerror, e) end))
    @test occursin("x ≪ 1", (try x < 1 catch e; sprint(showerror, e) end))
    @test Sym(3) > 2
    @test !(2 >= Sym(3))
    # from Julia 1.13 on, no SymJ methods for > and >= (Base's y < x, y <= x): one would
    # invalidate inference of `a > 0` outside SymJ (notes/inference_leaks.md); on 1.12
    # they stay, as without them SymJ's precompile runs away
    @test VERSION < v"1.13-" || !any(m -> m.module === SymJ, methods(>))
    @test VERSION < v"1.13-" || !any(m -> m.module === SymJ, methods(>=))
    @test !any(m -> m.module === SymJ, methods(convert, (Type{Sym}, Sym)))

    # systems of inequalities: one unknown (sets), several (cylindrical, linear)
    @test string(solve([x ≫ 1, x ≪ 3], [x])) == "(1, 3)"
    @test string(solve((x^2 - 1) / (x - 1) ≫ 0, x)) == "(-1, 1) ∪ (1, ∞)"   # 1 is not in the domain
    @test string(solve((x^3 - x) / (x^2 - x) ≧ 0, x)) == "[-1, 0) ∪ (0, 1) ∪ (1, ∞)"
    @test string(solve((y + 1)^2 - y * (y + 2) ≫ 0, x)) == "(-∞, ∞)"   # constant once cancelled
    @test string(solve([x^2 ≪ 4, x ≧ 0], [x])) == "[0, 2)"
    @test string(solve([x^2 ~ 4, x ≫ 0], [x])) == "{2}"
    @test string(solve([x ≶ 2, x^2 ≦ 9], [x])) == "[-3, 2) ∪ (2, 3]"
    C2 = solve([x + y ≪ 2, y ≪ 3], [x, y])
    @test C2 isa SymJ.CylindricalSet && string(C2) == "y ∈ (-∞, 3), x ∈ (-∞, -y + 2)"
    T2 = solve([x ≧ 0, y ≧ 0, x + y ≦ 1], [x, y])
    @test string(T2) == "y ∈ [0, 1], x ∈ [0, -y + 1]"
    @test string(solve([x ≧ 0, y ≧ 0, x + y ≦ 1], [y, x])) == "x ∈ [0, 1], y ∈ [0, -x + 1]"
    @test Dict(x => 0.2, y => 0.3) in T2 && !(Dict(x => 0.8, y => 0.3) in T2) && Dict(x => 0, y => 1) in T2
    @test isempty(solve([x + y ≪ 1, x + y ≫ 2], [x, y]))
    S3 = solve([x + y + z ~ 1, x ≧ 0, y ≧ 0, z ≧ 0], [x, y, z])
    @test string(S3) == "z ∈ [0, 1], y ∈ [0, -z + 1], x = -y - z + 1"
    @test Dict(x => 0.5, y => 0.25, z => 0.25) in S3 && !(Dict(x => 0.5, y => 0.5, z => 0.25) in S3)
    @test string(solve([x ≧ 0, y ≧ 0, z ≧ 0, x + 2y + 3z ≦ 6], [x, y, z])) ==
          "z ∈ [0, 2], y ∈ [0, -3*z/2 + 3], x ∈ [0, -2*y - 3*z + 6]"
    # calling a set: a Bool with every unknown given, else the slice in the rest
    @test C2(x => 1, y => 0.5) === true && C2(x => 1, y => 4) === false
    @test string(C2(y => 1)) == "(-∞, 1)" && C2(y => 1) isa SymJ.SymSet && C2(y => 1)(0)
    T3 = solve([x ≧ 0, y ≧ 0, z ≧ 0, x + 2y + 3z ≦ 6], [x, y, z])
    @test string(T3(z => 1)) == "y ∈ [0, 3/2], x ∈ [0, -2*y + 3]"
    @test string(T3(z => 1, y => 0)) == "[0, 3]" && isempty(T3(x => 7))
    @test T3(x => 1, y => 1, z => 1) === true && T3(x => 2, y => 1, z => 1) === false
    @test isempty(solve([x + y ≪ 1, x + y ≫ 2], [x, y])(x => 0))
    @test_throws ArgumentError C2(z => 1)                                # not an unknown
    S1 = solve(x^2 ≫ 1, x)
    @test S1(2) && !S1(0) && S1(x => 2) && S1(Sym(3) // 2) && S1.var == x
    @test_throws ArgumentError S1(y => 2)
    @test_throws ArgumentError solve([x * y ≪ 1, x ≫ 0], [x, y])        # nonlinear: not yet
    @test_throws ArgumentError solve([x ≶ y, x ≫ 0], [x, y])           # not convex

    # inequalities: unions of intervals with exact endpoints
    S(r) = string(solve(r, x))
    @test S(x^2 ≫ 1) == "(-∞, -1) ∪ (1, ∞)" && S(x^2 ≦ 1) == "[-1, 1]"
    @test S(x^2 ≦ 0) == "{0}" && S(x^2 ≪ 0) == "∅" && S(x^2 + 1 ≫ 0) == "(-∞, ∞)"
    @test S((x - 1) / (x + 2) ≧ 0) == "(-∞, -2) ∪ [1, ∞)" && S(1 / x ≪ 0) == "(-∞, 0)"
    @test S(x^3 - x ≧ 0) == "[-1, 0] ∪ [1, ∞)" && S(x^2 - 2 ≪ 0) == "(-sqrt(2), sqrt(2))"
    @test S(x ≶ 3) == "(-∞, 3) ∪ (3, ∞)" && S((x - 1)^2 ≫ 0) == "(-∞, 1) ∪ (1, ∞)"
    @test S(x^2 ≧ x) == "(-∞, 0] ∪ [1, ∞)"
    P2s, T = solve(x^2 ≫ 1, x), solve(x ≦ 3, x)
    @test P2s isa SymJ.SymSet && !(0 in P2s) && 2 in P2s && -1.5 in P2s && !(-1 in P2s)
    @test string(P2s ∪ T) == "(-∞, ∞)" && string(P2s ∩ T) == "(-∞, -1) ∪ (1, 3]"
    @test string(setdiff(T, P2s)) == "[-1, 1]" && isempty(setdiff(T, T))
    # ⊆, with a set or one of its intervals
    @test solve(x^2 ≪ 1, x) ⊆ T
    @test !(T ⊆ P2s)
    @test P2s.intervals[1] ⊆ P2s
    @test !(solve(x ≦ 1, x) ⊆ P2s.intervals[1])
    @test sqrt(Sym(2)) in solve(x^2 ≦ 2, x) && !(sqrt(Sym(2)) in solve(x^2 ≪ 2, x))
    # exponentials (stored as ℯ^u) and other positive bases to a power in x
    @test S(exp(x) ≫ 2) == "(log(2), ∞)"
    @test S(Sym(2)^x ≫ 3) == "(log(3)/log(2), ∞)"
    @test S((Sym(1) // 2)^x ≪ Sym(1) // 8) == "(3, ∞)"
    @test S(Sym(2)^x + Sym(4)^x ≪ 6) == "(-∞, 1)"
    @test S(exp(-x^2) ≫ Sym(1) // 2) == "(-sqrt(log(2)), sqrt(log(2)))"
    @test S(exp(1 / x) ≫ 2) == "(0, 1/log(2))"
    @test S(exp(sqrt(x)) ≫ 2) == "(log(2)^2, ∞)"
    @test S(x * exp(x) ≪ 1) == "(-∞, lambertw(1))"
    @test S(exp(x) ≪ 0) == "∅"
    # parameters (real, generic): by cases on the facts that decide the set
    let b = Sym(:b), cs = solve(a * x ≫ 1, x)
        @test cs isa SymJ.Cases
        @test length(cs) == 2                                      # (no case a = 0)
        @test string(cs(a => 2)) == "(1/2, ∞)"
        @test string(cs(a => -2)) == "(-∞, -1/2)"
        @test string(solve(a * x ≫ 1, x; assume = @assume(a > 0))) == "(1/a, ∞)"
        @test S(x ≫ a) == "(a, ∞)"
        @test S(1 / (x - a) ≫ 0) == "(a, ∞)"
        q = solve(x^2 ≦ a, x)
        @test length(q) == 3
        @test string(q(a => 0)) == "{0}"
        @test string(q(a => 4)) == "[-2, 2]"
        @test isempty(q(a => -1))
        @test length(solve(x^2 ≪ a, x)) == 2                       # a ≤ 0 merged: ∅
        r = solve((x - a) * (x - b) ≪ 0, x)
        @test string(r(a => 1, b => 3)) == "(1, 3)"
        @test isempty(r(a => 2, b => 2))
        u = solve(x^2 + a * x + 1 ≫ 0, x)
        @test string(u(a => 2)) == "(-∞, -1) ∪ (-1, ∞)"            # the double root
        @test string(u(a => 1)) == "(-∞, ∞)"
        @test string(solve((x - a) / (x - 1) ≧ 0, x)(a => 3)) == "(-∞, 1) ∪ [3, ∞)"
        @test_throws ArgumentError solve(x^3 ≫ a, x)               # odd roots: not yet
        @test_throws ArgumentError solve(exp(x) ≫ a, x)            # rational in x only
    end
    @test_throws ArgumentError solve(sin(x) ≫ 0, x)
    @test_throws ArgumentError solve(x^5 + a * x + 1 ~ 0, x)  # degree 5, symbolic

    # decomposable polynomials of degree above 4: exact, through the components
    for p in ((x^2 + x)^3 - 2, (x^3 + x)^2 - 3, (x^2 + 1)^4 + (x^2 + 1) + 1, (x^3 - 3x)^3 - 3(x^3 - 3x) - 1, x^6 - 5x^3 + 1)
        p = expand(p)
        rs = solve(p ~ 0, x)
        @test length(rs) == length(SymJ._xcoeffs_sym(p, x)) - 1
        @test all(r -> abs(N(subs(p, x => r))) < 1e-8, rs)
        @test !any(r -> SymJ.isnumber(r) && SymJ.isfloat(r.num), rs)
    end
    @test (-1 + sqrt(1 + 4 * Sym(2)^(1 // 3))) / 2 in solve(expand((x^2 + x)^3 - 2) ~ 0, x)

    # products: solved factor by factor
    @test solve(diff((a / x)^x, x) ~ 0, x) == [a / SymJ.E]         # (a/x)^x is never 0
    @test solve(diff(x^x, x) ~ 0, x) == [1 / SymJ.E]
    @test solve(x * exp(x) ~ 0, x) == [0]
    @test solve((x - 1)^2 * exp(2x) ~ 0, x) == [1]
    @test solve(2^x * (x + 1) ~ 0, x) == [-1]
    @test solve(exp(x) * (exp(x) - 3) ~ 0, x) == [log(Sym(3))]
    @test solve(x^2 * cos(x) ~ 0, x) == [0, PI / 2, 3PI / 2]
    @test solve((x - 1) * log(x + 2) ~ 0, x) == [-1, 1]
    @test solve(diff(x * exp(-x), x) ~ 0, x) == [1]                 # a common factor
    @test solve(x * log(x) ~ 0, x) == [1]                           # log(0) is not defined
    @test solve(sin(x) * log(x) ~ 0, x) == [1, PI, 2PI]
    @test solve(sqrt(x) * (x - 1) ~ 0, x) == [0, 1]
    # removable singularities: cancel removes x - 1, but x = 1 is not in the domain
    @test solve((x^2 - 1) / (x - 1) ~ 2, x) == Sym[]
    @test solve((x^2 - 1) / (x - 1) ~ 3, x) == [2]
    @test solve(tan(x) * cos(x) ~ 0, x) == [0]                      # π/2: tan is not defined
    let (a,) = Sym.((:a,))
        @test solve((x^2 - a^2) / (x - a) ~ 2a, x) == Sym[]
    end
    # rational powers of x as powers of one root of x (t = x^(1/10): t³ + t² = 3); the
    # root kept unexpanded, whose numeric check otherwise loses it to cancellation
    let r = solve(x^(3 // 10) + x^(1 // 5) ~ 3, x)
        @test length(r) == 1
        @test N(r[1]) ≈ 4.997466445630026
    end
    # a high degree (u = x^(3/100): degree 181): no roots in radicals, and too many for
    # RootOf objects (to degree 16), an error; numeric
    # roots, not NaN, from fsolve
    @test_throws ArgumentError solve(x^(543 // 100) + x^(222 // 100) ~ 5033 // 100, x)
    let r = SymJ.fsolve(x^(543 // 100) + x^(222 // 100) ~ 5033 // 100, x)
        @test N(r[1]) ≈ 2.0204868226226256
        @test all(v -> abs(N(v^(543 // 100) + v^(222 // 100)) - 50.33) < 1e-8, r)
    end
    # several radicals: squared away one at a time, extraneous roots dropped
    @test solve(sqrt(x) + sqrt(x + 5) ~ 5, x) == [4]
    @test solve(sqrt(x + 1) - sqrt(x - 1) ~ 1, x) == [5 // 4]
    @test solve(sqrt(x) - sqrt(x + 1) ~ 2, x) == Sym[]
    @test solve(sqrt(x^2 + 1) ~ sqrt(2x^2 - 3), x) == [-2, 2]
    let (y,) = Sym.((:y,))             # implicit differentiation: where dy/dx = 0
        cs = solve(3sqrt(x^2 + y^2) - x * sqrt(x^2 + y^2) - x * sqrt((3 - x)^2 + (3 - y)^2) ~ 0, x)
        @test cs == [y, 3y / (2y - 3)]
        @test solve(3sqrt(x^2 + y^2) - x * sqrt(x^2 + y^2) - x * sqrt((3 - x)^2 + (3 - y)^2) ~ 0, x;
                    assume = (y ~ 3 // 2,)) == [3 // 2]      # 3y/(2y - 3) has no value there
    end
end

@testset "solve with assumptions" begin
    @syms a b n
    # a float double root split by rounding into a complex pair is taken as real, with a
    # warning (SymPy #30346)
    let eq = -1.30616509926855e-8 * x^3 + 0.00273103448275862 * x ~ 0.480662068965517
        rs = @test_logs (:warn, r"taken as real") solve(eq, x; assume = (x ≧ 0, x ≦ 264))
        @test length(rs) == 1
        @test isapprox(N(only(rs)), 264; rtol = 1e-10)
    end
    @test solve(x^2 ~ 4, x; assume = (x ≫ 0,)) == [2] == solve(x^2 ~ 4, x; assume = @assume(x > 0))
    @test solve(x^2 ~ 2, x; assume = @assume(x in Rationals)) == Sym[]
    @test (@assuming x > 0 begin
        solve(x^2 ~ 4, x)
    end) == [2]
    @test @assuming(x > 0, x != 2, begin solve(x^2 ~ 4, x) end) == Sym[]
    @test (@assuming x >= 1 begin
        @assuming x < 3 begin solve(x^2 ~ 9, x) end              # nested: both apply
    end) == Sym[]
    @test solve(x^2 ~ 4, x; assume = Assumptions(x ≶ 2)) == [-2]
    @test solve(x^2 ~ -1, x; assume = (x ∈ ℝ,)) == Sym[]
    @test solve(x^3 ~ 8, x; assume = (x ∈ ℝ,)) == [2]
    @test solve(x^2 - 5x + 6 ~ 0, x; assume = (x ≫ 2,)) == [3]
    @test solve(x^2 ~ a, x; assume = (x ≫ 0, a ≫ 0)) == [sqrt(a)]
    @test solve(x^2 ~ a, x; assume = (x ≫ 0, a ~ 9)) == [3]        # a substituted
    @test solve(x^2 ~ -1, x) == [-IM, IM]                          # none: unchanged
    assuming(x ≫ 0) do
        @test solve(x^2 ~ 4, x) == [2]
        @test solve(x^2 ~ 4, x; assume = (x ≪ 1,)) == Sym[]       # the keyword adds
        @test string(solve(x^2 ≫ 1, x)) == "(1, ∞)"
    end
    # cases: a sign split when a is real, the fact and its negation when not
    cs = solve(x^2 ~ a, x; assume = (x ∈ ℝ, a ∈ ℝ))
    @test cs isa SymJ.Cases && length(cs) == 3
    @test cs[1] == (Any[a ≪ 0] => Sym[]) && cs[2] == (Any[a ~ 0] => [Sym(0)])
    @test cs(a => 4) == [-2, 2] && cs(a => 0) == [0] && cs(a => -1) == Sym[]
    cs = solve(x^2 ~ a, x; assume = (x ≫ 0,))
    @test length(cs) == 2 && cs[1] == (Any[a ≫ 0] => [sqrt(a)])
    @test cs(a => 4) == [2] && cs(a => -1) == Sym[] && cs[a => 4] == cs[1]
    cs = solve(a * x ~ 1, x; assume = (x ≫ 0,))
    @test cs(a => 2) == [1 // 2]
    @test cs(a => 0) == Sym[]
    @test cs(a => -1) == Sym[]
    # drop_empty: the cases with no solutions dropped, one left given as its solutions
    @test solve(x^2 ~ a, x; assume = (x ≫ 0,), drop_empty = true) == [sqrt(a)]
    @test solve(x^2 ~ 4, x; assume = (x ≫ 0,), drop_empty = true) == [2]
    # an equation the methods do not take, simplified under the assumptions and solved
    # again: a rose in polar coordinates is 1 - r - 3 sin 6θ for r > 0
    let r = SymJ.Sym(:r), θ = SymJ.Sym(:θ)
        rose = 1 - ((x^2 + y^2)^(Sym(7) // 2) + 18x * y^5 - 60x^3 * y^3 + 18x^5 * y) / (x^2 + y^2)^3
        rp = subs(rose, x => r * cos(θ), y => r * sin(θ))
        @test solve(rp ~ 0, r; assume = (r ≫ 0,), drop_empty = true) == [1 - 3sin(6θ)]
        # without assumptions, the error says which one helps
        err = try solve(rp ~ 0, r) catch e; e end
        @test occursin("with assume = (r ≫ 0,) it can be solved", err.msg)
    end
    @test solve(x^2 ~ -4, x; assume = (x ∈ ℝ,), drop_empty = true) == Sym[]
    cs = solve(x^2 ~ a, x; assume = (x ∈ ℝ, a ∈ ℝ), drop_empty = true)
    @test cs isa SymJ.Cases
    @test length(cs) == 2
    let (x0, v0, α, t) = Sym.((:x0, :v0, :α, :t))                   # the projectile's t(x)
        @test solve(x ~ x0 + v0 * cos(α) * t, t; assume = (x0 ∈ ℝ, v0 ∈ ℝ, α ∈ ℝ, t ≫ 0), drop_empty = true) ==
              [(x - x0) / (v0 * cos(α))]
    end
    cs = solve(x^2 ~ 9, x; assume = (x ≫ a,))
    @test [c.second for c in cs] == [[-3, 3], [3], [3], Sym[]]
    @test cs(a => -5) == [-3, 3] && cs(a => 0) == [3] && cs(a => 4) == Sym[]
    cs = solve(x^2 - 3x + 2 ~ 0, x; assume = (n ∈ ℤ, x ≪ n))
    @test cs(n => 1) == Sym[] && cs(n => 2) == [1] && cs(n => 5) == [1, 2]
    # rationality of constants: radicals, π and ℯ
    @test solve(x^2 ~ 2, x; assume = (x ∈ ℚ,)) == Sym[] == solve(x^2 ~ 2, x; assume = (x ∈ ℤ,))
    @test solve(4x^2 ~ 1, x; assume = (x ∈ ℚ,)) == [-1 // 2, 1 // 2]
    @test solve(4x^2 ~ 1, x; assume = (x ∈ ℤ,)) == Sym[]
    @test solve(x^2 - x - 1 ~ 0, x; assume = (x ∈ ℚ,)) == Sym[]
    @test solve(x^3 ~ 2, x; assume = (x ∈ ℚ,)) == Sym[]          # complex roots too
    s2, s3, s6 = sqrt(Sym(2)), sqrt(Sym(3)), sqrt(Sym(6))
    @test SymJ._const_rational(s2 * s3 * s6) === true && SymJ._const_rational(s2 * s3) === false
    @test SymJ._const_rational(2 + 3 * PI) === false && SymJ._const_rational(PI * E) === nothing
    @test SymJ._const_rational(s2 + s3) === nothing                # several radicals: unknown
    @test !(s2 ∈ ℚ) && !(PI ∈ ℤ) && (s2 * s3 * s6 ∈ ℤ)
    cs = solve(2x ~ n, x; assume = (x ∈ ℤ,))
    @test length(cs) == 2 && cs[1].second == [n / 2]
    @test occursin("a > 0  =>  [sqrt(a)]", sprint(show, MIME"text/plain"(), solve(x^2 ~ a, x; assume = (x ≫ 0,))))
    # inequalities: within the unknown's set
    @test string(solve(x^2 ≫ 1, x; assume = (x ≪ 0,))) == "(-∞, -1)"
    # a fact about a product: no recursion (a's sign through the bounds of a*b)
    P = @assume(a * b > 0, a in Reals, b in Reals)
    @test SymJ._signs(a, P) == 0x07 && SymJ._signs(a * b, P) == 0x04
    @test solve(x^2 ~ a * b, x; assume = P) == [-sqrt(a * b), sqrt(a * b)]
    # a product's zero split one factor at a time; linear conditions solved for a symbol
    @test SymJ._solved_for(Relation(:lt, a - b, Sym(0))) in (a ≪ b, b ≫ a)
    @test SymJ._zero_factor(a * b, Assumptions()) in (a, b)
    cs = solve(x^2 ~ 9, x; assume = @assume(x > a - b))
    @test length(cs) == 4 && cs(a => 0, b => 5) == [-3, 3] && cs(a => 5, b => 0) == Sym[]
    @test occursin("a - 3 < b < a + 3", sprint(show, MIME"text/plain"(), cs))
    @test_throws ArgumentError solve(x^2 ~ 4, x; assume = (x ≫ 1, x ≪ 0))   # contradictory
    # a predicate on a symbol is false (not known), and the message says so
    @test !isodd(x)
    @test occursin("isodd(n)", (try Assumptions(isodd(x)) catch e; sprint(showerror, e) end))
    # membership of ±x + k (ℤ) or c x + d (ℚ, ℝ, ℂ) is membership of x (SymPy #29082)
    @test iszero(refine(sin(PI * x); assume = (-x ∈ ℤ,)))
    @test iszero(refine(sin(PI * x); assume = (x + 3 ∈ ℤ,)))
    @test iszero(refine(imag(x); assume = (2x - 1 ∈ ℝ,)))
    @test_throws ArgumentError Assumptions(2x ∈ ℤ)          # says less than x ∈ ℤ
    @test_throws ArgumentError Assumptions(x^2 ∈ ℝ)
    # b^q, b < 0 and q real, not an integer, is not real (SymPy #29335)
    @test SymJ._isreal(x^y, Assumptions(x ≪ 0, y ∈ ℚ, y ∉ ℤ)) === false
    @test SymJ._isreal(x^y, Assumptions(x ≪ 0, y ∈ ℚ)) === nothing
end

@testset "solveset" begin
    SS, PI, IM = SymJ.solveset, SymJ.PI, SymJ.IM
    S(eq; kw...) = string(SS(eq, x; kw...))
    # periodic: families {a + Pn}, merged where their offsets are equally spaced
    @test S(sin(x) ~ 1 // 2) == "{2*n*π + π/6 | n ∈ ℤ} ∪ {2*n*π + 5*π/6 | n ∈ ℤ}"
    @test S(cos(x) ~ 0) == "{n*π + π/2 | n ∈ ℤ}"
    @test S(tan(x) ~ 1) == "{n*π + π/4 | n ∈ ℤ}"
    @test S(sin(x)^2 ~ 1 // 4) == "{n*π + π/6 | n ∈ ℤ} ∪ {n*π + 5*π/6 | n ∈ ℤ}"
    let T = SS(sin(2x) ~ cos(x), x)                       # every solution, once
        @test collect(T ∩ solve([x ≧ 0, x ≪ 2PI], [x])) == [PI / 6, PI / 2, 5PI / 6, 3PI / 2]
    end
    # over ℝ against ℂ
    @test isempty(SS(cos(x) ~ 2, x))
    @test S(cos(x) ~ 2; domain = ℂ) == "{2*n*π + acos(2) | n ∈ ℤ} ∪ {2*n*π - acos(2) | n ∈ ℤ}"
    @test S(exp(x) ~ 2) == "{log(2)}"
    @test S(exp(x) ~ 2; domain = ℂ) == "{2*im*n*π + log(2) | n ∈ ℤ}"
    @test isempty(SS(exp(x) ~ -1, x))
    @test S(exp(x) ~ -1; domain = ℂ) == "{2*im*n*π + im*π | n ∈ ℤ}"
    @test S(x^2 ~ -4; domain = ℂ) == "{-2*im, 2*im}"
    @test S(cosh(x) ~ 1) == "{0}"
    # nested: each function inverted in turn
    @test S(sin(sin(x)) ~ 0) == "{n*π | n ∈ ℤ}"
    @test S(sin(sin(x)) ~ 0; domain = ℂ) == "{2*m*π + asin(n*π) | n, m ∈ ℤ} ∪ {2*m*π - asin(n*π) + π | n, m ∈ ℤ}"
    @test S(sin(x^2) ~ 0) == "{-sqrt(n*π) | n ∈ ℤ, n >= 0} ∪ {sqrt(n*π) | n ∈ ℤ, n >= 0}"
    @test S(exp(sin(x)) ~ 1) == "{n*π | n ∈ ℤ}"
    # finite, unsolved, inequalities
    @test collect(SS(x^2 ~ 4, x)) == [-2, 2]
    @test SS(x ~ sin(x), x).unsolved[1] isa SymJ.ConditionSet
    @test string(SS(x^2 ≪ 1, x)) == "(-1, 1)"
    # membership and cutting to an interval
    C0 = SS(cos(x) ~ 0, x)
    @test 3PI / 2 in C0
    @test -PI / 2 in C0
    @test !(1 in C0)
    @test collect(C0 ∩ solve([x ≧ 0, x ≦ 2PI], [x])) == [PI / 2, 3PI / 2]
    @test_throws ArgumentError collect(C0)
    @test_throws ArgumentError SS(x ~ 1, x; domain = ℚ)
    # parameters over ℝ: real, the answer by cases on them, equal neighbours merged
    let a = Sym(:a)
        @test string(SS(sin(x) ~ a, x)) == "Pair{Vector{Any}, SymJ.SolutionSet}[[a ≪ -1] => ∅, " *
              "[a ≧ -1, a ≦ 1] => {2*n*π + asin(a) | n ∈ ℤ} ∪ {2*n*π - asin(a) + π | n ∈ ℤ}, [a ≫ 1] => ∅]"
        cs = SS(exp(x) ~ a, x)
        @test isempty(cs(a => -1))
        @test collect(cs(a => 2)) == [log(Sym(2))]
        @test S(log(x) ~ a) == "{exp(a)}"
        @test collect(SS(x^2 ~ a, x)(a => 0)) == [0]
        @test S(tan(x) ~ a) == "{n*π + atan(a) | n ∈ ℤ}"
        @test S(sin(x) ~ a; domain = ℂ) == "{2*n*π + asin(a) | n ∈ ℤ} ∪ {2*n*π - asin(a) + π | n ∈ ℤ}"
        # Lambert's W: the real branches, W₀ and W₋₁ on [-1/e, 0), by cases for a parameter
        cw = SS(x * exp(x) ~ a, x)
        @test isempty(cw(a => -1))
        @test length(collect(cw(a => -Sym(1) // 10))) == 2
        @test collect(cw(a => 1)) == [lambertw(Sym(1))]
        @test S(x * exp(x) ~ a; domain = ℂ) == "{lambertw(a, n) | n ∈ ℤ}"
    end
    @test collect(SS(x * exp(x) ~ -Sym(1) // 10, x)) == [lambertw(-Sym(1) // 10, -1), lambertw(-Sym(1) // 10)]
    @test isempty(SS(x * exp(x) ~ -1, x))
    @test S(x * exp(x) ~ 1; domain = ℂ) == "{lambertw(1, n) | n ∈ ℤ}"
    @test S(2^x ~ 4x; domain = ℂ) == "{-lambertw(-log(2)/4, n)/log(2) | n ∈ ℤ}"
    @test S(x^2 * exp(x) ~ 1; domain = ℂ) == "{2*lambertw(1/2, n) | n ∈ ℤ} ∪ {2*lambertw(-1/2, n) | n ∈ ℤ}"
    # membership in families not linear in their variable: n solved for, or Lambert's
    # branch found numerically
    L = SS(x * exp(x) ~ 1, x; domain = ℂ)
    @test SymJ.apply_function(:lambertw, Sym[1, -1]) in L
    @test SymJ.apply_function(:lambertw, Sym[1, 3]) in L
    @test !(Sym(2) in L)
    R = SS(sin(x^2) ~ 0, x)
    @test sqrt(2PI) in R
    @test !(sqrt(Sym(2)) in R)
    # several trigonometric functions of one angle with a parameter: by cases, through one
    # of them or tan(x/2); u = π apart (a = -1 for sin + cos)
    let a = Sym(:a)
        cs = SS(sin(x) + cos(x) ~ a, x)
        @test length(cs.cases) == 4
        @test PI / 2 in cs(a => 1)
        @test Sym(0) in cs(a => 1)
        @test isempty(cs(a => 2))
        @test PI in cs(a => -1)
        @test 3PI / 2 in cs(a => -1)
        @test !(PI / 2 in cs(a => -1))
        ct = SS(tan(x) + cot(x) ~ a, x)
        @test isempty(ct(a => 1))
        @test PI / 4 in ct(a => 2)
        c2 = SS(sin(x)^2 + cos(x) ~ a, x)
        @test isempty(c2(a => 2))
        @test PI / 2 in c2(a => 1)
        @test Sym(0) in c2(a => 1)
        @test length(c2.cases) == 4
        c3 = SS(sin(x) - a * cos(x) ~ 0, x)
        @test PI / 4 in c3(a => 1)
        @test PI in c3(a => 0)
    end
end

@testset "fsolve" begin
    @syms x y
    F = SymJ.fsolve
    holds(eq, r) = abs(N(subs(lhs(eq) - rhs(eq), x => r))) <= 1e-10
    # transcendental: real roots on the line, or on an interval
    @test N.(F(cos(x) ~ x, x)) ≈ [0.7390851332151607]
    let eq = log(x) + sin(x) ~ 1
        rs = F(eq, x)
        @test length(rs) == 3
        @test all(r -> holds(eq, r), rs)
        @test N.(F(eq, x, (0, 4))) ≈ [1.1099563755802675, 3.3530284715132392]
        @test N.(F(eq, x, 0, 4)) ≈ [1.1099563755802675, 3.3530284715132392]
        # with complex roots near the axis: two more
        rc = F(eq, x; domain = ℂ)
        @test length(rc) == 5
        @test count(r -> !iszero(imag(N(r))), rc) == 2
    end
    @test N.(F(x * exp(x^2) ~ 1, x)) ≈ [0.6529186404192047]
    @test length(F(sin(x) ~ x / 100, x)) == 63
    # infinitely many roots: those nearest the origin, with a warning
    @test_logs (:warn,) match_mode = :any F(tan(x) ~ x, x)
    # polynomials through their exact roots: real ones, all of them with domain = ℂ, in an
    # interval; a rational function's poles are not roots
    @test N.(F(x^5 - x + 1 ~ 0, x)) ≈ [-1.1673039782614187]
    @test length(F(x^5 - x + 1 ~ 0, x; domain = ℂ)) == 5
    @test N.(F(x^3 - 2x ~ 0, x, (0, 10))) ≈ [0.0, sqrt(2)]
    @test N.(F((x^2 - 1) / (x - 1) ~ 0, x)) ≈ [-1.0]
    @test N.(F(x^2 - 2.0 ~ 0, x)) ≈ [-sqrt(2), sqrt(2)]
    # a set of reals (SymJ.interval) in the place of (a, b) or as the domain; open ends
    # keep a root at that end out, closed ends keep it in
    let I = SymJ.interval, p = Sym(π)
        @test N.(F(sin(x) ~ 0, x, I(0, 2p))) ≈ [0, π, 2π]
        @test N.(F(sin(x) ~ 0, x; domain = I(0, 2p))) ≈ [0, π, 2π]
        @test N.(F(sin(x) ~ 0, x; domain = I(0, 2p; right_open = true))) ≈ [0, π]
        @test N.(F(sin(x) ~ 0, x; domain = I(0, 2p; left_open = true, right_open = true))) ≈ [π]
        @test N.(F(sin(x) ~ 0, x; domain = I(p, 2p; left_open = true))) ≈ [2π]
        @test N.(F(cos(x) ~ x, x; domain = I(0, 1))) ≈ [0.7390851332151607]
        @test isempty(F(cos(x) ~ x, x; domain = I(1, 2)))
        @test N.(F(x^3 - 2x ~ 0, x; domain = I(0, 10; left_open = true))) ≈ [sqrt(2)]
        @test N.(F(x^3 - 2x ~ 0, x; domain = I(0, 10))) ≈ [0, sqrt(2)]
        @test N.(F(x^2 - 2 ~ 0, x; domain = I(-Inf, 0))) ≈ [-sqrt(2)]
        @test N.(F(x^2 - 2 ~ 0, x; domain = I(sqrt(Sym(2)), 3; left_open = true))) == Float64[]
        @test N.(F(x^2 - 2 ~ 0, x; domain = I(sqrt(Sym(2)), sqrt(Sym(2))))) ≈ [sqrt(2)]
        # a union of intervals (from solving an inequality)
        @test N.(F(sin(x) ~ 0, x; domain = solve(x^2 ≫ 4, x) ∩ I(-4, 4))) ≈ [-π, π]
        # the interval once; real roots only
        @test_throws ArgumentError F(sin(x) ~ 0, x, (0, 1); domain = I(0, 1))
        @test_throws ArgumentError F(sin(x) ~ 0, x, I(0, 1); domain = I(0, 1))
        @test_throws ArgumentError F(sin(x) ~ 0, x, I(0, 1); domain = ℂ)
        @test_throws ArgumentError F(sin(x) ~ y, x; domain = I(0, 1))
    end
    # solve is unchanged: no exact method, an error
    @test_throws ArgumentError solve(cos(x) ~ x, x)
    # what fsolve does not take
    @test_throws ArgumentError F(cos(x) ~ y, x)
    @test_throws ArgumentError F(cos(x) ~ x, x, (0, 1); domain = ℂ)
    @test_throws ArgumentError F(cos(x) ~ x, x; domain = ℤ)
    @test_throws ArgumentError F(cos(x) ≪ x, x)
    # systems: one solution, in the ranges or from the starting values given
    let eqs = [x^2 + y^2 ~ 4, exp(x) ~ y]
        s = only(F(eqs, [x, y], [x => (0, 2)]))
        @test N(s[x]) ≈ 0.6392630748084189
        @test abs(N(subs(lhs(eqs[1]) - rhs(eqs[1]), s...))) <= 1e-10
        @test N(only(F(eqs, [x, y], [x => (-3, 0)]))[x]) ≈ -1.995373170063196
    end
    @test N(only(F([sin(x) ~ y, x + y ~ 1], [x, y], [x => 0.5, y => 0.5]))[x]) ≈ 0.5109734293885692
    let z = Sym(:z), s = only(F([x + y + z ~ 6, x * y * z ~ 6, x^2 + y^2 + z^2 ~ 14], [x, y, z], [x => (0, 1.5), y => (1.5, 2.5)]))
        @test N(s[z]) ≈ 3
    end
    # a complex solution from a complex start (not polynomial)
    @test N(only(F([exp(x) + y^2 ~ 0, x ~ y], [x, y], [x => 0.5im, y => 0.5im]; domain = ℂ))[x]) isa Complex
    # none found (not polynomial): an error, not []
    @test_throws ArgumentError F([exp(x) + y^2 ~ -1, x ~ y], [x, y])
    # a polynomial system: all its solutions, real ones (in the ranges), or complex ones too
    @test length(F([x^3 + y^3 ~ 1, x^2 + y ~ 3], [x, y])) == 2
    @test length(F([x^3 + y^3 ~ 1, x^2 + y ~ 3], [x, y]; domain = ℂ)) == 6
    @test length(F([x^3 + y^3 ~ 1, x^2 + y ~ 3], [x, y], [x => (0, 10)])) == 1
    @test F([x^2 + y^2 ~ -1, x ~ y], [x, y]) == Dict{Sym,Sym}[]
    @test length(F([x^2 + y^2 ~ -1, x ~ y], [x, y]; domain = ℂ)) == 2
    @test_throws ArgumentError F([x + y ~ 1, 2x + 2y ~ 2], [x, y])          # infinitely many
    # constant coefficients that are not numbers (√2, 10^(1/20)): still polynomial, all solutions
    @test length(F([sqrt(Sym(2)) * x ~ y, x^2 + y^2 ~ 3], [x, y])) == 2
    @test N.(F(sqrt(Sym(2)) * x^2 - 1 ~ 0, x)) ≈ [-2^(-1 / 4), 2^(-1 / 4)]
    @test_throws ArgumentError F([x ~ 1], [x, y])
    @test_throws ArgumentError F([x + Sym(:z) ~ 1, x - y ~ 0], [x, y])
end

@testset "linear_eq_to_matrix" begin
    @syms a
    A, b = SymJ.linear_eq_to_matrix([x + 2y ~ 3, a * x - y ~ 1], [x, y])
    @test A == Sym[1 2; a -1]
    @test b == Sym[3, 1]
    @test A \ b == [Sym(5) / (2a + 1), (3a - 1) / (2a + 1)]
    # terms on both sides, a missing unknown, fractions
    A2, b2 = SymJ.linear_eq_to_matrix([x / 2 + 1 ~ y, z ~ 4 - x], (x, y, z))
    @test A2 == Sym[Sym(1)//2 -1 0; 1 0 1]
    @test b2 == Sym[-1, 4]
    @test SymJ.linear_eq_to_matrix(x + y ~ 1, [x, y]) == (Sym[1 1], Sym[1])
    @test_throws ArgumentError SymJ.linear_eq_to_matrix([x * y ~ 1], [x, y])
    @test_throws ArgumentError SymJ.linear_eq_to_matrix([sin(x) ~ 1], [x])
    @test_throws ArgumentError SymJ.linear_eq_to_matrix([x + y], [x, y])
end


@testset "system solutions list the unknowns in order" begin
    @syms x y z a
    s = solve([-x^2 + y ~ 2, x^2 + y ~ 0], [x, y])
    @test s isa Vector{OrderedDict{Sym,Sym}}
    @test all(d -> collect(keys(d)) == [x, y], s)
    @test all(d -> collect(keys(d)) == [y, x], solve([-x^2 + y ~ 2, x^2 + y ~ 0], [y, x]))
    @test collect(keys(only(solve([x + y + z ~ 1, x - z ~ 0], [z, y, x])))) == [z, y, x]
    @test only(solve([x + y ~ 3, x - y ~ 1], [x, y])) == Dict(x => 2, y => 1)   # equal to a Dict
    # inside Cases too
    c = solve([a * x + y ~ 1, x - y ~ 2], [y, x]; assume = (a ∈ ℝ, a ≧ 0))
    @test collect(keys(only(c))) == [y, x]
    # fsolve's systems
    @test all(d -> collect(keys(d)) == [y, x], SymJ.fsolve([x^3 + y^3 ~ 1, x^2 + y ~ 3], [y, x]))
    # the type prints by its short name after `using SymJ`
    @test Base.isexported(SymJ, :OrderedDict)
end

@testset "integer solutions of nonlinear equations (Diophantine)" begin
    @syms x y z
    Z2 = (x ∈ ℤ, y ∈ ℤ)
    C1 = Sym(:C1)
    pairs(sols) = Set((s[x], s[y]) for s in sols)
    # the points of the solutions, families at C1 in ks (evaluated closely, then rounded)
    function points(sols, ks)
        out = Set{Tuple{BigInt,BigInt}}()
        for s in sols, k in (has(s[x], C1) || has(s[y], C1) ? ks : (0,))
            v = [round(BigInt, real(SymJ.evalf(subs(s[u], C1 => k), BigFloat, 2000))) for u in (x, y)]
            push!(out, (v[1], v[2]))
        end
        out
    end
    # every integer solution in a box among the points, every point a solution
    function agrees(F, sols; box = 40, ks = -12:12)
        P = points(sols, ks)
        brute = Set((X, Y) for X in big(-box):big(box), Y in big(-box):big(box) if iszero(F(X, Y)))
        all(p -> iszero(F(p...)), P) && issubset(brute, P)
    end
    # xy-form, through the divisors
    @test pairs(solve([x * y ~ 6], [x, y]; assume = Z2)) ==
          Set(Sym.(p) for p in [(1, 6), (2, 3), (3, 2), (6, 1), (-1, -6), (-2, -3), (-3, -2), (-6, -1)])
    @test agrees((X, Y) -> 3X * Y + 2X - 5Y + 7, solve([3x * y + 2x - 5y + 7 ~ 0], [x, y]; assume = Z2))
    # ellipses: finitely many
    @test length(solve([x^2 + y^2 ~ 25], [x, y]; assume = Z2)) == 12
    @test agrees((X, Y) -> 3X^2 + X * Y + 2Y^2 - 5X + 4Y - 100, solve([3x^2 + x * y + 2y^2 - 5x + 4y ~ 100], [x, y]; assume = Z2))
    @test agrees((X, Y) -> X^2 + X * Y + Y^2 - 7, solve([x^2 + x * y + y^2 ~ 7], [x, y]; assume = Z2))
    # parabolic (b² = 4ac): families quadratic in C1
    @test agrees((X, Y) -> X^2 + 2X * Y + Y^2 + 3X - 5Y + 2, solve([x^2 + 2x * y + y^2 + 3x - 5y + 2 ~ 0], [x, y]; assume = Z2))
    @test agrees((X, Y) -> 4X^2 + 12X * Y + 9Y^2 + X - 2, solve([4x^2 + 12x * y + 9y^2 + x ~ 2], [x, y]; assume = Z2))
    @test solve([y^2 + x ~ 6], [x, y]; assume = Z2) == [Dict(x => 6 - y^2, y => y)]   # x of degree 1
    # a square discriminant: (Y - sX)(Y + sX) = K through the divisors
    @test length(solve([x^2 - y^2 ~ 15], [x, y]; assume = Z2)) == 8
    @test agrees((X, Y) -> 6X^2 + 5X * Y - 4Y^2 + 3X + 7Y - 20, solve([6x^2 + 5x * y - 4y^2 + 3x + 7y ~ 20], [x, y]; assume = Z2))
    # Pell-type: families through the powers of the fundamental unit
    pell = solve([x^2 - 2y^2 ~ 1], [x, y]; assume = Z2)
    @test agrees((X, Y) -> X^2 - 2Y^2 - 1, pell; box = 200)
    @test (big(577), big(408)) in points(pell, -6:6)
    @test agrees((X, Y) -> X^2 - 2Y^2 + 1, solve([x^2 - 2y^2 ~ -1], [x, y]; assume = Z2); box = 200)
    @test agrees((X, Y) -> X^2 - 13Y^2 - 27, solve([x^2 - 13y^2 ~ 27], [x, y]; assume = Z2); box = 200)
    # a x² + c y² = k through the unit of -ac, not of D = -4ac (its square here): x² - 3y² = 1
    # is ±(2 + √3)ⁿ, two families, not four in (7 + 4√3)ⁿ; each family starts at its least member
    pell3 = solve([x^2 - 3y^2 ~ 1], [x, y]; assume = Z2)
    @test length(pell3) == 2
    @test agrees((X, Y) -> X^2 - 3Y^2 - 1, pell3; box = 200)
    @test pell3[1][x] == (2 + sqrt(Sym(3)))^C1 / 2 + (2 - sqrt(Sym(3)))^C1 / 2
    @test isempty(solve([x^2 - 3y^2 ~ -1], [x, y]; assume = Z2))
    @test agrees((X, Y) -> 3X^2 - 2Y^2 - 1, solve([3x^2 - 2y^2 ~ 1], [x, y]; assume = Z2); box = 200)   # |c| < |a|
    @test agrees((X, Y) -> 6X^2 - 10Y^2 - 14, solve([6x^2 - 10y^2 ~ 14], [x, y]; assume = Z2); box = 200)
    @test agrees((X, Y) -> 5X^2 - 7X * Y + Y^2 + 3X - 2Y - 11, solve([5x^2 - 7x * y + y^2 + 3x - 2y ~ 11], [x, y]; assume = Z2); box = 100)
    # x² - 61y² = -1: the least solution is (29718, 3805), its unit 1766319049 + 226153980√61
    @test (big(29718), big(3805)) in points(solve([x^2 - 61y^2 ~ -1], [x, y]; assume = Z2), 0:0)
    # none: x² ≡ 2 (mod 3) has no solution
    @test isempty(solve([x^2 - 3y^2 ~ 2], [x, y]; assume = Z2))
    # factored first: each factor's solutions (here two lines)
    @test length(solve([x^2 - y^2 - 4x + 4y ~ 0], [x, y]; assume = Z2)) == 2
    @test isempty(solve([x^2 ~ 2], [x, y]; assume = Z2))
    # a polynomial family with integer coefficients is integer solutions
    # (another unknown left free when the solver's choice gives x = -√(z - 1))
    @test solve([y ~ x^2, z ~ y + 1], [x, y, z]; assume = (Z2..., z ∈ ℤ)) == [Dict(x => x, y => x^2, z => x^2 + 1)]
    @test_throws ArgumentError solve([y ~ x^2 / 2, z ~ y], [x, y, z]; assume = (Z2..., z ∈ ℤ))   # x even
    # an unknown of degree 1: the others free (coefficient ±1) or in residue classes
    @syms w
    Z3 = (Z2..., z ∈ ℤ)
    @test solve([z ~ x^2 + y^2], [x, y, z]; assume = Z3) == [Dict(x => x, y => y, z => x^2 + y^2)]
    @test length(solve([3z ~ x^2 + y^2 + 1], [x, y, z]; assume = Z3)) == 4    # x, y ≢ 0 (mod 3)
    @test isempty(solve([3z ~ x^2 + 1], [x, z]; assume = (x ∈ ℤ, z ∈ ℤ)))      # x² ≢ 2 (mod 3)
    # sums of squares and other sums of even powers: finitely many, by a search
    @test length(solve([x^2 + y^2 + z^2 ~ 50], [x, y, z]; assume = Z3)) == 84
    @test length(solve([x^2 + y^2 + z^2 + w^2 ~ 30], [x, y, z, w]; assume = (Z3..., w ∈ ℤ))) == 576   # Jacobi: 8·σ(30)
    @test Set((s[x], s[y]) for s in solve([x^4 + y^4 ~ 97], [x, y]; assume = Z2)) ==
          Set(Sym.(p) for p in [(2, 3), (3, 2), (-2, 3), (3, -2), (2, -3), (-3, 2), (-2, -3), (-3, -2)])
    @test isempty(solve([x^2 + y^2 + z^2 ~ 7], [x, y, z]; assume = Z3))     # 7 = 8k + 7
    # Pythagorean triples: (k(m² - n²), 2kmn, k(m² + n²)) and that with x, y swapped
    pyth = solve([x^2 + y^2 ~ z^2], [x, y, z]; assume = Z3)
    @test length(pyth) == 2
    @test all(s -> iszero(expand(s[x]^2 + s[y]^2 - s[z]^2)), pyth)
    trip = Set(Tuple(Int(subs(s[u], Sym(:C1) => m, Sym(:C2) => n, Sym(:C3) => k)) for u in (x, y, z))
               for s in pyth, m in -6:6, n in -6:6, k in -12:12)
    @test (20, 21, 29) in trip
    @test (-21, 20, -29) in trip
    # facts that bound the unknowns: the points of the family; the facts filter points too
    pos(vs...) = (Z2..., (v ≫ 0 for v in vs)...)
    pts(r, vs) = sort([Tuple(Int(s[v]) for v in vs) for s in r])
    @test pts(solve([x + y ~ 10], [x, y]; assume = pos(x, y)), [x, y]) == [(k, 10 - k) for k in 1:9]
    @test pts(solve([3x + 5y ~ 100], [x, y]; assume = pos(x, y)), [x, y]) == [(5k, 20 - 3k) for k in 1:6]
    @test isempty(solve([3x + 5y ~ 7], [x, y]; assume = pos(x, y)))
    # one-sided: a ray, which solve does not write (SymJ.solveset does)
    @test_throws "SymJ.solveset" solve([x + y ~ 10], [x, y]; assume = pos(x))
    @test pts(solve([x^2 + y^2 ~ 25], [x, y]; assume = pos(x, y)), [x, y]) == [(3, 4), (4, 3)]
    @test pts(solve([x * y ~ 6], [x, y]; assume = pos(x)), [x, y]) == [(1, 6), (2, 3), (3, 2), (6, 1)]
    @test pts(solve([y^2 + x ~ 6], [x, y]; assume = pos(x)), [x, y]) == [(2, -2), (2, 2), (5, -1), (5, 1), (6, 0)]
    @test pts(solve([x + y + z ~ 10], [x, y, z]; assume = (pos(x, y)..., z ∈ ℤ, z ≫ 0)), [x, y, z]) ==
          sort([(a, b, 10 - a - b) for a in 1:8 for b in 1:(9 - a)])
    @test pts(solve([x + y ~ 10], [x, y]; assume = (pos(x, y)..., x ≦ 3)), [x, y]) == [(1, 9), (2, 8), (3, 7)]
    # solveset over ℤ: tuples, families over n, m, …, rays and inequalities from the facts
    ss = SymJ.solveset
    n, m = Sym(:n), Sym(:m)
    S = ss([x + y ~ 10], [x, y]; assume = (x ≫ 0,))
    @test isempty(S.points)
    @test only(S.families).exprs == [10 - n, n]
    @test only(S.families).conds == [n ≦ 9]
    @test (7, 3) in S
    @test !((-2, 12) in S)
    @test string(S) == "{(-n + 10, n) | n ∈ ℤ, n <= 9}"
    @test collect(ss([x + y ~ 10], [x, y]; assume = (x ≫ 0, y ≫ 0))) == [(Sym(k), Sym(10 - k)) for k in 1:9]
    @test isempty(only(ss([x + y ~ 10], [x, y]).families).conds)
    @test only(ss([3x + 5y ~ 100], [x, y]; assume = (x ≫ 0,)).families).conds == [n ≦ 5]
    @test length(ss([y^2 + x ~ 6], [x, y]; assume = (x ≪ 0,)).families) == 2           # |y| ≥ 3
    @test only(ss([x + y - z ~ 0], [x, y, z]; assume = (x ≫ 0, y ≫ 0)).families).conds == [m - n ≧ 1, n ≧ 1]
    @test collect(ss(x^2 ~ 4, x; domain = ℤ)) == [-2, 2]
    # facts made by broadcasting: sets are one value (xs .∈ ℤ), assume flattens vcat and tuples
    xs = [x, y]
    @test (xs .∈ ℤ) == [x ∈ ℤ, y ∈ ℤ]
    @test length(solve([x + y ~ 10], xs; assume = vcat(xs .∈ ℤ, xs .≫ 0))) == 9
    @test length(solve([x + y ~ 10], xs; assume = (xs .∈ ℤ, xs .≫ 0))) == 9
    @test length(collect(ss([x + y ~ 10], xs; assume = xs .≫ 0))) == 9
    @test ([(1, 9), (0, 10)] .∈ ss([x + y ~ 10], xs; assume = xs .≫ 0)) == [true, false]
    @test ([1, 5] .∈ solve(x^2 ≦ 4, x)) == [true, false]
    # Pell: x² - 2y² = 1 with x, y > 0 is (3 + 2√2)ⁿ for n ≥ 1; the - family has none
    P = ss([x^2 - 2y^2 ~ 1], [x, y]; assume = (x ≫ 0, y ≫ 0))
    @test isempty(P.points)
    @test only(P.families).conds == [n ≧ 1]
    @test [round(Int, N(subs(e, n => 3))) for e in only(P.families).exprs] == [99, 70]
    @test length(ss([x^2 - 2y^2 ~ 1], [x, y]; assume = (x ≫ 0,)).families) == 1        # every n
    @test length(collect(ss([x^2 - 2y^2 ~ 1], [x, y]; assume = (y ≧ 0, y ≦ 100)))) == 8  # bounded: points
    @test_throws "SymJ.solveset" solve([x^2 - 2y^2 ~ 1], [x, y]; assume = (Z2..., x ≫ 0, y ≫ 0))
    # other nonlinear equations in integer unknowns: an error, not the real solutions
    @test_throws ArgumentError solve([x^3 + y^3 ~ 9], [x, y]; assume = Z2)
    @test_throws ArgumentError solve([x^2 + y^2 ~ 25, x + y ~ z], [x, y, z]; assume = (Z2..., z ∈ ℤ))
end

@testset "errors with a reason" begin
    @syms x a
    caught(f) = try f(); nothing catch err; err end
    every = caught(() -> solve(x / x ~ 1, x))
    # an ArgumentError as any other, its text a string
    @test every isa ArgumentError
    @test SymJ._reason(every) === :identity
    @test startswith(sprint(showerror, every), "ArgumentError: solve: every value of x satisfies")
    @test String(every.msg) == every.msg
    # the points left out are in the text, the reason is the same
    but = caught(() -> solve(x / (x - 1) - 1 / (x - 1) ~ 1, x))
    @test SymJ._reason(but) === :identity
    @test occursin("except x = 1", but.msg)
    @test SymJ._reason(caught(() -> SymJ._solve_eq(1.5x ≫ 1, x))) === :inexact
    @test SymJ._reason(ArgumentError("solve: every value")) === nothing
    @test SymJ._reason(DivideError()) === nothing
    # an identity in one case is not the equation's: quoted, without its reason; floats are
    wrapped(e) = caught(() -> SymJ._alternatives(_ -> throw(e), (a, [1, 2])))
    @test occursin("every value", wrapped(every).msg)
    @test SymJ._reason(wrapped(every)) === nothing
    @test SymJ._reason(wrapped(SymJ._error_for(:inexact, "floats"))) === :inexact
    # the others
    @test SymJ._reason(caught(() -> SymJ._solve_eq(x + sin(x) ~ 1, x))) === :mixed
    @test SymJ._reason(caught(() -> SymJ._solve_polynomial_system([sin(x) + a ~ 1, x * a ~ 1], [x, a]))) === :not_polynomial
    @test SymJ._reason(caught(() -> SymJ._dio_check_families([Dict(x => sqrt(25 - a^2), a => a)], [x, a],
                                                             SymJ.Assumptions(x ∈ ℤ, a ∈ ℤ)))) === :integer_family
    # an infinite limit in a complex direction, by GruntzLimit's kind
    @test SymJ._reason(caught(() -> SymJ._onesided(log(-x) / x, x, Sym(0), :+, SymJ.Assumptions()))) === :complex_infinity
    # no code reads the words of an error
    src = joinpath(dirname(@__DIR__), "src")
    words = [l for (dir, _, fs) in walkdir(src) for f in fs if endswith(f, ".jl") for l in eachline(joinpath(dir, f))
             if occursin(r"(occursin|startswith|contains)\(.*(\.msg|showerror)|\.msg\s*==", l)]
    @test isempty(words)
end
