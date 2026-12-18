# integrate with SymJ's own rules (no integrator registered: SymJIntegrate's and SymJOSR's
# tests cover theirs). Polynomials and exp, sin, cos, sinh, cosh and powers of a linear
# argument; definite integrals from them (definite.jl), over ℝ and by pieces.
@testset "integrate: SymJ's own rules" begin
    @test SymJ._integrator().name === :symj
    @test integrate(x^2 + 3x, x) == x^3 / 3 + 3x^2 / 2
    @test integrate(exp(2x), x) == exp(2x) / 2
    @test integrate(cos(3x + 1), x) == sin(3x + 1) / 3
    @test integrate(1 / (2x + 1), x) == log(abs(2x + 1)) / 2           # over ℝ: log|u|
    @test integrate(1 / (2x + 1), x; domain = :complex) == log(2x + 1) / 2
    @test_throws ArgumentError integrate(1 / (1 + x^2), x)             # no rule
    @test_throws ArgumentError integrate(x^2, x; domain = :nowhere)

    # ∫ g |u|^p as (|u|/u) ∫ g u^p, an antiderivative between the points where u changes sign
    # (∫ √(a csc²x) dx, whose points the pieces' route does not find)
    let a = Sym(:a), m = Sym(:m), got = Ref{Any}(nothing)
        stub(f) = (got[] = f; Sym(:F))
        loc(e) = (got[] = nothing; SymJ._integrate_local_signs(e, x, stub))
        @test loc(sqrt(a) * abs(csc(x))) == abs(csc(x)) / csc(x) * Sym(:F) && got[] == sqrt(a) * csc(x)
        @test loc(abs(x)^3 * x^m) == abs(x) / x * Sym(:F) && isequal(got[], x^3 * x^m)
        @test loc(abs(csc(x))^-5) == abs(csc(x)) / csc(x) * Sym(:F) && got[] == csc(x)^-5
        @test loc(abs(x)^Sym(4 // 3)) === nothing && loc(x^2) === nothing && loc(abs(x) + 1) === nothing
        @test SymJ._integrate_local_signs(abs(x), x, f -> throw(ArgumentError("no"))) === nothing
        # taken only without a jump where the integrand is finite
        @test SymJ._no_jumps(-sqrt(a) * abs(csc(x)) * atanh(cos(x)) / csc(x), sqrt(a) * abs(csc(x)), x)
        @test SymJ._no_jumps(-log(cos(a * x)) * abs(tan(a * x)) / (a * tan(a * x)), abs(tan(a * x)), x)
        @test !SymJ._no_jumps((sin(x) - x * cos(x)) * abs(sin(x)) / sin(x), x * abs(sin(x)), x)
        @test SymJ._abs_by_sin_cos(x * abs(csc(x))^-7, x) == x * abs(sin(x))^7
        @test SymJ._fractional_abs(a * abs(coth(x))^Sym(4 // 3), x) && SymJ._fractional_abs(1 + 1 / sqrt(abs(tan(x))), x)
        @test !SymJ._fractional_abs(sqrt(a) * x^Sym(1 // 3) * abs(coth(x))^3, x)
        @test SymJ._symbolic_power(x^m * abs(x), x) && !SymJ._symbolic_power(x^2 * a^m * Sym(2)^x, x)
    end

    # definite: limits at ±∞, pieces, a parameter decided by assumptions
    @test integrate(x^2, (x, 0, 1)) == Sym(1) // 3
    @test integrate(exp(-2x), (x, 0, Inf)) == Sym(1) // 2
    @test integrate(abs(x - 1), (x, 0, 2)) == 1
    @test integrate(cos(3x), (x, 0, PI / 6)) == Sym(1) // 3
    @syms a
    @test integrate(exp(-a * x), (x, 0, Inf); assume = (a ≫ 0,)) == 1 / a
    @test integrate(x * y, (x, 0, 1), (y, 0, 2)) == 1                  # iterated
    @test_throws ArgumentError integrate(1 / x, (x, 1, 2); domain = :complex)

    # log|u| where the integrand is real, u = log(x) or 1 - √x not being real for x < 0
    la(F, f) = SymJ._log_abs(F, x, SymJ.Assumptions(), f)
    @test la(log(log(x)), 1 / (x * log(x))) == log(abs(log(x)))
    @test la(log(log(log(x))), 1 / (x * log(x) * log(log(x)))) == log(abs(log(log(x))))
    @test la(log(log(x)^2 - 1) / 2, log(x) / (x * (log(x)^2 - 1))) == log(abs(log(x)^2 - 1)) / 2
    @test la(-log(1 - log(x)), 1 / (x * (1 - log(x)))) == -log(abs(1 - log(x)))
    @test la(-2log(1 - sqrt(x)), 1 / (sqrt(x) * (1 - sqrt(x)))) == -2log(abs(1 - sqrt(x)))
    @test la(2log(1 + sqrt(x)), 1 / (sqrt(x) * (1 + sqrt(x)))) == 2log(1 + sqrt(x))     # positive
    @test la(log(x), 1 / x + log(x)) == log(abs(x))                                     # as before
    @test la(log(log(x)), SymJ.piecewise(x ≫ 1 => 1 / (x * log(x)), true => 0)) == log(log(x))

    # an inverse function that is not real on part of the interval: an error, not a value on
    # one side of its cut
    let chk(f, a, b) = SymJ._check_real_inverses(f, x, Sym(a), Sym(b)), a = Sym(:a)
        for (f, lo, hi) in ((asin(x), 0, 9), (acos(x), 2, 3), (x * acos(1 / x), Sym(1) / 10, 100), (asin(x), 0, Sym(101) / 100),
                            (acosh(x), 0, 2), (atanh(x), 2, 3), (asin(x) / (1 + x^2), 0, Inf), (abs(asin(x)), 0, 2))
            @test_throws ArgumentError chk(f, lo, hi)
            @test_throws ArgumentError integrate(f, (x, lo, hi))
        end
        for (f, lo, hi) in ((asin(x), -1, 1), (acosh(x), 1, 2), (atanh(x), 0, 1), (acoth(x), 2, 3), (asec(x), 1, Inf),
                            (atan(x), -9, 9), (asin(x), 0, a), (asin(a * x), 0, 9), (log(x), -1, 0), (sqrt(x), -1, 1))
            @test chk(f, lo, hi) === nothing
        end
    end

    # definite, √(u²) and |csc u|, |tan u| and the like split where sin and cos change sign
    # (√(tan²x) over (2, 3) had the wrong sign, its pieces changing at 0 alone; √(csc²x) and
    # 1/√(sec²x) were errors, |coth x| over (1, 2) divided by zero)
    let A = SymJ.Assumptions()
        @test SymJ._abs_forms(sqrt(tan(x)^2), x, A) == abs(sin(x)) / abs(cos(x))
        @test SymJ._abs_forms(sqrt(Sym(:a) * csc(x)^2), x, A) == sqrt(Sym(:a)) / abs(sin(x))
        @test SymJ._abs_forms(abs(coth(x)), x, A) == cosh(x) / abs(sinh(x))
        @test SymJ._abs_forms(abs(x - 1) * sqrt(x), x, A) == abs(x - 1) * sqrt(x)        # as it was
        @test SymJ._abs_forms(x^2 + 1, x, A) == x^2 + 1
    end
    @test integrate(1 / sqrt(sec(x)^2), (x, 0, 7)) == sin(Sym(7)) + 4
    @test integrate(sqrt(cos(x)^2), (x, 0, 7)) == integrate(abs(cos(x)), (x, 0, 7))

    # integrate(ex): the unevaluated integrals in ex
    @test integrate(SymJ.Integral(x^3, (x, 0, 2))) == 4

    # an integrator registered: integrate uses it (the highest priority), its keywords too
    seen = Ref{Any}(nothing)
    I = SymJ.Integrator(; name = :test_integrator, priority = 5,
        antiderivative = (f, x; kw...) -> (seen[] = values(kw); SymJ._integrate_rules(f, x)),
        enter = (run, kw) -> run(Base.structdiff(kw, NamedTuple{(:flag,)})))
    try
        SymJ.register_integrator!(I)
        @test SymJ._integrator().name === :test_integrator
        @test integrate(x, x; flag = true) == x^2 / 2
        @test !haskey(seen[], :flag) && seen[].domain === :real
    finally
        filter!(J -> J.name !== :test_integrator, SymJ._INTEGRATORS)
    end
    @test SymJ._integrator().name === :symj
end
