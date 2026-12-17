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
