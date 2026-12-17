# SpecialFunctions, HypergeometricFunctions and PolyLog (dependencies). The tests of
# integration are in SymJIntegrate.
import SpecialFunctions as SF
import HypergeometricFunctions as HF
import PolyLog as PL
import RecipesBase

@testset "extensions" begin
    @syms x n a b c
    PI = SymJ.PI

    # ambiguities introduced by the methods SymJ adds to a package's functions (in a
    # submodule for each)
    for (pkg, E) in ((SF, SymJ.SpecialFunctionsSupport), (HF, SymJ.HypergeometricSupport), (PL, SymJ.PolyLogSupport))
        @test E isa Module
        amb = filter(p -> p[1].module === E || p[2].module === E, Test.detect_ambiguities(pkg, E))
        @test isempty(amb)
    end

    # central difference of f at v
    fd(f, v; h = 1e-6) = (f(v + h) - f(v - h)) / (2h)

    @testset "SpecialFunctions" begin
        # spherical Bessel derivatives: f_ν' = f_{ν-1} - (ν + 1)/x f_ν (SymPy #26958)
        @test diff(SF.sphericalbesselj(2, x), x) == SF.sphericalbesselj(1, x) - 3SF.sphericalbesselj(2, x) / x
        @test lambdify(diff(SF.sphericalbessely(2, x), x), x)(1.3) ≈ (SF.sphericalbessely(2, 1.3 + 1e-6) - SF.sphericalbessely(2, 1.3 - 1e-6)) / 2e-6 rtol = 1e-6
        # (function, arguments before x, point): symbolic value at the point == the package's
        cases = [(SF.gamma, (), 0.4), (SF.gamma, (1.5,), 0.4), (SF.loggamma, (), 0.4), (SF.digamma, (), 0.4),
                 (SF.trigamma, (), 0.4), (SF.invdigamma, (), 0.4), (SF.polygamma, (1,), 0.4), (SF.beta, (1.5,), 0.4),
                 (SF.logbeta, (1.5,), 0.4), (SF.logfactorial, (), 3), (SF.zeta, (), 2.5), (SF.zeta, (2.5,), 0.4),
                 (SF.eta, (), 2.5), (SF.erf, (), 0.4), (SF.erf, (0.1,), 0.4), (SF.erfc, (), 0.4), (SF.erfcx, (), 0.4),
                 (SF.erfi, (), 0.4), (SF.erfinv, (), 0.4), (SF.erfcinv, (), 0.4), (SF.dawson, (), 0.4),
                 (SF.logerf, (0.1,), 0.4), (SF.logerfc, (), 0.4), (SF.logerfcx, (), 0.4), (SF.faddeeva, (), 0.4),
                 (SF.expint, (), 0.4), (SF.expint, (2,), 0.4), (SF.expintx, (), 0.4), (SF.expinti, (), 0.4),
                 (SF.sinint, (), 0.4), (SF.cosint, (), 0.4), (SF.airyai, (), 0.4), (SF.airyaiprime, (), 0.4),
                 (SF.airybi, (), 0.4), (SF.airybiprime, (), 0.4), (SF.airyaix, (), 0.4), (SF.airyaiprimex, (), 0.4),
                 (SF.airybix, (), 0.4), (SF.airybiprimex, (), 0.4), (SF.besselj, (1.5,), 0.4), (SF.bessely, (1.5,), 0.4),
                 (SF.besseli, (1.5,), 0.4), (SF.besselk, (1.5,), 0.4), (SF.besseljx, (1.5,), 0.4),
                 (SF.besselyx, (1.5,), 0.4), (SF.besselix, (1.5,), 0.4), (SF.besselkx, (1.5,), 0.4),
                 (SF.besselj0, (), 0.4), (SF.besselj1, (), 0.4), (SF.bessely0, (), 0.4), (SF.bessely1, (), 0.4),
                 (SF.besselh, (1.5, 1), 0.4), (SF.besselhx, (1.5, 2), 0.4), (SF.hankelh1, (1.5,), 0.4),
                 (SF.hankelh2, (1.5,), 0.4), (SF.hankelh1x, (1.5,), 0.4), (SF.hankelh2x, (1.5,), 0.4),
                 (SF.sphericalbesselj, (1,), 0.4), (SF.sphericalbessely, (1,), 0.4), (SF.jinc, (), 0.4),
                 (SF.ellipk, (), 0.4), (SF.ellipe, (), 0.4)]
        for (f, pre, v) in cases
            ex = f(pre..., x)
            @test kind(ex) == FN
            @test ex(v) ≈ f(pre..., v)                     # calling the expression
            @test lambdify(ex)(v) ≈ f(pre..., v)           # compiled
            v isa AbstractFloat && @test N(f(pre..., Sym(v))) ≈ f(pre..., v) || isnan(f(pre..., v))
        end
        @test SF.sinint(Sym(2.0)) == Sym(SF.sinint(2.0))  # a float argument evaluates
        @test string(SF.besselj(n, x)) == "besselj(n, x)"

        # derivatives against central differences
        for (f, pre, v) in [(SF.gamma, (), 1.3), (SF.gamma, (1.5,), 0.7), (SF.loggamma, (), 1.3), (SF.digamma, (), 1.3),
                            (SF.trigamma, (), 1.3), (SF.invdigamma, (), 0.4), (SF.polygamma, (1,), 1.3),
                            (SF.beta, (1.5,), 0.7), (SF.logbeta, (1.5,), 0.7), (SF.zeta, (2.5,), 0.7),
                            (SF.erf, (), 0.4), (SF.erf, (0.1,), 0.4), (SF.erfc, (), 0.4), (SF.erfcx, (), 0.4),
                            (SF.erfi, (), 0.4), (SF.erfinv, (), 0.4), (SF.erfcinv, (), 0.4), (SF.dawson, (), 0.4),
                            (SF.logerf, (0.1,), 0.4), (SF.logerfc, (), 0.4), (SF.logerfcx, (), 0.4),
                            (SF.expint, (), 0.4), (SF.expint, (2,), 0.4), (SF.expinti, (), 0.4), (SF.sinint, (), 0.4),
                            (SF.cosint, (), 0.4), (SF.airyai, (), 0.4), (SF.airyaiprime, (), 0.4), (SF.airybi, (), 0.4),
                            (SF.airybiprime, (), 0.4), (SF.besselj, (1.5,), 0.4), (SF.bessely, (1.5,), 0.4),
                            (SF.besseli, (1.5,), 0.4), (SF.besselk, (1.5,), 0.4), (SF.hankelh1, (1.5,), 0.4),
                            (SF.besselj0, (), 0.4), (SF.besselj1, (), 0.4), (SF.bessely0, (), 0.4),
                            (SF.bessely1, (), 0.4), (SF.ellipk, (), 0.4), (SF.ellipe, (), 0.4)]
            d = diff(f(pre..., x), x)
            @test d(v) ≈ fd(t -> f(pre..., t), v) rtol = 1e-6
        end
        @test diff(SF.besselj(n, x), x) == (SF.besselj(n - 1, x) - SF.besselj(n + 1, x)) / 2
        @test kind(diff(SF.besselj(n, x), n)) == FN       # no closed form in the order: unevaluated
        @test diff(SF.sinint(x), x) == sin(x) / x

        # exact values and symmetry
        @test SF.gamma(Sym(5)) == 24 && SF.gamma(Sym(1 // 2)) == sqrt(PI) && SF.gamma(Sym(7 // 2)) == 15sqrt(PI) / 8
        # (a pole: an error, as tan(π/2) is; SymPy #23156)
        @test_throws SymJ.DivisionByZero SF.gamma(Sym(-1))
        @test kind(SF.gamma(x)) == FN
        @test SF.zeta(Sym(2)) == PI^2 / 6 && SF.zeta(Sym(0)) == Sym(-1 // 2)
        @test SF.beta(Sym(2), Sym(3)) == Sym(1 // 12)
        @test SF.erf(Sym(0)) == 0 && SF.erfc(Sym(0)) == 1 && SF.erf(-x) == -SF.erf(x) && SF.erfi(-x) == -SF.erfi(x)
        @test SF.sinint(Sym(0)) == 0 && SF.sinint(-x) == -SF.sinint(x)
        @test SF.besselj(0, Sym(0)) == 1 && SF.besselj(2, Sym(0)) == 0 && SF.besselj0(Sym(0)) == 1
        @test SF.ellipk(Sym(0)) == PI / 2 && SF.ellipe(Sym(0)) == PI / 2

        # rewriting through gamma and factorials
        @test SymJ.rewrite(factorial(n) + SF.beta(a, b), SF.gamma) == SF.gamma(n + 1) + SF.gamma(a) * SF.gamma(b) / SF.gamma(a + b)
        @test SymJ.rewrite(SF.gamma(x) + SF.beta(a, b), factorial) == factorial(x - 1) + factorial(a - 1) * factorial(b - 1) / factorial(a + b - 1)

        # gamma simplification: integer shifts, reflection, duplication
        GS = SymJ.simplify_gamma
        @test GS(SF.gamma(x + 1) / SF.gamma(x)) == x && GS(SF.gamma(x) / SF.gamma(x - 2)) == (x - 1) * (x - 2)
        @test GS(SF.gamma(x + 2) / (x * SF.gamma(x))) == x + 1
        @test GS(SF.gamma(x) * SF.gamma(1 - x)) == PI / sin(PI * x) && GS(SF.gamma(x + 1) * SF.gamma(1 - x)) == PI * x / sin(PI * x)
        @test GS(SF.gamma(x + Sym(1 // 2)) * SF.gamma(Sym(1 // 2) - x)) == PI / cos(PI * x)
        @test GS(SF.gamma(x) * SF.gamma(x + Sym(1 // 2))) == 2^(1 - 2x) * sqrt(PI) * SF.gamma(2x)
        @test GS(SF.gamma(x) + SF.gamma(1 - x)) == SF.gamma(x) + SF.gamma(1 - x)          # not a product
    end

    @testset "HypergeometricFunctions" begin
        @test HF._₂F₁(a, b, c, Sym(0)) == 1 && kind(HF._₂F₁(a, b, c, x)) == FN
        @test HF.pFq((a, b), (c,), x) == HF._₂F₁(a, b, c, x) && HF.pFq((a,), (b,), x) == HF._₁F₁(a, b, x)
        @test HF.pFq((a, b, c), (n, 2), x) == HF._₃F₂(a, b, c, n, 2, x)
        for (f, ps, v) in ((HF._₁F₁, (0.5, 1.5), 0.3), (HF._₂F₁, (0.5, 1, 1.5), 0.3), (HF._₃F₂, (0.5, 1, 1.5, 2, 2.5), 0.3))
            @test f(ps..., x)(v) ≈ f(ps..., v)
            @test diff(f(ps..., x), x)(v) ≈ fd(t -> f(ps..., t), v) rtol = 1e-6
        end
        @test kind(diff(HF._₂F₁(a, b, c, x), a)) == FN
        @test HF._₂F₁(a, b, c, x)(a => 0.5, b => 1, c => 1.5)(0.3) ≈ HF._₂F₁(0.5, 1, 1.5, 0.3)
        # exact arguments with c - a - b (or b - a) an integer, near z = 1 or ∞: at BigFloat
        # HypergeometricFunctions lost every digit (1.4228 for 1.3773)
        for (ps, z) in (((1, 1 // 3, 4 // 3), 3 // 4), ((1 // 3, 2 // 3, 2), 9 // 10), ((1 // 2, 1 // 3, 5 // 6), 3 // 4),
                        ((2, 1 // 3, 7 // 3), 19 // 20), ((1 // 3, 4 // 3, 5 // 2), -5))
            @test N(HF._₂F₁(Sym.(ps)..., Sym(z))) ≈ HF._₂F₁(Float64.(ps)..., Float64(z)) rtol = 1e-12
        end
        # on the cut z > 1, the value from below: ₂F₁(1, 1; 2; z) = -log(1 - z)/z, and
        # z^a ₂F₁(a, b; a + 1; z)/a is an antiderivative of z^(a - 1) (1 - z)^(-b)
        @test N(HF._₂F₁(1, 1, 2, Sym(2))) ≈ -im * pi / 2
        @test N(HF._₂F₁(1, 1, 2, Sym(6 // 5))) ≈ -log(complex(-0.2)) / 1.2
        let u = HF._₂F₁(Sym(7 // 10), Sym(1 // 5), Sym(17 // 10), x) * x^Sym(7 // 10) / Sym(7 // 10)
            for v in (1.1, 1.2, 1.35, 1.8, 2.6, 5.0)
                val(e, t) = SymJ._evalc(subs(e, x => Sym(t)))
                f = v^-0.3 * complex(1 - v)^-0.2
                @test (val(u, v + 1e-5) - val(u, v - 1e-5)) / 2e-5 ≈ f rtol = 1e-6
                @test val(diff(u, x), v) ≈ f
            end
        end
        let H = SymJ.HypergeometricSupport._hyp2f1      # (the series agrees at 256 bits)
            v = setprecision(() -> H(1, big(1) / 3, big(4) / 3, big(3) / 4), BigFloat, 256)
            @test abs(v - sum(big(3 // 4)^n / (3n + 1) for n in 0:700)) < big(10.0)^-70
        end
        # near 1 with b - a an integer, c - a - b not one: the series took 13 s at 0.99999
        let H = SymJ.HypergeometricSupport._hyp2f1, S = SymJ.HypergeometricSupport._hyp2f1_series
            @test (@elapsed @test N(HF._₂F₁(Sym(1 // 3), Sym(4 // 3), Sym(7 // 3), Sym(99999 // 100000))) ≈
                HF._₂F₁(1 / 3, 4 / 3, 7 / 3, 0.99999) rtol = 1e-12) < 5
            setprecision(BigFloat, 256) do
                q(r) = big(numerator(r)) / denominator(r)
                # (the last two: c - b, c - a an integer ≤ 0, where HypergeometricFunctions threw)
                for (a, b, c) in ((1 // 3, 4 // 3, 7 // 3), (-7 // 10, 3 // 10, 13 // 10), (1 // 2, 1 // 2, 5 // 3), (1 // 3, 7 // 3, 11 // 5),
                                  (7 // 3, 16 // 3, 4 // 3), (23 // 3, 29 // 3, 5 // 3)),
                        z in (99 // 100, 9 // 10, 3 // 5)
                    v = setprecision(() -> S(q(a), q(b), q(c), q(z)), BigFloat, 400)
                    @test abs(H(q(a), q(b), q(c), q(z)) - v) < big(10.0)^-70 * abs(v)
                end
            end
            # c - a - b an integer: still the series, under SymJ's time limit
            u = HF._₂F₁(Sym(1 // 3), Sym(4 // 3), Sym(5 // 3), Sym(999999 // 1000000))
            @test (@elapsed @test_throws SymJ.TimeLimitExceeded SymJ.with_time_limit(() -> N(u), 0.5)) < 10
        end
    end

    @testset "PolyLog" begin
        @test PL.li2(Sym(1)) == PI^2 / 6 && PL.li2(Sym(-1)) == -PI^2 / 12 && PL.li3(Sym(0)) == 0
        @test PL.li(n, Sym(0)) == 0 && kind(PL.li(n, x)) == FN
        for f in (PL.li0, PL.li1, PL.li2, PL.li3, PL.li4, PL.li5, PL.li6, PL.reli1, PL.reli2, PL.reli3, PL.reli4)
            @test f(x)(0.3) ≈ f(0.3)
            @test diff(f(x), x)(0.3) ≈ fd(f, 0.3) rtol = 1e-6
        end
        @test PL.li(3, x)(0.3) ≈ PL.li(3, 0.3) && PL.reli(3, x)(0.3) ≈ PL.reli(3, 0.3)
        @test diff(PL.li(n, x), x) == PL.li(n - 1, x) / x
        @test diff(PL.li3(x), x) == PL.li2(x) / x
        # series at 0, and at the branch point z = 1 (not a Taylor series; SymPy #25159)
        @test Sym(series(PL.li2(x), x, 0, 4)) == x + x^2 / 4 + x^3 / 9
        @test Sym(series(PL.li(Sym(3) / 2, exp(-x)), x, 0, 2)) == SF.zeta(Sym(3) / 2) - 2sqrt(PI) * sqrt(x) - SF.zeta(Sym(1) / 2) * x
        @test Sym(series(PL.li1(1 - x), x, 0, 3)) == -log(x)
        @test Sym(series(PL.li(Sym(-1), exp(-x)), x, 0, 3)) == x^-2 - Sym(1) / 12 + x^2 / 240
        @test N(subs(Sym(series(PL.li(Sym(3) / 2, exp(-x)), x, 0, 5)), x => Sym(1) / 10)) ≈ sum(exp(-0.1k) / k^1.5 for k in 1:2000)
        @test N(subs(Sym(series(PL.li3(exp(-x)), x, 0, 5)), x => Sym(1) / 10)) ≈ PL.li3(exp(-0.1))
        # a non-integer order numerically: the series near 0, the expansion near 1
        @test N(PL.li(Sym(1) // 2, Sym(1) // 3)) ≈ sum((1 / 3)^k / sqrt(k) for k in 1:100)
        @test N(PL.li(Sym(1) // 2, Sym(9) // 10)) ≈ sum(0.9^k / sqrt(k) for k in 1:3000)
        @test SF.zeta(Sym(-3)) == Sym(1) / 120
        @test SF.gamma(Sym(-3) / 2) == 4sqrt(PI) / 3
    end

    # plotting: an expression is handed to Plots as the function t -> ex(t)
    @testset "RecipesBase" begin
        rec(args...) = only(RecipesBase.apply_recipe(Dict{Symbol,Any}(), args...)).args
        r = rec(sin(x)^2, 0, 2)
        @test r[1](0.5) ≈ sin(0.5)^2
        @test r[2:3] == (0, 2)
        @test rec(x^3)[1](2) == 8
        @test rec(x^2, [1, 2])[2] == [1, 2]
        @test map(g -> g(2), rec([x, x^2], 0, 1)[1]) == [2, 4]
        r = rec(cos(x), sin(x), 0, 1)
        @test (r[1](0), r[2](0)) == (1, 0)
        @test r[3:4] == (0, 1)
    end
end
