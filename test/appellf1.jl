# Appell's F1 (src/specialfunctions/appellf1.jl): the numeric code with the AppellF1 package's tests, in a
# module of their own (their helpers q, relerr), and F1 on expressions
module AppellF1Tests
using SymJ, Test
using SymJ: N

@testset "appellf1" begin
    @testset "building blocks" begin
        include(joinpath(@__DIR__, "appellf1", "parts.jl"))
    end
    @testset "numeric" begin
        include(joinpath(@__DIR__, "appellf1", "api.jl"))
    end
    @testset "near the cuts" begin
        # x, y real > 1 with a rounding-size imaginary part: the singular points of the ODE
        # along the ray are passed on the side away from them, not crawled past (this
        # never returned; SymJOSR, RUBI 6.2.3 #45)
        F1 = SymJ.appellf1
        p = (0.5, -0.3159478435305918, 0.5, 1.5)
        X, Y = 5.6607857350757715, 1.3783316930918934
        above = F1(p..., X + 1e-8im, Y + 1e-8im)
        below = F1(p..., X - 1e-8im, Y - 1e-8im)
        @test imag(above) < 0 < imag(below)
        @test F1(p..., X + 1.816005099338675e-16im, Y + 4.421749029865876e-17im) ≈ above rtol = 1e-7
        @test F1(p..., X - 1e-16im, Y - 4e-17im) ≈ below rtol = 1e-7
        # on the cut, signed zeros choose the side (IEEE, as Julia's sqrt(-1 ± 0.0im))
        @test F1(p..., complex(X, 0.0), complex(Y, 0.0)) ≈ above rtol = 1e-7
        @test F1(p..., complex(X, -0.0), complex(Y, -0.0)) ≈ below rtol = 1e-7
        @test F1(p..., X + 1e-3im, Y + 1e-3im) ≈ conj(F1(p..., X - 1e-3im, Y - 1e-3im))
        # SymJ's time limit reaches the continuation
        @test_throws SymJ.TimeLimitExceeded SymJ.with_time_limit(() -> F1(p..., complex(X, 0.0), complex(Y, 0.0)), 0)
    end
    @testset "on expressions" begin
        F1 = SymJ.appellf1
        @syms x y a
        e = F1(1, 2, 3, 4, x, y)
        @test e isa Sym
        @test string(e) == "appellf1(1, 2, 3, 4, x, y)"
        # reductions: 1 at x = y = 0, ₂F₁ when x = 0, y = 0 or x = y
        @test F1(a, 2, 3, 4, 0, 0) == 1
        @test F1(0, 2, 3, 4, x, y) == 1
        @test F1(1, 2, 3, 4, 0, y) == SymJ.apply_function(:_₂F₁, Sym[1, 3, 4, y])
        @test F1(1, 2, 3, 4, x, 0) == SymJ.apply_function(:_₂F₁, Sym[1, 2, 4, x])
        @test F1(1, 2, 3, 4, x, x) == SymJ.apply_function(:_₂F₁, Sym[1, 5, 4, x])
        # derivatives in x and y: a b1/c F1(a + 1; b1 + 1, b2; c + 1), and with b2
        @test diff(e, x) == F1(2, 3, 3, 5, x, y) / 2
        @test diff(e, y) == 3 * F1(2, 2, 4, 5, x, y) / 4
        h = 1e-6
        @test isapprox(N(subs(diff(e, x), x => 0.2, y => -0.3)),
                       (F1(1, 2, 3, 4, 0.2 + h, -0.3) - F1(1, 2, 3, 4, 0.2 - h, -0.3)) / 2h; rtol = 1e-8)
        # values: N, evalf, lambdify agree with the numeric function
        v = F1(1, 2, 3, 4, 0.2, -0.3)
        @test N(subs(e, x => 0.2, y => -0.3)) ≈ v
        @test lambdify(e, x, y)(0.2, -0.3) ≈ v
        w = SymJ.evalf(subs(e, x => Sym(1) // 5, y => -Sym(3) // 10), BigFloat, 200)
        @test w isa BigFloat
        @test abs(w - setprecision(() -> F1(big(1), 2, 3, 4, big(1) / 5, -big(3) / 10), BigFloat, 200)) < big(10)^-55
        # on the cuts x > 1, y > 1, the value from below: x^a F1(a; b1, b2; a + 1; p x, q x)/a
        # is an antiderivative of x^(a - 1) (1 - p x)^(-b1) (1 - q x)^(-b2)
        val(u, t) = SymJ._evalc(subs(u, x => Sym(t)))
        for (p, q) in ((1 // 2, 1), (1, 1 // 2), (1, 3 // 2), (-1, 1))
            A, b1, b2 = 7 // 4, 1 // 4, -1 // 2
            u = x^Sym(A) * F1(Sym(A), Sym(b1), Sym(b2), Sym(A + 1), p * x, q * x) / Sym(A)
            for t in (1.2, 1.7, 2.6)
                f = t^(A - 1) * complex(1 - p * t)^(-b1) * complex(1 - q * t)^(-b2)
                @test (val(u, t + 1e-5) - val(u, t - 1e-5)) / 2e-5 ≈ f rtol = 1e-6
                @test val(diff(u, x), t) ≈ f rtol = 1e-8
            end
        end
    end
end
end
