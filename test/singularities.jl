# SymJ.interval, solveset in an interval, SymJ.singularities
@testset "intervals, solveset in an interval, singularities" begin
    I = SymJ.interval
    sing(f; kw...) = SymJ.singularities(f, x; kw...)
    pts(S) = collect(S)

    @testset "interval" begin
        @test 0 in I(0, 1)
        @test !(0 in I(0, 1; left_open = true))
        @test !(1 in I(0, 1; right_open = true))
        @test 10^6 in I(0, Inf)
        @test -10^6 in I(-Inf, 0)
        @test I(0, Inf) == I(0, SymJ.oo)
        @test PI in I(3, 2PI)
        @test isempty(I(1, 1; left_open = true))
        @test pts(SymJ.solveset(x ~ 1, x; domain = I(1, 1))) == [1]
        @test_throws ArgumentError I(2, 1)
        @test_throws ArgumentError I(Inf, 1)
        @test_throws ArgumentError I(0, y)
        @test_throws ArgumentError I(0, IM)
    end

    @testset "solveset in an interval" begin
        @test pts(SymJ.solveset(sin(x) ~ 0, x; domain = I(0, 2PI))) == [0, PI, 2PI]
        @test pts(SymJ.solveset(sin(x) ~ 0, x; domain = I(0, 2PI; right_open = true))) == [0, PI]
        @test pts(SymJ.solveset(cos(x) ~ 0, x) ∩ I(0, 2PI)) == [PI / 2, 3PI / 2]
        @test pts(SymJ.solveset(2sin(x)^2 - 1 ~ 0, x; domain = I(0, PI))) == [PI / 4, 3PI / 4]
        @test pts(SymJ.solveset(x^2 - 2 ~ 0, x; domain = I(0, Inf))) == [sqrt(Sym(2))]
        @test isempty(SymJ.solveset(x^2 + 1 ~ 0, x; domain = I(-1, 1)))
        # an inequality: solve's set, cut
        @test SymJ.solveset(x^2 ≫ 1, x; domain = I(0, 5)) == solve(x^2 ≫ 1, x) ∩ I(0, 5)
        # a family in an unbounded interval is infinite
        @test_throws ArgumentError SymJ.solveset(sin(x) ~ 0, x; domain = I(0, Inf))
    end

    @testset "singularities" begin
        f = x * (x^2 - 2) / abs(x^2 - 2)^(Sym(3) // 2)
        @test pts(sing(f)) == [-sqrt(Sym(2)), sqrt(Sym(2))]
        @test pts(sing(f; domain = I(0, 10))) == [sqrt(Sym(2))]
        @test pts(sing(1 / x)) == [0]
        @test pts(sing(1 / (x^2 - 3x + 2))) == [1, 2]
        @test isempty(sing(1 / (x^2 + 1)))
        @test pts(sing(1 / (x^2 + 1); domain = ℂ)) == [-IM, IM]
        @test pts(sing(log(x - 1))) == [1]
        @test pts(sing(sin(x) / x)) == [0]                   # removable, still a point
        @test isempty(sing(x^2 + sin(x)))
        @test pts(sing(tan(x); domain = I(0, 2PI))) == [PI / 2, 3PI / 2]
        @test pts(sing(cot(x); domain = I(-1, 4))) == [0, PI]
        @test length(sing(tan(x)).families) == 1
        @test PI / 2 + 5PI in sing(tan(x))
        @test pts(sing(1 / x + 1 / (x - 1) + 1 / x^2)) == [0, 1]   # each point once
        @test_throws ArgumentError sing(1 / x; domain = ℤ)
    end
end
