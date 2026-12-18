# BigFloat numbers: kept with their precision, not rounded to Float64; arithmetic with one
# in BigFloat at the current precision, as Julia's (numbers.jl)
@testset "BigFloat numbers" begin
    val(e::Sym) = SymJ._floatval(e.num)
    isbig(e::Sym) = e.kind == NUMBER && SymJ._isbigfloat(e.num)

    @testset "stored as they are" begin
        @test isbig(Sym(big(4.0)^512))                        # past Float64's range
        @test val(Sym(big(4.0)^512)) == big(4.0)^512
        @test val(Sym(big"0.1")) == big"0.1"                  # all 256 bits
        @test precision(val(Sym(big"0.1"))) == precision(BigFloat)
        @test precision(val(Sym(BigFloat(1; precision = 500)))) == 500
        @test isbig(Sym(big"1.5e-400"))                       # and below it
        @test BigFloat(Sym(big"0.1")) == big"0.1"
        @test BigFloat(Sym(big"1.5e400")) == big"1.5e400"
        # an infinity or NaN has no digits: the Float64 one
        @test Sym(big(Inf)) == Sym(Inf)
        @test !isbig(Sym(big(Inf)))
        @test isnan(Sym(big(NaN)))
        # a Float64 stays one
        @test !isbig(Sym(1.5) + Sym(2.5))
    end

    @testset "arithmetic" begin
        @test val(Sym(big"0.1") + 1) == big"0.1" + 1
        @test val(Sym(big"0.1") * Sym(1 // 3)) == big"0.1" * BigFloat(1 // 3)
        @test val(Sym(big"0.1") - Sym(big"0.1")) == 0
        @test val(1 / Sym(big(3.0))) == 1 / big(3.0)
        @test val(Sym(big(2.0))^10) == big(2.0)^10
        @test val(Sym(big"1.5e400") * 2) == big"3e400"
        # with a Float64, in BigFloat (as big(2.0) * 1.5)
        @test isbig(Sym(big(2.0)) * Sym(1.5))
        @test val(Sym(big"0.1") + Sym(0.1)) == big"0.1" + 0.1
        # at the current precision
        @test precision(val(setprecision(() -> Sym(big"0.1") + 1, BigFloat, 512))) == 512
        # in expressions
        @test val(subs(x^2 + 1, x => Sym(big"0.1"))) == big"0.1"^2 + 1
        @test val(SymJ.coeff(x * Sym(big"0.1") + x, x)) == big"0.1" + 1
    end

    @testset "powers and functions" begin
        @test val(sqrt(Sym(big(2.0)))) == sqrt(big(2.0))
        @test val(Sym(2)^Sym(big"0.5")) == big(2)^big"0.5"
        @test N(Sym(big(-4.0))^(1 // 2)) ≈ 2im
        @test val(sin(Sym(big"0.5"))) == sin(big"0.5")
        @test val(exp(Sym(big(1000.0)))) == exp(big(1000.0))   # past Float64's range
        @test val(log(Sym(big"1e-400"))) == log(big"1e-400")
    end

    @testset "comparison, hashing, printing" begin
        @test Sym(big(1.0)) == Sym(1.0)                       # == by value
        @test !isequal(Sym(big(1.0)), Sym(1.0))               # structurally another number
        @test isequal(Sym(big(1.0)), Sym(BigFloat(1; precision = 500)))   # by value, as Julia's
        @test hash(Sym(big"0.5")) == hash(big"0.5")
        @test Sym(big"0.1") > Sym(1 // 10)                    # exactly (the nearest 256-bit value is above)
        @test Sym(big"0.1") < Sym(0.1)                        # (and below the nearest Float64)
        @test Sym(big(3.0)) > Sym(2.5)
        @test string(Sym(big"0.5")) == string(big"0.5")
        @test sign(Sym(big"-0.1")) == Sym(-1.0)              # a float, as for a Float64
        @test isinteger(Sym(big"3e100"))
    end

    @testset "conversions" begin
        @test float(Sym(big"0.1") + 1) isa BigFloat
        @test float(Sym(big"0.1") + 1) == big"0.1" + 1
        @test N(Sym(big"0.1")) === 0.1
        @test Float64(Sym(big"0.1")) === 0.1
        @test lambdify(x + Sym(big"0.1"), x)(1) isa BigFloat
        @test (x + Sym(big"0.1"))(1) == 1 + big"0.1"
    end
end
