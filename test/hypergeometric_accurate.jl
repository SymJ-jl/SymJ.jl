# The slow, careful pFq used where answers are checked (hypergeometric_accurate.jl):
# values against mpmath at 90 digits, its conventions, and the scoped flag that switches
# SymJ's own ₁F₁, ₂F₁ and ₃F₂ to it.
import HypergeometricFunctions as HF
using Base.ScopedValues: with

_accurately(f) = SymJ.with_accurate_hypergeometric(f)
_relerr(v, ref) = abs(big(v) - ref) / abs(ref)

# (name, (α, β), z at a type R, reference value); references read at 320 bits
const ACCURATE_PFQ_CASES = setprecision(BigFloat, 320) do
    [
    ("issue #109", ((30, 60), (125,)), R -> R(-3.1), complex(parse(BigFloat, "0.000000000006301260744204079866322583779665052890284333654788052316497337246957903595874946632995"), parse(BigFloat, "0.0"))),
    ("issue #107", ((5//2, 1//2), (3//2,)), R -> R(4)/5, complex(parse(BigFloat, "5.217491947499509291621405227039644549361442839093560023298760239291215493154878098634"), parse(BigFloat, "0.0"))),
    ("issue #105: on the cut, from below", ((1//3, 1), (4//3,)), R -> complex(R(6)/5), complex(parse(BigFloat, "1.3449404338215519181889975702497937672379219814018505937105962890621342329686376118"), parse(BigFloat, "-0.9854506250319838685455610343738614884242900793969077230274872625423758003193752176375"))),
    ("issue #99: cancellation", ((2, 3, 5, 7, 11), (2, 3, 5, 7)), R -> R(2), complex(parse(BigFloat, "-1.0"), parse(BigFloat, "0.0"))),
    ("e^(iπ/3) #1", ((2, -1//2), (1//2,)), R -> cis(R(π)/3), complex(parse(BigFloat, "0.9836593767095215912392645976244502385601380650672588610346601070151535631918895900857"), parse(BigFloat, "-1.94713405562077313007542298554066885765560681730508041068518911736397511314194055987"))),
    ("e^(iπ/3) #2", ((5//6, -1//3), (2//3,)), R -> cis(R(π)/3), complex(parse(BigFloat, "0.9398681555094321739375885163658879961122789797156408470909255664371893838466188404476"), parse(BigFloat, "-0.4285132999653606476142252321205038442629411981956924321397640872281850014205785122967"))),
    ("e^(-iπ/3), 3F2", ((1//3, 2//3, 1//5), (3//2, 7//5)), R -> cis(-R(π)/3), complex(parse(BigFloat, "1.006503690462172787192726688601602894420193921932186474932152116203407341722012254248"), parse(BigFloat, "-0.0214202900784981041417715537455751808485462386639441562056172679711551817892043521824"))),
    ("integer differences, |z| > 1", ((1, 2, 3), (4, 5)), R -> complex(R(-7), R(2)), complex(parse(BigFloat, "0.368488361536411822937419497462779912019907484387549374164582891604162932130050373468"), parse(BigFloat, "0.05812731931849919796792979371731732817382700563103824875124251158157209807792702916892"))),
    ("3F2 at z = 1", ((1, 2, 3), (4, 5)), R -> one(R), complex(parse(BigFloat, "1.564747186927696573986108001486186376235607113110512483039807485359462130969537083979"), parse(BigFloat, "0.0"))),
    ("2F1 at z = 1", ((1//3, 1//4), (2,)), R -> one(R), complex(parse(BigFloat, "1.068463480907977884188519269199290790724223228579767646748089681214530073924842809744"), parse(BigFloat, "0.0"))),
    ("terminating", ((-200, 3//2), (5//2,)), R -> R(2), complex(parse(BigFloat, "0.003891341703892259825770351855892388366180775859261566209531876791279134117514426675109"), parse(BigFloat, "0.0"))),
    ("1F1, large -z", ((1//3,), (2//3,)), R -> R(-1000), complex(parse(BigFloat, "0.05055805394644900910945761475415054037100899512034524429305629592884533202769241004225"), parse(BigFloat, "0.0"))),
    ("0F1 near a zero", ((), (3//2,)), R -> R(-9)/4, complex(parse(BigFloat, "0.04704000268662240736691493426937009328231108808408852805062754707747400332233815730376"), parse(BigFloat, "0.0"))),
    ("2F0, divergent", ((1, 1), ()), R -> -one(R), complex(parse(BigFloat, "0.5963473623231940743410784993692793760741778601525487815734849104823272191148744174704"), parse(BigFloat, "0.0"))),
    ("complex parameters", ((1 + 2im, 1//2), (3 - im,)), R -> R(9)/10, complex(parse(BigFloat, "0.8428992751910401034349945232797063430611855841125293303263363354096317615719023015439"), parse(BigFloat, "0.3140544177859250032543559285318657274188302176509303279503013909462613407206461733258"))),
    ("large parameters", ((100, 200), (300,)), R -> one(R)/2, complex(parse(BigFloat, "3164739788741575684.316277159176919169856349971077479111421857641786013310515156169459"), parse(BigFloat, "0.0"))),
]
end

@testset "accurate pFq" begin
    @testset "$name (Float64)" for (name, (α, β), zf, ref) in ACCURATE_PFQ_CASES
        v = SymJ.accurate_pFq(α, β, zf(Float64))
        @test real(typeof(v)) === Float64
        @test _relerr(v, ref) < 4e-16
    end
    @testset "$name (BigFloat, 256 bits)" for (name, (α, β), zf, ref) in ACCURATE_PFQ_CASES
        v = setprecision(BigFloat, 256) do
            SymJ.accurate_pFq(α, β, zf(BigFloat))
        end
        @test precision(real(v)) == 256
        @test _relerr(v, ref) < big(2.0)^-250
    end

    @testset "conventions" begin
        # a common nonpositive integer parameter stops the series: 1 + 3 + 9
        @test SymJ.accurate_pFq((-2, 1), (-2,), 3.0) == 13
        # a pole in a lower parameter, unless the series stops first
        @test_throws DomainError SymJ.accurate_pFq((1, 1), (-3,), 0.5)
        @test SymJ.accurate_pFq((-2, 1), (-3,), 3.0) ≈ 6
        # real z > 1 on the cut, and divergence at z = 1
        @test_throws DomainError SymJ.accurate_pFq((1, 1 // 3), (2,), 1.5)
        @test_throws DomainError SymJ.accurate_pFq((1, 1), (2,), 1.0)
        # the two sides of the cut: ₂F₁(1, 1; 2; z) = -log(1 - z)/z
        @test SymJ.accurate_pFq((1, 1), (2,), complex(2.0)) ≈ -im * π / 2 atol = 1e-15
        @test SymJ.accurate_pFq((1, 1), (2,), complex(2.0, 0.0); cut = :signedzero) ≈ im * π / 2 atol = 1e-15
        @test SymJ.accurate_pFq((1, 1), (2,), complex(2.0, -0.0); cut = :signedzero) ≈ -im * π / 2 atol = 1e-15
        # result types
        @test SymJ.accurate_pFq((1 // 2, 3 // 2), (5 // 2,), -3f0) isa Float32
        @test SymJ.accurate_pFq((Float16(1) / 2,), (Float16(3) / 2,), Float16(-2)) isa Float16
        @test SymJ.accurate_pFq((1, 2 + 0im), (3,), 0.5) isa ComplexF64
        @test SymJ.accurate_pFq((1, 2), (3,), big(1) / 2) isa BigFloat
        @test (@inferred SymJ.AccuratePFQ.pFq((1.0, 2.0), (3.0,), 0.5)) isa Float64
        @test (@inferred SymJ.AccuratePFQ.pFq([1.0, 2.0], [3.0], 0.5)) isa Float64
        @test SymJ.accurate_pFq((1 // 2, 3 // 2), (5 // 2,), -3f0) ≈ 0.619827f0
        # vectors as well as tuples, and the elementary cases
        @test SymJ.accurate_pFq([1 // 2], [3 // 2], -1.0) ≈ 0.746824132812427    # √π erf(1)/2
        @test SymJ.accurate_pFq((), (), 0.5) ≈ exp(0.5)
        @test SymJ.accurate_pFq((1 // 2,), (), -3.0) ≈ 0.5
        # SymJ's time limit stops it
        @test_throws SymJ.TimeLimitExceeded SymJ.with_time_limit(0.05) do
            setprecision(() -> SymJ.accurate_pFq((1 // 3, 1 // 4), (2,), big(1)), BigFloat, 20000)
        end
    end

    @testset "the scoped flag" begin
        # SymJ's ₂F₁, ₁F₁, ₃F₂ at floats: HypergeometricFunctions without the flag (Inf, a
        # DomainError, -4.5e150 here), the careful pFq with it
        @syms t
        F109 = HF._₂F₁(Sym(30), Sym(60), Sym(125), t)
        F107 = HF._₂F₁(Sym(5 // 2), Sym(1 // 2), Sym(3 // 2), t)
        F32 = HF._₃F₂(Sym(1), Sym(2), Sym(3), Sym(4), Sym(5), t)
        F11 = HF._₁F₁(Sym(1 // 3), Sym(2 // 3), t)
        ref(k) = ACCURATE_PFQ_CASES[k][4]
        # without the flag, HypergeometricFunctions' value, as before
        @test N(F107(t => Sym(0.3))) == HF._₂F₁(2.5, 0.5, 1.5, 0.3)
        @test _relerr(N(_accurately(() -> F109(t => Sym(-3.1)))), ref(1)) < 1e-15
        @test _relerr(N(_accurately(() -> F107(t => Sym(0.8)))), ref(2)) < 1e-15
        @test _relerr(N(_accurately(() -> F32(t => Sym(1.0)))), ref(9)) < 1e-15
        @test _relerr(N(_accurately(() -> F11(t => Sym(-1000.0)))), ref(12)) < 1e-15
        # N at exact arguments (BigFloat inside)
        @test _relerr(_accurately(() -> N(F32(t => 1))), ref(9)) < 1e-15
        # complex values from below the cut, as without the flag
        @test _accurately(() -> SymJ._evalc(HF._₂F₁(1, 1, 2, Sym(2.0)))) ≈ -im * π / 2
        # outside the flag nothing changed
        @test SymJ._ACCURATE_HYPERGEOMETRIC[] === false
    end

    @testset "values remembered while checking" begin
        # the same value from the cache, which keeps one entry per distinct call
        n, v1, v2 = _accurately() do
            a = SymJ.accurate_pFq((30, 60), (125,), -3.1)
            b = SymJ.accurate_pFq((30, 60), (125,), -3.1)
            length(SymJ._ACCURATE_PFQ_CACHE[].values), a, b
        end
        @test n == 1
        @test v1 === v2
        # arguments isequal but of other types are other entries, with their own result type
        @test _accurately(() -> (SymJ.accurate_pFq((1, 2), (3,), 0.5); SymJ.accurate_pFq((1, 2), (3,), 0.5f0))) isa Float32
        @test _accurately(() -> (SymJ.accurate_pFq((1, 2), (3,), 0.5); SymJ.accurate_pFq((1.0, 2), (3,), 0.5f0))) isa Float64
        # SymJ's ₂F₁ goes through it: one entry for repeated evaluations
        @syms t
        F = HF._₂F₁(Sym(30), Sym(60), Sym(125), t)
        @test _accurately(() -> (for _ in 1:5; F(t => Sym(-3.1)); end; length(SymJ._ACCURATE_PFQ_CACHE[].values))) == 1
        # a scope inside another keeps the outer one's values
        @test _accurately(() -> (SymJ.accurate_pFq((1, 2), (3,), 0.5); _accurately(() -> length(SymJ._ACCURATE_PFQ_CACHE[].values)))) == 1
        # nothing is kept outside it
        @test SymJ._ACCURATE_PFQ_CACHE[] === nothing
    end
end
