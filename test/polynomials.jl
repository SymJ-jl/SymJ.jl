# Polynomials and rational functions (included by runtests.jl)

@testset "Poly" begin
    # an expression as a generator: its symbols must not be in a coefficient (SymPy #29080)
    @test_throws ArgumentError Poly(x + 1 / x, 1 / x)
    # division by a constant; by a polynomial in the generators: divrem
    @test Poly(x^2 + 2x + 1, x) / 3 == Poly(x^2 / 3 + 2x / 3 + 1 // 3, x)
    @test Poly(x^2 + 2x + 1, x) // 3 == Poly(x^2 / 3 + 2x / 3 + 1 // 3, x)
    @test_throws ArgumentError Poly(x^2 + 1, x) / x
    # gcd with symbolic (algebraic) coefficients, and with a Julia number
    @test gcd(Poly(sqrt(Sym(2)) * x^2 + sqrt(Sym(2)) * x, x), Poly(x^2 - 1, x)) == Poly(x + 1, x)
    @test gcd(Poly(x^2 - 2, x), Poly(x - sqrt(Sym(2)), x)) == Poly(x - sqrt(Sym(2)), x)
    @test lcm(Poly(sqrt(Sym(2)) * x, x), Poly(x + 1, x)) == Poly(x^2 + x, x)
    @test gcd(2x, 0) == 2x
    @test lcm(2x, 3) == 6x
    @test gcd(6, 4x) == 2
    @test_throws ArgumentError Poly(x^2 + sin(x), sin(x))
    @test degree(Poly(sin(x)^2 + 2sin(x), sin(x)), sin(x)) == 2
    @syms a b
    p = Poly((x + y + 1)^3, x, y)
    @test p isa Poly{SymNumber}
    @test SymJ.nterms(p) == 10
    @test Sym(p) == SymJ._expand_generic((x + y + 1)^3)
    @test gens(p) == [x, y]
    @test degree(p) == 3 && degree(p, y) == 3
    @test exponent_vectors(Poly(x^2 * y + 3, x, y)) == [[2, 1], [0, 0]]
    @test coefficients(Poly(2x^2 - 1 // 2, x)) == [SymNumber(2), SymNumber(-1 // 2)]

    # products of integer polynomials: dense slices and the hash table, with Int128
    # or 192-bit accumulation, agree with expression arithmetic
    let z = Sym(:z), f = 1 + x + y + z, c = 2^62 - 1
        P = Poly(f, x, y, z)
        @test Sym(P^6 * (P^6 + 1)) == SymJ._expand_generic(f^6 * (f^6 + 1))     # dense
        @test Sym(Poly(x^9 - y^7 + 3z, x, y, z) * Poly(x^8 + 5y^3 * z - 1, x, y, z)) ==
              SymJ._expand_generic((x^9 - y^7 + 3z) * (x^8 + 5y^3 * z - 1))   # sparse
        # Int64 coefficients whose sums pass 2^127: 192-bit accumulation, both signs
        h = sum(c * x^i * y^j for i in 0:4, j in 0:4)
        H = Poly(h, x, y)
        @test Sym(H * H) == SymJ._expand_generic(h * h)                       # dense
        @test Sym(H * -H) == SymJ._expand_generic(-h * h)
        s = sum(c * x^(7i) * y^(3i) for i in 0:9) - c * z^20
        S = Poly(s, x, y, z)
        @test Sym(S * S) == SymJ._expand_generic(s * s)                       # sparse
    end

    # arithmetic agrees with expression arithmetic
    q = Poly(x - 2y + 3, x, y)
    for r in (p + q, p - q, p * q, q^4, -q, 2 * p, p + 1, p * x)
        @test r isa Poly
    end
    @test Sym(p * q) == expand(Sym(p) * Sym(q))
    @test Sym(q^4) == SymJ._expand_generic((x - 2y + 3)^4)
    @test p - p == zero(p) && iszero(p - p)
    @test isone(q^0)
    @test p * q == q * p
    @test (p + q) * q == p * q + q * q

    # coefficient paths: Int128 fast path, BigInt fallback, rationals, floats
    for ex in ((x + 2^40 * y + 1)^5, (x + typemax(Int) * y)^3, (x / 3 + y / 2 - 1)^6, (0.5x + y)^3)
        @test Sym(Poly(ex, x, y)) == SymJ._expand_generic(ex)
    end
    @test coefficients(Poly((x + 2^40)^4, x))[end] == SymNumber(big(2)^160)

    # powers: multinomial theorem (sparse bases) and repeated multiplication (dense)
    rep(p, k) = foldl(*, fill(p, k))
    for (b, k) in ((Poly(x + y, x, y), 100), (Poly(x - 3y, x, y), 7), (Poly(x / 2 + y - 1, x, y), 9),
                   (Poly(big(2)^70 * x + 1, x), 5), (Poly(sum(x^i for i in 0:9), x), 20),
                   (Poly(x * y + z + 1, x, y, z), 12))
        @test b^k == rep(b, k)
    end
    @test coefficients(Poly(x + y, x, y)^100)[51] == SymNumber(binomial(big(100), 50))
    @test Poly(Sym(:a) * x + 1, x)^3 == rep(Poly(Sym(:a) * x + 1, x), 3)   # Sym coefficients

    # differing generators are unified
    @test Poly(x + 1, x) * Poly(y - 1, y) == Poly(x * y - x + y - 1, x, y)

    # symbolic coefficients
    s = Poly(a * x^2 + b * x + 3, x)
    @test s isa Poly{Sym}
    @test coefficients(s) == [a, b, Sym(3)]
    @test expand(Sym(s * s)) == expand((a * x^2 + b * x + 3)^2)
    @test_throws ArgumentError Poly{SymNumber}(a * x, x)
    @test_throws ArgumentError Poly(sin(x), x)
    @test_throws ArgumentError Poly(sqrt(x), x)

    @test diff(p, x) == Poly(diff(Sym(p), x), x, y)
    @test diff(p, z) == zero(p)
    @test p(x => 1, y => 1) == 27
    @test string(Poly(x^2 - 2x * y + 1, x, y)) == "Poly(x^2 - 2*x*y + 1, x, y)"

    # Exponents beyond the uniform packing (16 generators: 4 bits each, max 14). A
    # field too small gets a new layout in the same word (fields sized per generator);
    # past the word, construction and gcd, factor, cancel, ... widen to UInt128 or
    # BigInt, while direct arithmetic (type-stable) raises.
    g = [Sym(Symbol(:v, i)) for i in 1:16]
    h = Poly(g[1] + 1, g...)
    @test h.layout == SymJ._uniform(16, 4)
    @test SymJ.nterms(h^14) == 15 && (h^14).layout == h.layout
    h15 = h^15                                       # g[1] needs 5 bits: new layout
    @test SymJ._monotype(h15) === UInt64 && h15.layout != h.layout
    @test SymJ.nterms(h15) == 16 && Sym(h15) == expand((g[1] + 1)^15) && h15 == h^14 * h
    @test hash(h15) == hash(Poly((g[1] + 1)^15, g...))
    hs = Poly(sum(g) + 1, g...)
    @test_throws SymJ._PackOverflow hs^15            # 16 fields of 5 bits: not in a UInt64
    @test occursin("widen", sprint(showerror, SymJ._PackOverflow(15)))
    @test SymJ._monotype(Poly(prod(g)^15, g...)) === UInt128
    @test SymJ._monotype(Poly(prod(g)^(2^40), g...)) === BigInt
    x40 = Poly(g[1]^(2^40) + g[16], g...)           # one high degree among 16: one UInt64
    @test SymJ._monotype(x40) === UInt64 && degree(x40) == 2^40 && Sym(x40) == g[1]^(2^40) + g[16]
    w = convert(SymJ.Poly{SymNumber,UInt128}, h^14)
    @test w == h^14 && hash(w) == hash(h^14) && w * convert(SymJ.Poly{SymNumber,UInt128}, h) == h15
    @test Poly(g[1]^100 * g[2] * g[3], g...) == Poly(g[1]^100 * g[2], g...) * Poly(g[3], g...)
    @test diff(Poly(g[1]^30, g...), g[1]) == Poly(30 * g[1]^29, g...)
    @test gcd(Poly(g[1]^20 - 1, g...), Poly(g[1]^10 - 1, g...)) == Poly(g[1]^10 - 1, g...)
    # one high degree joining many low ones past a UInt64: UInt128 words, fields sized to
    # the degrees (a floor on every field made them BigInt, and the gcd ran for hours)
    g31 = [Sym(Symbol(:v, i)) for i in 1:31]
    pw = Poly(g31[1]^10 + prod(g31[2:31])^2 + g31[3], g31...)      # 4 + 30·2 bits
    qw = Poly(g31[1]^40 * g31[2] + 1, g31...)                       # 6 bits for v1: 66
    @test SymJ._monotype(pw) === UInt64
    @test SymJ._monotype(qw) === UInt64
    @test isone(gcd(pw, qw))
    @test SymJ._monotype(gcd(pw, qw)) === UInt128
    rw = Poly(g31[3] + g31[4], g31...)
    pr, qr = Poly(expand(Sym(pw) * Sym(rw)), g31...), Poly(expand(Sym(qw) * Sym(rw)), g31...)
    @test gcd(pr, qr; method = :dense) == rw
    @test gcd(pr, qr; method = :zippel) == rw
    # time limits: a limit of 0 has passed at the first check, so these do not depend on
    # the machine's speed
    TL = SymJ.TimeLimitExceeded
    @test_throws TL gcd(pr, qr; maxtime = 0)
    @test_throws TL gcd(Sym(pr), Sym(qr); maxtime = 0)
    @test_throws TL SymJ.with_time_limit(() -> gcd(pr, qr), 0)
    @test_throws TL SymJ.with_time_limit(() -> SymJ.with_time_limit(() -> gcd(pr, qr), 100), 0)  # inner can't extend
    @test_throws TL SymJ.with_time_limit(() -> SymJ.with_time_limit(() -> gcd(pr, qr), 0), 100)
    @test_throws ArgumentError SymJ.with_time_limit(() -> 1, -1)
    @test gcd(pr, qr; maxtime = 100) == rw
    @test SymJ.with_time_limit(() -> gcd(pr, qr), 100) == rw
    rq = Sym(pr) / Sym(qr)
    @test cancel(rq; maxtime = 0) === rq                       # out of time: unchanged
    @test cancel(rq; maxtime = 100) == cancel(rq)
    @test occursin("time limit", sprint(showerror, TL(2.0)))
    # the time left, for callers with their own deadline
    @test SymJ.time_remaining_before_limit() == Inf
    @test 0 < SymJ.with_time_limit(SymJ.time_remaining_before_limit, 100) <= 100
    @test SymJ.with_time_limit(SymJ.time_remaining_before_limit, 0) == 0
    @test SymJ.with_time_limit(() -> SymJ.with_time_limit(SymJ.time_remaining_before_limit, 100), 5) <= 5  # the earlier one
    # univariate factoring (prime choice, Hensel lifting, recombination, van Hoeij) checks it too:
    # factor(e^512 - 3^400) ran 278 s under a 1 s limit (SymJOSR)
    @test_throws TL SymJ.with_time_limit(() -> factor(g[1]^64 - big(3)^50), 0)
    # determinants with radical entries and the elimination of radicals check the limit
    # too, and a simplify whose time has passed returns the best form so far: no more
    # forms are tried (a simplify under a 60 s limit took 147 s; SymJOSR)
    let s2 = sqrt(Sym(2)), s3 = sqrt(Sym(3))
        M = [s2 x 1 s3; 1 s2*x s3 2; x 1 s2 s3*x; s3 x^2 1 s2+s3]
        @test_throws TL SymJ.with_time_limit(() -> SymJ.LinearAlgebra.det(M), 0)
        @test_throws TL SymJ.with_time_limit(() -> SymJ.simplify_denominator(1 / (1 + Sym(2)^(Sym(1) // 3) + Sym(3)^(Sym(1) // 3) * x)), 0)
        e = (x^2 - 1) / (x - 1) + sin(x)^2 + cos(x)^2
        @test SymJ.with_time_limit(() -> simplify(e), 0) == e
        @test simplify(e) == x + 2
    end
    # expand of a polynomial with numeric coefficients (through Poly's multinomial power)
    @test_throws TL SymJ.with_time_limit(() -> expand((g[1] + g[2] + g[3] + g[4] + g[5] + g[6] + 7)^12), 0)
    # a single-term argument: no algorithm
    @test gcd(Poly(6 * g[1]^3 * g[2] + 4 * g[1]^2 * g[2]^2, g...), Poly(10 * g[1]^5 * g[2]^3, g...)) ==
          Poly(2 * g[1]^2 * g[2], g...)
    @test gcd(Poly(-6 * g[1]^3, g...), Poly(g[1]^2 * g[2] - 4 * g[1]^5, g...)) == Poly(g[1]^2, g...)
    @test gcd(Poly(g[1]^2 / 2 + g[1], g...), Poly(3 * g[1]^4, g...)) == Poly(g[1], g...)
    @test gcd(Poly(4 * g[1]^30, g...), Poly(6 * g[1]^2 + 6 * g[1]^(2^40) * g[2]^20, g...)) ==
          Poly(2 * g[1]^2, g...)
    # division whose remainder outgrows the inputs' degrees (x^k by x + y^5)
    qd, rd = divrem(Poly(g[1]^4, g...), Poly(g[1] + g[2]^5, g...))
    @test rd == Poly(g[2]^20, g...) && qd * Poly(g[1] + g[2]^5, g...) + rd == Poly(g[1]^4, g...)
    big14 = prod(g[3:16])^(2^40)                     # BigInt words
    num, den = Poly(g[1]^4 + big14, g...), Poly(g[1] + g[2]^5, g...)
    qd, rd = divrem(num, den)
    @test SymJ._monotype(num) === BigInt
    @test qd * den + rd == num && rd == Poly(g[2]^20 + big14, g...)
    # more than 64 generators
    g70 = [Sym(Symbol(:u, i)) for i in 1:70]
    P70 = Poly(sum(g70)^2, g70...)
    @test SymJ.nterms(P70) == 70 * 71 ÷ 2 && Sym(P70) == expand(sum(g70)^2)
    @test gcd(P70, Poly(sum(g70) * g70[1], g70...)) == Poly(sum(g70), g70...)
    @test expand((g[1] + 1)^20) == SymJ._expand_generic((g[1] + 1)^20)  # unaffected (1 generator)
end

@testset "Poly division and gcd" begin
    P(e) = Poly(e, x, y, z)
    # small deterministic pseudo-random polynomials (LCG; no extra test deps)
    state = Ref(UInt64(12345))
    rnd(k) = (state[] = state[] * 6364136223846793005 + 1442695040888963407; Int((state[] >> 33) % k))
    randpoly(nt, d) = P(sum((rnd(7) - 3) * x^rnd(d) * y^rnd(d) * z^rnd(2) for _ in 1:nt) + rnd(5) + 1)

    # long division
    q, r = divrem(Poly(x^3 - 1, x), Poly(x - 1, x))
    @test q == Poly(x^2 + x + 1, x) && iszero(r)
    q, r = divrem(Poly(x^2 + 1, x), Poly(2x, x))
    @test q == Poly(x / 2, x) && r == Poly(Sym(1), x)
    @test_throws DivideError divrem(P(x), zero(P(x)))
    @test SymJ.divexact(P((x + y)^3), P(x + y)) == P((x + y)^2)
    @test_throws ArgumentError SymJ.divexact(P(x + 1), P(y))
    @test divides(P(x * y + x), P(y + 1)) == (true, P(x))

    for _ in 1:30
        a, b = randpoly(6, 4), randpoly(3, 3)
        q, r = divrem(a, b)
        @test q * b + r == a
        @test !any(m -> SymJ._mono_divides(b.monos[1], m, b.layout, 3), r.monos)
    end

    # gcd
    @test gcd(P((x + 1) * (x - 2)^2 * (x + y)), P((x + 1) * (x + y) * (y - 3))) == P((x + 1) * (x + y))
    @test gcd(P(2x + 2), P(4x + 4)) == P(2x + 2)              # integer content kept
    @test gcd(P(x / 2 + 1 // 2), P(x^2 - 1)) == P(x + 1)      # rational input: monic
    @test gcd(P(-x - 1), P(x + 1)) == P(x + 1)                # positive leading coefficient
    @test isone(gcd(P(x^2 + y^2), P(x + y)))
    @test gcd(zero(P(x)), P(3x + 6)) == P(3x + 6)
    @test gcd(P(Sym(6)), P(Sym(4))) == P(Sym(2))
    @test gcd(Poly(x^2 - 1, x), Poly(y * x + y, y, x)) == Poly(x + 1, x, y)  # gens unified
    @test_throws ArgumentError gcd(P(0.5x), P(x))
    @test lcm(P(x^2 - 1), P(x^2 + 2x + 1)) == P((x - 1) * (x + 1)^2)

    for _ in 1:20
        a, b, g = randpoly(3, 3), randpoly(3, 3), randpoly(2, 2)
        A, B = a * g, b * g
        G = gcd(A, B)
        @test G == gcd(B, A)
        @test divides(A, G)[1] && divides(B, G)[1]
        @test divides(G, g)[1]
        @test isone(gcd(SymJ.divexact(A, G), SymJ.divexact(B, G)))
    end

    # modular gcd agrees with the PRS reference implementation
    for _ in 1:40
        a, b, g = randpoly(4, 4), randpoly(4, 3), randpoly(3, 3)
        @test gcd(a * g, b * g) == SymJ._gcd(a * g, b * g)
        @test gcd(a, b) == SymJ._gcd(a, b)
    end
    # large coefficients: several primes and Chinese remaindering
    g = P(big(3)^40 * x^2 * y - big(7)^25 * z + 2^40)
    A, B = g * P(x^3 + 5y - big(11)^20), g * P(y^2 * z - 3x + 1)
    @test gcd(A, B) == g
    @test gcd(P(big(2)^100 * (x + 1)), P(big(6)^80 * (x + 1) * (y + 2))) == P(big(2)^80 * (x + 1))
    # the first prime used, 2^31 - 1, is unlucky here: the cofactors agree mod p
    @test gcd(P((x + y) * x), P((x + y) * (x + (2^31 - 1)))) == P(x + y)
    @test gcd(P((x + y) * (z + 1) * x), P((x + y) * (z + 1) * (x + (2^31 - 1) * y))) == P((x + y) * (z + 1))
    # Zippel (opt-in): the same results, sparse or not, falling back when its
    # interpolation cannot apply (a content in the other variables, a dense gcd)
    w = Sym(:w)
    P4(e) = Poly(e, x, y, z, w)
    for (g, c1, c2) in ((x^10 * y^3 * z + 2y^7 * z^5 * w - x^2 * w^8 + 3y^9 + x * y * z * w,
                         x^9 * z^4 + y^8 * w^2 + 5, y^10 * w^3 - x^6 * w^5 + 7z),
                        ((y + z) * x^7 + y^9 * w^4 + z^6 * w^5 + 1, x^4 * w + y^5 + 2, (w^3 - y) * x^5 + z^8),
                        ((y^2 + 1) * (x^3 + z), x + z * w, x^2 - w),
                        ((x + y + z + w + 1)^4, (x - y + 2z * w + 1)^2 + y, (y * z - x + 3)^2 + w),
                        (big(3)^20 * x * y + big(5)^15 * z^4 * w - 7, x - y * z, y^3 + w))
        G = P4(expand(g))
        A, B = G * P4(c1), G * P4(c2)
        @test gcd(A, B; method = :zippel) == gcd(A, B) == G
    end
    saved = state[]                  # leave the later random tests unchanged
    for _ in 1:20
        a, b, g = randpoly(4, 4), randpoly(4, 3), randpoly(3, 3)
        @test gcd(a * g, b * g; method = :zippel) == gcd(a * g, b * g)
    end
    state[] = saved
    @test gcd(P(x // 2 + y // 3), P((3x + 2y) * z); method = :zippel) == P(x + 2y // 3)
    @test_throws ArgumentError gcd(P(x), P(y); method = :sparse)
    # :auto (the default): dense gcds stay with Brown, sparse or many-variable ones
    # take Zippel; the results agree
    Gd = P4(expand((x + y + z + w + 1)^6))
    Ad, Bd = Gd * P4(x - y + 2z + 1), Gd * P4(y * z - x + 3)
    @test !SymJ._use_zippel(Ad, Bd)
    vs = [Sym(Symbol(:v, i)) for i in 1:12]
    gv = expand(sum(vs)^2 + vs[1] * vs[2])
    Av, Bv = Poly(expand(gv * (vs[1] - vs[3])), vs...), Poly(expand(gv * (vs[2] + vs[4] - 1)), vs...)
    @test SymJ._use_zippel(Av, Bv)
    @test gcd(Av, Bv) == gcd(Av, Bv; method = :zippel) == Poly(gv, vs...)
    @test !SymJ._use_zippel(P(x^2 * y * z - 1), P(x * y * z^2 + 1))      # tiny: dense
    @test occursin(":auto", sprint(showerror, try gcd(P(x), P(y); method = :sparse) catch e; e end))
    # the keyword through the functions built on gcd (the same results)
    zg = x^10 * y^3 * z + 2y^7 * z^5 * w - x^2 * w^8 + 3y^9 + x * y * z * w
    za, zb = expand(zg * (x^9 * z^4 + y^8 * w^2 + 5)), expand(zg * (y^10 * w^3 - x^6 * w^5 + 7z))
    # (the sign follows the order of the generators, which is by hash and so differs
    # between Julia versions)
    @test gcd(za, zb; method = :zippel) == gcd(za, zb) &&
          (iszero(expand(gcd(za, zb) - zg)) || iszero(expand(gcd(za, zb) + zg)))
    @test lcm(za, zb; method = :zippel) == lcm(za, zb)
    @test lcm(P4(za), P4(zb); method = :zippel) == lcm(P4(za), P4(zb))
    @test cancel(za / zb; gcd_method = :zippel) == cancel(za / zb)
    zs = expand(zg^2 * (x * y - z))
    @test factor_squarefree(zs; gcd_method = :zippel) == factor_squarefree(zs)
    @test factor_squarefree(P4(zs); gcd_method = :zippel) == factor_squarefree(P4(zs))
    @test SymJ.squarefree_part(zs; gcd_method = :zippel) == SymJ.squarefree_part(zs)
    zf = expand((x * y + z^2 + 1)^2 * (x - y * w))
    @test factor(zf; gcd_method = :zippel) == factor(zf)
    @test factor(P4(zf); gcd_method = :zippel) == factor(P4(zf))
    @test apart(1 / ((x - y) * (x + y * z)), x; gcd_method = :zippel) == apart(1 / ((x - y) * (x + y * z)), x)
    @test apart(1 / (x^2 - 1); gcd_method = :zippel) == apart(1 / (x^2 - 1))
    @test cancel(Sym(3); gcd_method = :zippel) == 3 && factor(6; gcd_method = :zippel) == 6
    @test_throws ArgumentError cancel(za / zb; gcd_method = :sparse)
    @test_throws ArgumentError factor(zf; gcd_method = :sparse)

    # univariate, high degree
    u, v = Poly((x + 1)^30 * (x - 2)^20, x), Poly((x + 1)^25 * (x + 3)^20, x)
    @test gcd(u, v) == Poly((x + 1)^25, x)

    # squarefree factorization
    prodf(u, fs) = foldl((r, fm) -> r * fm.first^fm.second, fs; init = P(Sym(u)))
    u, fs = factor_squarefree(P((x - 1)^3 * (x + 2)^2 * (x + 3)))
    @test u == 1 && fs == [P(x + 3) => 1, P(x + 2) => 2, P(x - 1) => 3]
    @test factor_squarefree(P(6 * (x + 1)^2)) == (SymNumber(6), [P(x + 1) => 2])
    @test factor_squarefree(P(-(x - 1)^2)) == (SymNumber(-1), [P(x - 1) => 2])
    @test factor_squarefree(P((x / 2 + 1 // 2)^2)) == (SymNumber(1 // 4), [P(x + 1) => 2])
    @test factor_squarefree(P(x * (y + 1)^2)) == (SymNumber(1), [P(x) => 1, P(y + 1) => 2])
    @test factor_squarefree(P(Sym(5))) == (SymNumber(5), Pair{Poly{SymNumber},Int}[])
    @test_throws ArgumentError factor_squarefree(zero(P(x)))
    @test SymJ.squarefree_part(P((x + y)^2 * (x - y) * (y + 1)^3)) == P((x + y) * (x - y) * (y + 1))
    for _ in 1:15
        fs0 = [randpoly(2, 2) for _ in 1:3]
        p = P(Sym(rnd(5) + 1)) * fs0[1] * fs0[2]^2 * fs0[3]^3
        u, fs = factor_squarefree(p)
        @test prodf(u, fs) == p
        @test issorted(last.(fs)) && allunique(last.(fs))
        for (f, _) in fs                     # squarefree: gcd(f, ∂f/∂x, ∂f/∂y, ∂f/∂z) = 1
            @test isone(foldl(gcd, (diff(f, v) for v in (x, y, z)); init = f))
            @test sign(f.coefs[1]) > 0
        end
        for i in eachindex(fs), j in (i + 1):length(fs)   # pairwise coprime
            @test isone(gcd(fs[i].first, fs[j].first))
        end
    end
    # expressions
    @test factor_squarefree(x^3 - x^2 - x + 1) == (x + 1) * (x - 1)^2
    @test factor_squarefree(2x^2 + 4x + 2) == 2 * (x + 1)^2
    @test factor_squarefree((x^2 - 1) / (x^2 + 2x + 1)^2) == (x - 1) / (x + 1)^3
    @test factor_squarefree(sin(x)^2 + 2sin(x) + 1) == (sin(x) + 1)^2
    @test factor_squarefree(x / (x + 0.5)) == x / (x + 0.5)   # inexact: unchanged
    @test SymJ.squarefree_part(x^3 - x^2 - x + 1) == (x + 1) * (x - 1)

    # on expressions
    # beyond the 64-bit packing: the slower path, not a refusal or a silent no-op
    @syms a1 a2 a3 a4 a5 a6 a7 a8
    @test gcd(x^130 * a1 - a2 + a3 + a4 + a5 + a6 + a7 + a8, x^65 + a1) == 1
    wg = x^70 + a1 * a2 + a3^2
    @test gcd(expand(wg * (x - a4 + a5 * a6)), expand(wg * (x + a7 - a8))) == wg
    @test cancel((x^40 - a1^40) / (x - a1) + a2 + a3 + a4 + a5 + a6 + a7 + a8 + y + z) ==
          expand(sum(x^k * a1^(39 - k) for k in 0:39)) + a2 + a3 + a4 + a5 + a6 + a7 + a8 + y + z
    @test factor(expand((x^40 + a1) * (x - a2) * (a3 + a4 + a5 + a6 + a7 + a8 + y + z))) ==
          (x - a2) * (x^40 + a1) * (a3 + a4 + a5 + a6 + a7 + a8 + y + z)

    @test gcd(x^2 - 1, x^2 + 2x + 1) == x + 1
    @test gcd(x^2 * y - y, x * y + y) == x * y + y
    @test lcm(x^2 - 1, x + 1) == x^2 - 1
    @test_throws ArgumentError gcd(sin(x), x)
end

@testset "numer_denom and cancel" begin
    # square roots of rationals: cancelled through their conjugates, kept when the
    # denominator would not get simpler
    s2, s3 = sqrt(Sym(2)), sqrt(Sym(3))
    @test cancel((x^2 + 2s2 * x + 2) / (x + s2)) == x + s2
    @test cancel((x^2 - 2) / (x - s2)) == x + s2
    @test cancel((x^2 - 5 - 2s2 * s3) / (x - s2 - s3)) == x + s2 + s3
    @test cancel((x^2 - 3) / ((x + s3) * (x + 2))) == (x - s3) / (x + 2)
    @test iszero(cancel(cancel((x + s2 * y) / (x^2 - 2y^2)) - 1 / (x - s2 * y)))
    @test cancel(1 / (x - s2)) == 1 / (x - s2)                     # not (x + √2)/(x² - 2)
    @test cancel((x + s2) / (x^2 + 1)) == (x + s2) / (x^2 + 1)
    @test cancel((sqrt(x) + 1) / (x - 1)) == 1 / (sqrt(x) - 1)  # x = sqrt(x)^2
    @test numer_denom(x / y + 1) == (x + y, y)
    @test numer_denom(3x / 4) == (3x, Sym(4))
    @test numer_denom(1 / sqrt(x)) == (Sym(1), sqrt(x))
    @test numer_denom(x) == (x, Sym(1))
    @test numer_denom(Sym(2) / 3) == (Sym(2), Sym(3))

    @test cancel((x^2 - 1) / (x + 1)) == x - 1
    @test cancel((x^2 - 1) / (x^2 + 2x + 1)) == (x - 1) / (x + 1)
    @test cancel(1 / x + 1 / x^2) == (x + 1) / x^2
    @test cancel((2x + 2) / (4x)) == (x + 1) / (2x)
    @test cancel((x * y + x) / (y^2 - 1)) == x / (y - 1)
    @test cancel((x - 1) / (1 - x)) == -1
    @test cancel(1 / (x + 1) - 1 / (x - 1)) == -2 / (x^2 - 1)
    @test cancel((x / 2 + 1) / (x + 2)) == Sym(1 // 2)
    @test cancel(x * (x + 1)) == x^2 + x                   # polynomials come back expanded
    @test cancel((sin(x)^2 - 1) / (sin(x) + 1)) == sin(x) - 1
    # powers of one base, rational exponents: of one generator (x^(1/4) for x, x^(5/4), ...)
    @test cancel((x - 1) / (sqrt(x) - 1)) == sqrt(x) + 1
    @test cancel((x^(Sym(5)/4) + x^(Sym(9)/4)) / (x^2 + x)) == x^(Sym(1)/4)
    @test cancel((x^(Sym(1)/3) - 1) / (x - 1)) == 1 / (x^(Sym(2)/3) + x^(Sym(1)/3) + 1)
    @test cancel((x^(Sym(2)/3) - sqrt(x)) / x^(Sym(1)/6)) == sqrt(x) - x^(Sym(1)/3)
    @test cancel((y^(Sym(3)/2) - x^(Sym(3)/2)) / (sqrt(y) - sqrt(x))) == x + y + sqrt(x) * sqrt(y)
    @test cancel(sqrt(-x) / x) == sqrt(-x) / x              # different bases
    # the merged powers replaced as atoms, not inside others ((y/x)^(1/4), sqrt(x + 1))
    @syms w
    @test SymJ._replace_atoms(sqrt(x + 1) * x + (y / x)^(Sym(1) // 4) * x^2, Dict{Sym,Sym}(x => w^4)) ==
          sqrt(x + 1) * w^4 + (y / x)^(Sym(1) // 4) * w^8
    @test cancel((x^(Sym(5) // 4) + x * sqrt(x + 1)) / x) == x^(Sym(1) // 4) + sqrt(x + 1)
    @test SymJ.has(cancel((x - 1) / (x^(Sym(1) // 50000000000) - 1)), x^(Sym(1) // 50000000000))   # w^(5⋅10¹⁰): apart
    @test cancel(x / (x + 0.5)) == x / (x + 0.5)           # floats: unchanged
    @test cancel(Sym(3) / 6) == Sym(1 // 2)
    @test cancel(2) == Sym(2)

    # cancel never changes the value
    for e in ((x^3 - y^3) / (x - y) + 1 / (x + y), (x^2 * y - y) / (x * y + y) - x / (y + 1),
              (1 / x - 1 / y) / (x - y), ((x + 1)^3 - 1) / x)
        c = cancel(e)
        for (a, b) in ((2, 3), (-1 // 2, 5), (7, -4))
            @test e(x => a, y => b) == c(x => a, y => b)
        end
    end
    @test cancel((x^3 - y^3) / (x - y)) == x^2 + x * y + y^2
    @test cancel((1 / x - 1 / y) / (x - y)) == -1 / (x * y)
end

@testset "factor and apart" begin
    P1(e) = Poly(e, x)
    P3(e) = Poly(e, x, y, z)
    prodf(p, (u, fs)) = foldl((r, fm) -> r * fm.first^fm.second, fs; init = Poly(Sym(u), gens(p)...))
    @test factor(P1(x^4 - 1)) == (SymNumber(1), [P1(x + 1) => 1, P1(x - 1) => 1, P1(x^2 + 1) => 1])
    @test factor(P1(6x^2 + 5x + 1)) == (SymNumber(1), [P1(2x + 1) => 1, P1(3x + 1) => 1])
    @test factor(P1(2x^3 - 6x)) == (SymNumber(2), [P1(x) => 1, P1(x^2 - 3) => 1])
    @test factor(P1(-(x^2 + 1)^2 * (x - 3) / 4)) == (SymNumber(-1 // 4), [P1(x - 3) => 1, P1(x^2 + 1) => 2])
    @test length(factor(P1(x^5 - x - 1))[2]) == 1                 # irreducible
    @test length(factor(P1(x^4 + 1))[2]) == 1                     # irreducible over Q, splits mod every p
    @test Set(factor(P1(x^4 + 4))[2]) == Set([P1(x^2 - 2x + 2) => 1, P1(x^2 + 2x + 2) => 1])
    @test [degree(g) for (g, _) in factor(P1(x^60 - 1))[2]] == [1, 1, 2, 2, 2, 4, 4, 4, 8, 8, 8, 16]
    # 39 factors mod the prime chosen: the lattice path with many columns (φ(d) for d | 120)
    @test sort([degree(g) for (g, _) in factor(P1(x^120 - 1))[2]]) == [1, 1, 2, 2, 2, 4, 4, 4, 4, 8, 8, 8, 8, 16, 16, 32]
    @test length(factor(P1(prod(x - i for i in -15:15)))[2]) == 31
    big2 = P1((big(10)^20 * x^3 + 7x + big(3)^40) * (x^4 - big(2)^60 * x + 1))
    @test prodf(big2, factor(big2)) == big2 && length(factor(big2)[2]) == 2
    # Swinnerton-Dyer: irreducible of degree 16, many factors mod every prime
    s2, s3, s5, s7 = sqrt(Sym(2)), sqrt(Sym(3)), sqrt(Sym(5)), sqrt(Sym(7))
    sd = expand(prod(x + a + b + c + d for a in (s2, -s2), b in (s3, -s3), c in (s5, -s5), d in (s7, -s7)))
    @test length(factor(P1(sd))[2]) == 1
    # multivariate
    @test Set(factor(P3(x^2 * y^2 - 1))[2]) == Set([P3(x * y - 1) => 1, P3(x * y + 1) => 1])
    @test factor(P3(x^3 + y^3))[2] == [P3(x + y) => 1, P3(x^2 - x * y + y^2) => 1]
    @test factor(P3(x * y + x + y + 1))[2] == [P3(x + 1) => 1, P3(y + 1) => 1]
    @test length(factor(P3(x^6 - y^6))[2]) == 4
    @test factor(P3((x + y + z + 1)^2 * (x - y) * (x * y * z - 1)))[2] ==
          [P3(x - y) => 1, P3(x * y * z - 1) => 1, P3(x + y + z + 1) => 2]
    @test_throws ArgumentError factor(zero(P1(x)))
    # Hensel lifting and recombination in Int (small moduli) agree with BigInt
    let
        e = expand((x^5 + 3x + 7) * (x^7 - 2x^2 + 11) * (x^3 - x + 5))
        f = zeros(BigInt, 16)
        for (ev, c) in zip(exponent_vectors(P1(e)), coefficients(P1(e)))
            f[ev[1]+1] = big(SymJ._numerator(c))
        end
        p, mf = SymJ._choose_prime(f)
        bound = 2 * abs(f[end]) * big(2)^15 * (isqrt(sum(c -> c^2, f)) + 1)
        k, pk = 1, big(p)
        while pk <= bound
            k, pk = k + 1, pk * p
        end
        @test pk <= isqrt(typemax(Int) ÷ (4 * 16))      # (the Int path's condition)
        viaint = SymJ._recombine(f, SymJ._hensel_lift(SymJ._zmod(f, Int(pk)), mf, p, k), Int(pk))
        viabig = SymJ._recombine(f, SymJ._hensel_lift(SymJ._zmod(f, pk), mf, p, k), pk)
        @test length(viaint) == 3
        @test viaint == viabig
    end

    # EEZ: against Kronecker substitution (the reference) on random products
    w = Sym(:w)
    P4(e) = Poly(e, x, y, z, w)
    state4 = Ref(UInt64(77))
    rnd4(k) = (state4[] = state4[] * 6364136223846793005 + 1442695040888963407; Int((state4[] >> 33) % k))
    rp4() = P4(sum((rnd4(5) - 2) * x^rnd4(3) * y^rnd4(2) * z^rnd4(2) for _ in 1:3) + rnd4(3) + 1)
    for _ in 1:12
        p = rp4() * rp4() * rp4()
        _, sq = factor_squarefree(p)
        for (q, _) in sq
            act = [i for i in 1:4 if SymJ._deg_in_all(q, i) > 0]
            length(act) > 1 || continue
            @test Set(SymJ._factor_eez(q, act)) == Set(SymJ._factor_kronecker(q, act))
        end
    end
    # a point that splits an irreducible factor: recombination recovers the factors
    P2(e) = Poly(e, x, y)
    for (e, us, want) in ((x^2 - y, [P2(x - 2), P2(x + 2)], [x^2 - y]),
                          ((x^2 - y) * (x + y), [P2(x - 2), P2(x + 2), P2(x + 4)], [x + y, x^2 - y]))
        qs = SymJ._shift_var(P2(expand(e)), 2, 4)
        gs = [SymJ._shift_var(g, 2, -4) for g in SymJ._eez_split(qs, us, 1, [2])]
        @test Set(Sym.(gs)) == Set(want)
    end
    # van Hoeij recombination: the same factors as subset search, and the
    # Swinnerton-Dyer polynomials (irreducible, many factors mod every prime)
    densez(S) = (v = zeros(BigInt, degree(S) + 1);
                 for (e, c) in zip(exponent_vectors(S), coefficients(S)); v[e[1]+1] = big(SymJ._numerator(c)); end; v)
    function vh_vs_subsets(e)
        f = densez(P1(expand(e)))
        p, mf = SymJ._choose_prime(f)
        vh = SymJ._vanhoeij(f, mf, p)
        B = big(2)^(length(f) - 1) * (isqrt(sum(c -> c^2, f)) + 1)
        k, pk = 1, big(p)
        while pk <= 2 * abs(f[end]) * B; k += 1; pk *= p; end
        zs = SymJ._recombine(f, SymJ._hensel_lift(SymJ._zmod(f, pk), mf, p, k), pk)
        length(mf), vh, zs
    end
    for e in (prod(x - i for i in 1:12), prod(x^2 + i for i in 1:6), x^30 - 1,
              (x^4 - 10x^2 + 1) * (x^2 - 2) * (x - 1) * (x^3 - 2),
              (2x^2 + 3) * (3x^3 - x + 5) * (x^4 - 10x^2 + 1) * (5x - 1) * (x^2 - 2))  # not monic
        nmod, vh, zs = vh_vs_subsets(e)
        @test vh !== nothing && Set(vh) == Set(zs)
    end
    # the CLD bounds hold for the true factors: the coefficients of f G'/G
    let f = densez(P1(x^30 - 1)), Bc = SymJ._cld_bounds(f)
        for G in SymJ._zassenhaus(f)
            q = SymJ._zdivexact(f, G)
            cl = SymJ._zmul(q, BigInt[(i - 1) * G[i] for i in 2:length(G)])
            @test all(abs(c) <= b for (c, b) in zip(cl, Bc))
        end
    end
    # Cauchy's root bound, rounded up: 1 for x^n - 1 (Fujiwara's is 2), above the largest
    # root √2 + √3 + √5 + √7 ≈ 8.028 of the Swinnerton-Dyer polynomial
    let rb = e -> SymJ._root_bound(densez(P1(e))) / 2^SymJ._ROOT_BOUND_BITS
        @test 1 <= rb(x^24 - 1) < 1.01
        @test 8.028 <= rb(sd) < 16
    end
    @test SymJ._independent([BigInt[1, 2, 3], BigInt[0, 1, 1]])
    @test !SymJ._independent([BigInt[1, 2, 3], BigInt[2, 4, 6]])
    function swinnerton_dyer(k)
        S = x
        for q in (2, 3, 5, 7, 11)[1:k]
            r = sqrt(Sym(q))
            S = expand(expand(S(x => x + r)) * expand(S(x => x - r)))
        end
        P1(S)
    end
    for k in (4, 5)
        f = densez(swinnerton_dyer(k))
        p, mf = SymJ._choose_prime(f)
        k == 5 && @test length(mf) >= SymJ._VANHOEIJ_MIN_FACTORS  # the lattice path
        @test SymJ._vanhoeij(f, mf, p) == [f]                     # irreducible
    end
    @test length(factor(swinnerton_dyer(5))[2]) == 1

    # Wang's leading-coefficient distribution, at the point y = 0 where its test holds
    @test SymJ._wang_nondivisors(BigInt[2, 5], big(1), big(1)) == BigInt[2, 5]
    @test SymJ._wang_nondivisors(BigInt[3, 6], big(2), big(1)) === nothing   # 6 shares 2 and 3
    qw = P2(expand(((y + 2) * x + 1) * ((y + 5) * x^2 + 3)))
    gw = SymJ._eez_wang(qw, [P2(2x + 1), P2(5x^2 + 3)], 1, [2])
    @test gw !== nothing && Set(Sym.(gw)) == Set(expand.([(y + 2) * x + 1, (y + 5) * x^2 + 3]))
    # beyond Kronecker substitution's reach (image degree ~ 10*9*6*6)
    big4 = P4(expand((x^5 * y^3 + z^4 * w^2 - 7) * (x^4 - y^5 * z + w^3 + 2) * (x * y * z * w + 1)))
    @test_throws ArgumentError SymJ._factor_kronecker(big4, [1, 2, 3, 4])
    u4, f4 = factor(big4)
    @test prodf(big4, (u4, f4)) == big4 && length(f4) == 3
    # content in the main variable is factored separately
    @test Set(factor(P4((y^2 - 1) * (x * y + z)))[2]) == Set([P4(y - 1) => 1, P4(y + 1) => 1, P4(x * y + z) => 1])

    # random products: exact product, irreducible factors, right multiplicities
    state = Ref(UInt64(2024))
    rnd(k) = (state[] = state[] * 6364136223846793005 + 1442695040888963407; Int((state[] >> 33) % k))
    rp() = P3(sum((rnd(5) - 2) * x^rnd(3) * y^rnd(2) for _ in 1:3) + rnd(4) + 1)
    for _ in 1:12
        p = rp() * rp()^2 * rp()
        iszero(p) && continue
        u, fs = factor(p)
        @test prodf(p, (u, fs)) == p
        @test all(fm -> length(factor(fm.first)[2]) == 1 && sign(fm.first.coefs[1]) > 0, fs)
    end
    for _ in 1:12
        p = P1(sum((rnd(9) - 4) * x^i for i in 0:rnd(6)) + 1) * P1(sum((rnd(9) - 4) * x^i for i in 0:rnd(6)) + 1)
        iszero(p) && continue
        u, fs = factor(p)
        @test prodf(p, (u, fs)) == p
        @test all(fm -> length(factor(fm.first)[2]) == 1, fs)
    end

    # expressions
    @test factor(x^4 - 1) == (x + 1) * (x - 1) * (x^2 + 1)
    @test factor(x^2 * y^2 - 1) == (x * y + 1) * (x * y - 1)
    @test factor((x^2 - 1) / (x^2 + 2x + 1)) == (x - 1) / (x + 1)
    @test factor(sin(x)^2 - 1) == (sin(x) - 1) * (sin(x) + 1)
    @test factor(x / (x + 0.5)) == x / (x + 0.5)
    @test factor(Sym(12)) == 12          # a Julia integer's factor is Primes' (test/numbers.jl)

    # partial fractions
    @test apart(1 / (x^2 - 1)) == (1 // 2) / (x - 1) - (1 // 2) / (x + 1)
    @test apart((x^3 + 1) / (x^2 - 1)) == x + 1 / (x - 1)
    @test apart(1 / (x^3 + x)) == 1 / x - x / (x^2 + 1)
    @test apart((3x + 5) / (x + 1)^2) == 3 / (x + 1) + 2 / (x + 1)^2
    @test apart((2x^2 + 3) / (x^3 - 2)) == (2x^2 + 3) / (x^3 - 2)   # irreducible denominator
    @test apart(x^2 + 1) == x^2 + 1
    for e in (1 / ((x - 1)^2 * (x + 1)), (x^4 + 1) / (x^2 * (x^2 + 1)^2), 1 / (x^4 - 1),
              (x / 2 + 1) / (3x^2 - 3), (x^5 + 2) / ((x^2 + x + 1)^2 * (x - 2)^3 * x))
        @test cancel(apart(e) - e) == 0
    end
    # symbolic coefficients: over ℚ(params), with variables or parameters
    @parameters a b c
    @test apart(1 / (x^2 - a^2), x) == 1 / (2a * (x - a)) - 1 / (2a * (x + a))
    @test apart(1 / (x^2 + a), x) == 1 / (x^2 + a)                 # irreducible over ℚ(a)
    for e in (1 / ((x - a) * (x - b)), (x + 1) / ((x - a)^2 * (x + b)), x^3 / ((x - a) * (x - 1)),
              1 / (a * x * (x + b)), (x^2 + c) / ((x - a)^2 * (x^2 + b)), 1 / ((x - y) * (x + y)),
              (a * x + 1) / ((x - a) * (x^2 - b)), 1 / ((x - a) * (x - 2a) * (x - 3a)))
        r = apart(e, x)
        @test cancel(r - e) == 0
    end
    @test length(SymJ.arguments(apart(1 / ((x - a) * (x - b) * (x - c)), x))) == 3
    @test_throws ArgumentError apart(x / y)                         # two symbols: give x
end

@testset "Poly in a power of a symbol" begin
    @syms pf pg
    u = pg^2 * x^4 + 2pf * pg * x^2 + pf^2
    P = Poly(u, x^2)                                   # (an error: x^4 a coefficient depending on x^2; SymJOSR)
    @test degree(P) == 2
    @test coefficients(P) == [pg^2, 2pf * pg, pf^2]
    @test exponent_vectors(P) == [[2], [1], [0]]
    @test Sym(P) == u
    @test gens(P) == [x^2]
    @test P * P == Poly(expand(u^2), x^2)
    @test coefficients(Poly{Sym}(u, x^2)) == [pg^2, 2pf * pg, pf^2]
    @test coefficients(Poly(x^6 + 3x^3 + 1, x^3)) == [1, 3, 1]
    @test exponent_vectors(Poly(x^4 * y^2 + x^2 + y^4, x^2, y^2)) == [[2, 1], [1, 0], [0, 2]]
    @test exponent_vectors(Poly(x^4 * y + x^2, x^2, y)) == [[2, 1], [1, 0]]
    @test degree(Poly((x^2 + 1)^3, x^2)) == 3
    @test degree(Poly(x * (x^3 + x), x^2)) == 2        # (a polynomial in x^2 once expanded)
    @test degree(Poly(sin(x)^4 + 1, sin(x)^2)) == 2
    @test degree(Poly(Sym(5), x^2)) == 0
    @test degree(Poly(x^2 + 1, x^2)) == 1
    @test_throws ArgumentError Poly(x^3 + x^2, x^2)    # x^3 is no power of x^2
    @test_throws ArgumentError Poly(x^4 + sin(x), x^2)
    @test_throws ArgumentError Poly{Sym}(x^3 + x^2, x^2)
    # 1/x, sqrt(x), x^(3/2): the powers of x that are powers of the generator
    Q = Poly(1 / x^2 + 3 / x + 5, 1 / x)
    @test degree(Q) == 2
    @test coefficients(Q) == [1, 3, 5]
    @test gens(Q) == [1 / x]
    @test Sym(Q) == 1 / x^2 + 3 / x + 5
    @test Sym(Q * Q) == expand((1 / x^2 + 3 / x + 5)^2)
    @test coefficients(Poly(x + sqrt(x), sqrt(x))) == [1, 1]
    @test exponent_vectors(Poly(x^2 + 1, sqrt(x))) == [[4], [0]]
    @test coefficients(Poly((1 / x + 1)^3, 1 / x)) == [1, 3, 3, 1]        # expanded first
    @test coefficients(Poly(pg / x^3 + pf, 1 / x)) == [pg, pf]
    @test coefficients(Poly{Sym}(pg / x^3 + pf, 1 / x)) == [pg, pf]
    @test exponent_vectors(Poly(y / x + y^2 / x^2, 1 / x, y)) == [[2, 2], [1, 1]]
    @test degree(Poly(x^3 + x^(Sym(3) // 2), x^(Sym(3) // 2))) == 2
    @test degree(Poly(1 / x^4 + 1, x^-2)) == 2
    @test_throws ArgumentError Poly(x + 1 / x, 1 / x)                     # x is no power of 1/x
    @test_throws ArgumentError Poly(sin(x) / x, 1 / x)
    @test_throws ArgumentError Poly(x^(Sym(1) // 3) + x, sqrt(x))
end

@testset "ispolynomial" begin
    @syms pa pb pf()
    # the answer of the Poly constructor, without its error
    viaPoly(e, gs...) = try Poly(e, gs...); true catch err; err isa ArgumentError || rethrow(); false end
    yes = [(pa * x^2 + sin(pa), (x,)), (pa * x^4 + pb * x^2 + 1, (x^2,)), (x * (x^3 + x), (x^2,)), ((x + 1)^2 - 2x, (x^2,)),
           (sin(x)^2 + pa, (sin(x),)), (x^2 * y + y^3, (x, y)),
           (x^2 * y + y^3, (x,)), (2^(2x) + 2^x, (2^x,)), (exp(2x) + 1, (exp(x),)), (Sym(3), (x,)), (x, (x,)),
           ((x + pa)^3 / (pa + 1), (x,)), (x^2 + IM * x, (x,)), (sin(x)^4 + 1, (sin(x)^2,)), (x^4 * y^2 + y^4, (x^2, y^2)),
           (pa * pf(x)^2 + pf(x), (pf(x),)), (x^6, (x^3,))]
    no = [(x^2 + sin(x), (x,)), (x^3 + x^2, (x^2,)), (x + 1 / x, (x,)), (x + 1 / x, (1 / x,)), (sqrt(x) + x, (x,)),
          (sin(x)^2 + x, (sin(x),)), (x^y, (x,)), (exp(2x) + x, (exp(x),)), ((x + pa)^3 / (x + 1), (x,)), (sin(x)^3 + 1, (sin(x)^2,)),
          (x^4 * y^3 + y^4, (x^2, y^2)), (pf(x)^2 + x * pf(x), (pf(x),)), (abs(x) + x, (x,)), (x^-2, (x^2,)),
          # 1/x and sqrt(x) as generators
          (x + 1 / x, (1 / x,)), (1 / x^3 + 1, (x^-2,)), (sin(x) / x, (1 / x,)), (1 / x + y, (1 / x, 1 / y)),
          (x^(Sym(1) // 3) + x, (sqrt(x),)), (1 / (x + 1), (1 / x,)), (exp(x) / x, (1 / x,))]
    append!(yes, [(1 / x^2 + 1 / x, (1 / x,)), (sqrt(x) + x, (sqrt(x),)), (pa / x^3 + pb, (1 / x,)), (1 / x^4 + 1, (x^-2,)),
                  (x^3 + x^(Sym(3) // 2), (x^(Sym(3) // 2),)), (x^2 + 1, (sqrt(x),)), (sqrt(x) * (sqrt(x) + 1), (sqrt(x),)),
                  ((1 / x + 1)^3, (1 / x,)), (y / x + y^2 / x^2, (1 / x, y)), (1 / x + 1 / y^2, (1 / x, 1 / y)),
                  (1 / sqrt(x) + 1 / x, (1 / sqrt(x),)), (1 / pf(x)^2 + 1, (1 / pf(x),)), (x + 1 / x, (x, 1 / x)), (Sym(2), (1 / x,))])
    @test all(c -> SymJ.ispolynomial(c[1], c[2]...), yes)
    @test !any(c -> SymJ.ispolynomial(c[1], c[2]...), no)
    @test all(c -> viaPoly(c[1], c[2]...), yes)
    @test !any(c -> viaPoly(c[1], c[2]...), no)
    @test SymJ.ispolynomial(3, x)
    @test !SymJ.ispolynomial(x^2, Sym(2))
    @test_throws ArgumentError SymJ.ispolynomial(x^2)
end

@testset "factor in powers of a symbolic base, or with a sum as exponent" begin
    @syms c d f
    # any base, keyed by itself; a sum's exponent by its rational content (SymJOSR, RUBI
    # 2.3 #534)
    @test factor(f^(2d * x) + 2f^(d * x) + 1) == (f^(d * x) + 1)^2
    @test factor(exp(2x + 2c) + 2exp(x + c) + 1) == (exp(x + c) + 1)^2
    @test factor(f^(2d * x + 2c) + 2f^(d * x + c) + 1) == (f^(d * x + c) + 1)^2
    @test factor(f^(2x) - 1) == (f^x - 1) * (f^x + 1)
    @test factor(x^2 * f^(c + d * x) / (f^(2c + 2d * x) + 2f^(c + d * x) + 1)) == x^2 * f^(c + d * x) / (f^(c + d * x) + 1)^2
    # -c - d*x and c + d*x: one generator
    @test factor(f^(c + d * x) + f^(-c - d * x) + 2) == f^(-c - d * x) * (f^(c + d * x) + 1)^2
    @test factor(f^(2x + 2) - 1) == (f^(x + 1) - 1) * (f^(x + 1) + 1)
    @test factor(Sym(1 // 2)^(2x) - 1) == (Sym(1 // 2)^x - 1) * (Sym(1 // 2)^x + 1)
    @test factor(x^(2x) - 1) == (x^x - 1) * (x^x + 1)
    @test factor(f^x + 1) == f^x + 1
    @test factor(exp(2x) + 2exp(x) + 1) == (exp(x) + 1)^2
end

@testset "factor over a quadratic extension" begin
    s2 = sqrt(Sym(2))
    back(r, e) = iszero(expand(r - e))
    # ℚ(i)
    @test factor(x^2 + 1; extension = im) == (x + IM) * (x - IM)
    @test factor(x^2 + 1; extension = IM) == (x + IM) * (x - IM)
    @test factor(x^2 + y^2; extension = im) == (x - IM * y) * (x + IM * y)
    @test factor(2x^2 + 2; extension = im) == 2 * ((x + IM) * (x - IM))
    @test factor(x^4 + 4; extension = im) == (x + IM + 1) * (x + IM - 1) * (x - IM + 1) * (x - IM - 1)
    @test factor(x^4 + 1; extension = im) == (x^2 + IM) * (x^2 - IM)
    @test factor((x^2 + 1) / (x^2 + 4); extension = im) == (x + IM) * (x - IM) / ((x + 2IM) * (x - 2IM))
    # irreducible there: unchanged
    @test factor(x^2 - 2; extension = im) == x^2 - 2
    @test factor(x^2 + y^2 + z^2; extension = im) == x^2 + y^2 + z^2
    @test factor(x^3 - 1; extension = im) == (x - 1) * (x^2 + x + 1)
    # i among the coefficients
    @test factor(x^2 + 2IM * x - 1; extension = im) == (x + IM)^2
    @test factor(x^2 - 2IM; extension = im) == (x + IM + 1) * (x - IM - 1)
    @test factor(IM * x^2 + IM; extension = im) == IM * ((x + IM) * (x - IM))
    # the extension is asked for: without it i is a symbol of its own
    @test factor(x^2 + 2IM * x - 1) == x^2 + 2IM * x - 1
    e4 = expand((x + IM * y)^2 * (x - 2IM) * (3x + y + 1))                 # a factor free of y
    @test factor(e4; extension = im) == (3x + y + 1) * (x + IM * y)^2 * (x - 2IM)
    @test factor(x^2 + 1) == x^2 + 1                                       # no i: over ℚ
    @test factor(exp(IM * x)^2 - 1) == (exp(IM * x) - 1) * (exp(IM * x) + 1)   # i inside a function only
    # real quadratic extensions
    @test factor(x^2 - 2; extension = s2) == (x + s2) * (x - s2)
    @test factor(x^4 + 1; extension = s2) == (x^2 + s2 * x + 1) * (x^2 - s2 * x + 1)
    @test factor(x^4 - 4; extension = s2) == (x + s2) * (x - s2) * (x^2 + 2)
    r3 = factor(x^2 + x + 1; extension = sqrt(Sym(-3)))
    @test r3.kind == SymJ.MUL
    @test back(r3, x^2 + x + 1)
    # other atoms are variables
    @test factor(sin(x)^2 + 1; extension = im) == (sin(x) - IM) * (sin(x) + IM)
    # three variables, checked by expanding
    e3 = expand((x + IM * y + z) * (x - IM * y + z) * (x * z - 2IM))
    @test back(factor(e3; extension = im), e3)
    @test length(factor(e3; extension = im).args) == 3
    # five variables, three factors (the gcd over the extension from images modulo primes;
    # a remainder sequence took over a minute from three variables on)
    v5 = [Sym(Symbol(:u, i)) for i in 1:5]
    q5(k, c) = Sym(c) + IM * (c + 1) + sum((mod(c * j, 5) + 1) * v^k + IM * (mod(c + j, 3) + 1) * v * v5[mod1(j + 1, 5)] for (j, v) in enumerate(v5))
    e5 = expand(q5(2, 1) * q5(1, 2) * q5(2, 3))
    r5 = factor(e5; extension = im)
    @test count(a -> SymJ._hassymbol(a), r5.args) == 3
    @test back(r5, e5)
    # the roots of a polynomial that splits modulo a prime, and a rational number from
    # its residue
    @test sort(SymJ._roots_if_split([1, 0, 1], 13)) == [5, 8]                # x² + 1
    @test SymJ._roots_if_split([1, 0, 1], 7) === nothing
    @test sort(SymJ._roots_if_split([29, 0, 0, 1], 31)) == [4, 7, 20]        # x³ - 2
    @test SymJ._roots_if_split([5, 0, 0, 1], 7) === nothing                  # x³ - 2: irreducible mod 7
    @test SymJ._roots_if_split([1, 2, 1], 13) === nothing                    # (x + 1)²: a double root
    @test all(r -> mod(r^2 + 1, 2147483629) == 0, SymJ._roots_if_split([1, 0, 1], 2147483629))
    let V = [powermod(r, k, 31) for r in [4, 7, 20], k in 0:2]
        @test mod.(SymJ._vandermonde_inv([4, 7, 20], 31) * V, 31) == [1 0 0; 0 1 0; 0 0 1]
    end
    @test SymJ._rational_reconstruct(mod(big(22) * invmod(big(7), big(2147483629)), big(2147483629)), big(2147483629)) == 22 // 7
    @test SymJ._rational_reconstruct(big(5), big(7)) === nothing
    @test_throws ArgumentError factor(x^2 + 1; extension = x)
    @test_throws ArgumentError factor(x^2 + 1; extension = sqrt(x))
    @test_throws ArgumentError factor(x^2 + 1; extension = 2)
    @test factor(Sym(0); extension = im) == 0
    # a square root among the coefficients
    @test factor(x^2 - 2s2 * x + 2; extension = s2) == (x - s2)^2
    @test factor(x^2 - s2 * x - 4; extension = s2) == (x + s2) * (x - 2s2)
    @test factor(x^2 + s2 * x * y - 4y^2; extension = s2) == (x - s2 * y) * (x + 2s2 * y)
    @test factor(expand((x - s2)^2) / (x^2 - 2s2 * x * y + 2y^2); extension = s2) == (x - s2)^2 / (x - s2 * y)^2
    @test factor(x^2 - 2s2 * x + 2) == x^2 - 2s2 * x + 2     # (not without being asked)
    @test factor(x^2 - 2) == x^2 - 2                       # (no √2 in the coefficients)
    @test factor(sin(s2 * x)^2 - 1) == (sin(s2 * x) + 1) * (sin(s2 * x) - 1)
    @test factor(2x^2 - s2; extension = s2) == 2x^2 - s2   # (irreducible over ℚ(√2))
    # without the extension: over the rationals, each root a symbol
    s3 = sqrt(Sym(3))
    @test factor(expand((x - s2) * (x - s3))) == (x - s2) * (x - s3)
    @test factor(expand((x - s2) * (x - IM))) == (x - s2) * (x - IM)
    @test factor(x^2 - 2s2 * x + 2 + s3 * y) == x^2 - 2s2 * x + 2 + s3 * y
    # roots of rational numbers of any degree
    c2, z8, w3 = Sym(2)^(Sym(1) // 3), Sym(-1)^(Sym(1) // 4), Sym(-1)^(Sym(1) // 3)
    @test factor(x^3 - 2; extension = c2) == (x - c2) * (x^2 + c2 * x + c2^2)
    @test factor(x^3 - 2y^3; extension = c2) == (x - c2 * y) * (x^2 + c2 * x * y + c2^2 * y^2)
    @test factor(x^3 - 2; extension = c2^2) == (x - c2) * (x^2 + c2 * x + c2^2)        # the same field
    @test factor(x^3 - 2; extension = (c2,)) == (x - c2) * (x^2 + c2 * x + c2^2)
    @test factor(x^3 - 4; extension = c2) == (x - c2^2) * (x^2 + c2^2 * x + 2c2)
    @test factor(x^6 - 4; extension = c2) == (x + c2) * (x - c2) * (x^2 + c2 * x + c2^2) * (x^2 - c2 * x + c2^2)
    @test factor((x^3 - 2) / (x^3 - 16); extension = c2) == (x - c2) * (x^2 + c2 * x + c2^2) / ((x - 2c2) * (x^2 + 2c2 * x + 4c2^2))
    @test factor(x^3 - 2; extension = s2) == x^3 - 2
    @test factor(x^4 + 1; extension = z8) == (x + z8) * (x - z8) * (x + z8^3) * (x - z8^3)
    @test factor(x^2 + 1; extension = z8) == (x + IM) * (x - IM)                        # i = ζ₈²
    @test back(factor(x^2 - 2; extension = z8), x^2 - 2)                                # √2 = ζ₈ - ζ₈³
    @test length(factor(x^2 - 2; extension = z8).args) == 2
    r4 = Sym(2)^(Sym(1) // 4)
    @test factor(x^4 - 2; extension = r4) == (x + r4) * (x - r4) * (x^2 + s2)
    @test factor(x^2 + x + 1; extension = w3) == (x + w3) * (x - w3 + 1)                # (-1)^(1/3): t² - t + 1
    @test factor(x^3 + 1; extension = w3) == (x + 1) * (x - w3) * (x + w3 - 1)
    # 4^(1/3) is 2^(2/3), which the expression does not show
    @test factor(x^2 - Sym(4)^(Sym(1) // 3) * y^2; extension = c2) == (x - c2 * y) * (x + c2 * y)
    @test SymJ._rational_ratio(Sym(4)^(Sym(1) // 3), c2^2) == 1
    @test SymJ._rational_ratio(sqrt(Sym(8)), s2) == 2
    @test SymJ._rational_ratio(c2, s2) === nothing
    @test SymJ._rational_ratio(z8^3, z8) === nothing
    @test SymJ._extension_of(w3)[2] == SymNumber[SymNumber(1), SymNumber(-1), SymNumber(1)]
    @test SymJ._extension_of(sqrt(Sym(8)))[1] == s2
    # a cube root among the coefficients is a symbol unless asked for
    @test factor(expand((x - c2)^2)) == expand((x - c2)^2)
    @test factor(expand((x - c2)^2); extension = c2) == (x - c2)^2
    @test factor(expand((x - c2 * y) * (x + c2^2 * y + 1)); extension = c2) == (x - c2 * y) * (x + c2^2 * y + 1)
    @test factor(expand((x - z8)^2 * (y + z8^3)); extension = z8) == (x - z8)^2 * (y + z8^3)
    # a product of roots, as (-4)^(1/4) is stored: 1 + i
    @test N(subs(factor(x^4 + 4; extension = Sym(-4)^(Sym(1) // 4)), x => Sym(7) // 10)) ≈ 0.7^4 + 4
    @test length(factor(x^4 + 4; extension = Sym(-4)^(Sym(1) // 4)).args) == 4
    # a tuple or a vector of the numbers: the field of them all (a primitive element)
    @test factor(x^2 + 1; extension = (im,)) == (x + IM) * (x - IM)
    @test factor(x^2 - 2; extension = [s2]) == (x + s2) * (x - s2)
    @test factor(x^2 + 1; extension = (im, IM)) == (x + IM) * (x - IM)
    @test factor(x^2 + 1; extension = ()) == x^2 + 1
    @test factor((x^2 - 2) * (x^2 + 1); extension = (s2, im)) == (x + IM) * (x - IM) * (x + s2) * (x - s2)
    @test factor(x^4 - 2x^2 + 9; extension = (s2, im)) == (x + IM + s2) * (x + IM - s2) * (x - IM + s2) * (x - IM - s2)
    @test factor(x^4 - 10x^2 + 1; extension = (s2, s3)) == (x + s2 + s3) * (x + s2 - s3) * (x - s2 + s3) * (x - s2 - s3)
    @test factor(x^4 - 10x^2 + 1; extension = [s3, s2]) == (x + s2 + s3) * (x + s2 - s3) * (x - s2 + s3) * (x - s2 - s3)
    @test factor(x^2 - 6; extension = (s2, s3)) == (x + s2 * s3) * (x - s2 * s3)
    @test factor(x^2 - 2s2 * x * y + 2y^2 - 3; extension = (s2, s3)) == (x - s2 * y + s3) * (x - s2 * y - s3)
    @test factor(expand((x - s2 * y + IM) * (x + s2 * IM * y - 1)); extension = (s2, im)) == (x - s2 * y + IM) * (x + s2 * IM * y - 1)
    @test factor(expand((x - s2 * y + IM) * (x + s2 * IM * y - 1))) == expand((x - s2 * y + IM) * (x + s2 * IM * y - 1))   # (not asked for)
    r8 = factor(x^4 + 1; extension = (s2, im))                               # the eighth roots of unity
    @test length(r8.args) == 4
    @test N(subs(r8, x => Sym(7) // 10)) ≈ 0.7^4 + 1
    # the splitting field of x³ - 2, and a number already in the field
    r3 = factor(x^3 - 2; extension = (c2, w3))
    @test count(a -> SymJ._hassymbol(a), r3.args) == 3
    @test N(subs(r3, x => Sym(7) // 10)) ≈ 0.7^3 - 2
    @test factor(x^2 - 2; extension = (r4, s2)) == (x + s2) * (x - s2)
    @test factor(x^4 - 2; extension = (r4, im)) == (x + r4) * (x - r4) * (x + IM * r4) * (x - IM * r4)
    # three square roots: degree 8
    s5 = sqrt(Sym(5))
    r5 = factor(x^8 - 40x^6 + 352x^4 - 960x^2 + 576; extension = (s2, s3, s5))
    @test length(r5.args) == 8
    @test x + s2 + s3 + s5 in r5.args
    F = SymJ._field_of(Any[s2, IM])
    @test length(F.m) == 5
    @test length(F.basis) == 4
    @test SymJ._field_of(Any[r4, s2]).m == SymJ._field_of(Any[r4]).m          # √2 is in ℚ(2^(1/4))
    @test_throws ArgumentError factor(x^2 + 1; extension = (s2, x))
end

@testset "gcd and cancel over an extension" begin
    s2, s3, c2 = sqrt(Sym(2)), sqrt(Sym(3)), Sym(2)^(Sym(1) // 3)
    @test gcd(x^2 + 1, x^3 + IM; extension = im) == x - IM
    @test gcd(x^2 - 2, x^2 - 2s2 * x + 2; extension = s2) == x - s2
    @test gcd(x^2 + y^2, x^3 + IM * y^3; extension = im) == x - IM * y
    @test gcd(x^3 - 2, x^2 - c2^2; extension = c2) == x - c2
    @test gcd(x^4 - 10x^2 + 1, x^2 - 2s2 * x - 1; extension = (s2, s3)) == x^2 - 2s2 * x - 1
    @test gcd(x^2 - 2, x^2 - 3; extension = (s2, s3)) == 1
    @test gcd(x^2 - 2, x^2 - 2s2 * x + 2; extension = im) == 1          # (√2 a symbol there)
    @test gcd(Sym(0), x^2 + 1; extension = im) == x^2 + 1
    @test gcd(2x^2 + 2, 4x - 4IM; extension = im) == x - IM              # primitive
    @test gcd(sin(x)^2 + 1, sin(x) + IM; extension = im) == sin(x) + IM
    @test gcd(x^2 + 1, x^3 + IM, x - IM; extension = im) == x - IM       # three arguments
    @test gcd(x^2 - 1, x - 1) == x - 1                                   # unchanged
    @test_throws ArgumentError gcd(x^2 + 1, x; extension = x)
    @test_throws SymJ.TimeLimitExceeded gcd(x^2 + 1, x^3 + IM; extension = im, maxtime = 0)
    # lcm
    @test lcm(x^2 + 1, x^3 + IM; extension = im) == x^4 + IM * x^3 + IM * x - 1
    @test lcm(x^2 - 2, x^2 - 2s2 * x + 2; extension = s2) == x^3 - s2 * x^2 - 2x + 2s2
    @test lcm(x - IM * y, x + IM * y; extension = im) == x^2 + y^2
    @test lcm(2x^2 + 2, 4x - 4IM; extension = im) == x^2 + 1              # primitive
    @test lcm(x^2 + 1, x^3 + IM, x - IM; extension = im) == x^4 + IM * x^3 + IM * x - 1
    @test lcm(Sym(0), x; extension = im) == 0
    @test lcm(x^2 - 1, x - 1) == x^2 - 1                                  # unchanged

    # roots of rational numbers in the coefficients: adjoined without `extension` (the
    # gcd over the coefficients' field; SymJOSR's PolyGCD)
    @test gcd(expand((x + s2) * (x - 1)), expand((x + s2) * (x + 3))) == x + s2
    @test lcm(expand((x + s2) * (x - 1)), expand((x + s2) * (x + 3))) == expand((x + s2) * (x - 1) * (x + 3))
    @test gcd(x^2 - 2, x - s2) == x - s2
    @test gcd(x^3 - 2, x - c2) == x - c2
    c12, w = Sym(12)^(Sym(1) // 3), Sym(-1)^(Sym(1) // 3)
    p1, p2 = 108x^2 + 324c12 * x + 648, 108x^2 - 324w * c12 * x + 648
    @test gcd(p1, p2) == 1
    @test gcd(expand(p1 * (x + 1)), expand(p2 * (x + 1))) == x + 1
    @test gcd(expand((x + y) * (x - 1)), expand((x + y) * (x + 3))) == x + y      # a symbol: as before
    @test_throws ArgumentError gcd(sin(x) + s2, x)                                # another atom: as before

    @test cancel((x^2 + 1) / (x^3 + IM); extension = im) == (x + IM) / (x^2 + IM * x - 1)
    @test cancel((x^2 + 1) / (x - IM); extension = im) == x + IM
    @test cancel((x^3 - 2) / (x^2 - c2^2); extension = c2) == (x^2 + c2 * x + c2^2) / (x + c2)
    @test cancel((x^2 - 2) / (x^2 - 2s2 * x + 2); extension = s2) == (x + s2) / (x - s2)
    @test cancel((x^4 - 10x^2 + 1) / (x^2 - 2s2 * x - 1); extension = (s2, s3)) == x^2 + 2s2 * x - 1
    @test cancel((x^2 + y^2) / (2x + 2IM * y); extension = im) == x / 2 - IM * y / 2
    @test cancel(1 / (x * IM + 1) + 1 / (x - IM); extension = im) == (1 - IM) / (x - IM)
    # the denominator's leading coefficient made rational
    @test cancel((x^2 + 1) / (IM * x^2 + 3x - 2IM); extension = im) == (1 - IM * x) / (x - 2IM)
    # the integer content shared out
    @test cancel((x^2 / 2 + 1) / (3x^2 + 6IM * x - 3); extension = im) == (x^2 + 2) / (6x^2 + 12IM * x - 6)
    @test cancel((x^2 - 1) / (x + 1); extension = im) == x - 1
    @test cancel((x^2 + 1) / (x^2 + 4); extension = im) == (x^2 + 1) / (x^2 + 4)
    @test cancel(Sym(0); extension = im) == 0
    @test cancel(3; extension = im) == 3
    @test cancel((x^2 + 1) / (x^3 + IM)) == (x^2 + 1) / (x^3 + IM)      # not asked for
    @test cancel((x^2 + 1) / (x^3 + IM); extension = im, maxtime = 0) == (x^2 + 1) / (x^3 + IM)
end

@testset "apart over an extension" begin
    s2, s3, c2 = sqrt(Sym(2)), sqrt(Sym(3)), Sym(2)^(Sym(1) // 3)
    at(e) = N(subs(e, x => Sym(7) // 10))
    @test apart(1 / (x^2 + 1); extension = im) == IM / (x + IM) / 2 - IM / (x - IM) / 2
    @test apart(1 / (x^2 + 1), x; extension = im) == IM / (x + IM) / 2 - IM / (x - IM) / 2
    @test apart(1 / (x^2 + 1)) == 1 / (x^2 + 1)                              # not asked for
    @test apart(1 / (x^2 - 2); extension = s2) == s2 / (x - s2) / 4 - s2 / (x + s2) / 4
    @test apart(x^3 / (x^2 + 1); extension = im) == x - 1 / (x + IM) / 2 - 1 / (x - IM) / 2
    @test apart(1 / (x^2 + 1)^2; extension = im) ==
          IM / (x + IM) / 4 - IM / (x - IM) / 4 - 1 / (x + IM)^2 / 4 - 1 / (x - IM)^2 / 4
    @test apart(1 / ((x - IM) * (x + 2)); extension = im) == (2 - IM) / 5 / (x - IM) + (IM - 2) / 5 / (x + 2)
    @test apart(1 / (x^4 + 1); extension = s2) ==
          (1 // 2 - s2 * x / 4) / (x^2 - s2 * x + 1) + (1 // 2 + s2 * x / 4) / (x^2 + s2 * x + 1)
    # a cube root: a linear and a quadratic denominator
    r3 = apart(1 / (x^3 - 2); extension = c2)
    @test length(r3.args) == 2
    @test at(r3) ≈ 1 / (0.7^3 - 2)
    # several numbers: four linear denominators
    r4 = apart(1 / (x^4 - 10x^2 + 1); extension = (s2, s3))
    @test length(r4.args) == 4
    @test at(r4) ≈ 1 / (0.7^4 - 10 * 0.7^2 + 1)
    r8 = apart(1 / (x^4 + 1); extension = (s2, im))
    @test length(r8.args) == 4
    @test at(r8) ≈ 1 / (0.7^4 + 1)
    # nothing to split, a polynomial, a common factor, a denominator's leading coefficient i
    @test apart(1 / (x^2 - 1); extension = im) == 1 / (x - 1) / 2 - 1 / (x + 1) / 2
    @test apart(x^2 + 1; extension = im) == x^2 + 1
    @test apart((x^2 + 1) / (x - IM); extension = im) == x + IM
    @test apart(1 / (IM * x^2 + 2x - IM); extension = im) == -IM / (x - IM)^2
    @test apart(3; extension = im) == 3
    # a factor over ℚ(i) shared by two factors that are coprime over ℚ, with and without the
    # extension ("not coprime", and DivisionByZero): i x + 1 divides x² + 1
    let c = Sym(:c), d = Sym(:d)
        @test apart(1 / ((IM * x + 1) * (x^2 + 1))) == IM / (x + IM) / 4 - IM / (x - IM) / 4 - 1 / (x - IM)^2 / 2
        for e in (1 / ((IM * x + 1) * (x^2 + 1)), 1 / ((IM * x + 1)^2 * (x^2 + 1)), 1 / ((IM * c * x + 1)^3 * (c^2 * x^2 + 1)),
                  1 / ((IM * c * d * x + d)^2 * (c^2 * x^2 + 1)), x / ((x - IM) * (x^2 + 1)^2), 1 / ((IM * c * d * x + d)^3 * x^2))
            r = apart(e, x)
            @test r == apart(e, x; extension = im)
            @test r.kind == SymJ.ADD && iszero(simplify(r - e))
            # every denominator a power of a factor linear in x
            @test all(r.args) do t
                D = numer_denom(t)[2]
                fs = D.kind == SymJ.MUL ? D.args : D.kind == SymJ.POW ? D.args[1:1] : [D]
                all(f -> !has(diff(f, x), x), fs)
            end
        end
        @test factor((IM * x + 1) * (x^2 + 1); extension = im) == factor(expand((IM * x + 1) * (x^2 + 1)); extension = im)
    end
    # other symbols among the coefficients: parameters, as without extension
    pt = (x => Sym(7) // 10, y => Sym(3) // 10, z => Sym(11) // 10)
    same(r, e) = N(subs(r, pt...)) ≈ N(subs(e, pt...))
    @test apart(1 / (x^2 + y^2), x; extension = im) == IM / (x + IM * y) / (2y) - IM / (x - IM * y) / (2y)
    @test apart(x^3 / (x^2 + y^2), x; extension = im) == x - y^2 / (x - IM * y) / 2 - y^2 / (x + IM * y) / 2
    @test apart(y / (x^2 + 1), x; extension = im) == IM * y / (x + IM) / 2 - IM * y / (x - IM) / 2
    @test apart(1 / (y^2 + 1), x; extension = im) == 1 / (y^2 + 1)
    for (e, k) in ((1 / ((x - y * IM) * (x - z)), 2), (1 / (x^2 - 2y^2), 2), (1 / (x^2 + y^2)^2, 4), ((x + z) / (y * x^2 + y), 2),
                   (1 / ((x^2 + y^2) * (x^2 + z^2)), 4))
        r = apart(e, x; extension = occursin("sqrt", string(e)) || e == 1 / (x^2 - 2y^2) ? s2 : im)
        @test length(r.args) == k
        @test same(r, e)
    end
    r3 = apart(1 / (x^3 - 2y^3), x; extension = c2)
    @test length(r3.args) == 2
    @test same(r3, 1 / (x^3 - 2y^3))
    r4 = apart(1 / (x^4 - 10y^2 * x^2 + y^4), x; extension = (s2, s3))
    @test length(r4.args) == 4
    @test same(r4, 1 / (x^4 - 10y^2 * x^2 + y^4))
    # fractions over K[y]: pseudo-division, lowest terms, the inverse modulo a polynomial
    Ey = SymJ._Ext([x, y, z], SymNumber[SymNumber(1), SymNumber(0), SymNumber(1)])      # z for i
    py(e) = SymJ._kred(Ey, Poly{SymNumber}(expand(e), Ey.G))
    μ, q0, r0 = SymJ._kpdivrem(Ey, py(x^3 + y), py(y * x + z))
    @test SymJ._kmul(Ey, μ, py(x^3 + y)) == SymJ._kmul(Ey, q0, py(y * x + z)) + r0
    @test SymJ.degree(r0, x) == 0
    @test SymJ._kfrac(Ey, py((y + z) * x), py(y^2 + 1)) == (py(x), py(y - z))
    iv = SymJ._kfinvmod(Ey, (py(x + z * y), py(1)), (py(x^2 + 1), py(1)))
    @test SymJ._kfdivrem(Ey, SymJ._kfmul(Ey, iv, (py(x + z * y), py(1))), (py(x^2 + 1), py(1)))[2] == (py(1), py(1))
    # division with remainder and inverses modulo a polynomial over K
    E = SymJ._Ext([x, y], SymNumber[SymNumber(1), SymNumber(0), SymNumber(1)])      # y for i
    pk(e) = SymJ._kred(E, Poly{SymNumber}(expand(e), E.G))
    q, r = SymJ._kdivrem(E, pk(x^3 + y * x + 1), pk(y * x + 2))
    @test SymJ._kmul(E, q, pk(y * x + 2)) + r == pk(x^3 + y * x + 1)
    @test SymJ.degree(r, x) == 0
    v = SymJ._kinvmod(E, pk(x + y), pk(x^2 + 2))
    @test SymJ._kdivrem(E, SymJ._kmul(E, v, pk(x + y)), pk(x^2 + 2))[2] == one(v)
    @test_throws ArgumentError SymJ._kinvmod(E, pk(x - y), pk(x^2 + 1))
end

@testset "apart: related radicals taken as the extension" begin
    # (roots of numbers in the coefficients that are related split over the field they
    # generate, without `extension`; unrelated ones stay parameters)
    k, r, s2, s3 = Sym(12)^(Sym(1) // 3), Sym(-1)^(Sym(1) // 3), sqrt(Sym(2)), sqrt(Sym(3))
    at(e, t) = N(subs(e, x => t, y => 2))
    terms(e) = e.kind == ADD ? length(e.args) + !iszero(e.num) : 1
    u1 = 1 / ((x + k) * (x + k^2))
    @test terms(apart(u1, x)) == 2
    @test at(apart(u1, x), 0.3) ≈ at(u1, 0.3)
    u2 = 1 / ((x + k) * (x - r * k))
    @test terms(apart(u2, x)) == 2
    @test at(apart(u2, x), 1.7) ≈ at(u2, 1.7)
    # SymJOSR 1.3.1 #146: RUBI's three quadratics of x^6 + 18x^4 + 324x^3 + 108x^2 + 216
    u3 = x^2 / ((x^2 + 3k * x + 6) * (x^2 - 3r * k * x + 6) * (x^2 + 3r^2 * k * x + 6))
    @test terms(apart(u3, x)) == 3
    @test at(apart(u3, x), -2.2) ≈ at(u3, -2.2)
    u4 = 1 / ((x + s2) * (x + s3))                # √6 in the expanded denominator
    @test terms(apart(u4, x)) == 2
    @test at(apart(u4, x), 0.3) ≈ at(u4, 0.3)
    u5 = 1 / ((x + s2) * (x + Sym(2)^(Sym(1) // 3)))
    @test terms(apart(u5, x)) == 2
    @test at(apart(u5, x), 0.3) ≈ at(u5, 0.3)
    u6 = 1 / ((x + y * k) * (x + k^2))            # with a symbol as well
    @test terms(apart(u6, x)) == 2
    @test at(apart(u6, x), 0.3) ≈ at(u6, 0.3)
    u7 = 1 / ((x + k)^2 * (x + k^2))
    @test terms(apart(u7, x)) == 3
    @test at(apart(u7, x), 1.7) ≈ at(u7, 1.7)
    # unrelated roots (coprime bases): parameters, as before; bases with a common prime
    # are taken as related, which may be more than needed (12^(1/3) and √2 are not) but is
    # never wrong
    @test SymJ._related_radicals(Set([Sym(3)^(Sym(1) // 3), s2])) === nothing
    @test SymJ._related_radicals(Set([k, s2])) == Any[s2, k]
    @test SymJ._related_radicals(Set([k, k^2])) == Any[k]
    @test SymJ._related_radicals(Set([s2, Sym(2)^(Sym(1) // 3)])) == Any[Sym(2)^(Sym(1) // 6)]
    @test terms(apart(1 / ((x + k) * (x + s2)), x)) == 2
end

@testset "RootOf" begin
    @syms ra
    p5 = x^5 - x - 1
    rs = [SymJ.RootOf(p5, x, k) for k in 1:5]
    # the real root first, then the others by real part, the negative imaginary part first
    @test N(rs[1]) ≈ 1.1673039782614187
    @test N(rs[2]) ≈ -0.7648844336005848 - 0.35247154603172626im
    @test N(rs[3]) ≈ conj(N(rs[2]))
    @test real(N(rs[4])) ≈ 0.18123244446987538
    @test imag(N(rs[4])) < 0 < imag(N(rs[5]))
    @test all(r -> abs(N(subs(p5, x => r))) < 1e-12, rs)
    @test allunique(rs)
    @test string(rs[1]) == "RootOf(_Z^5 - _Z - 1, 1)"
    @test SymJ.evalf(rs[1], BigFloat) ≈ big"1.167303978261418684256045899854842180720560371525489039140082449275651903429536"
    # the value follows the precision asked for (N raises it to decide a zero)
    @test setprecision(() -> abs(SymJ.evalf(rs[2]^5 - rs[2] - 1, BigFloat)) < big(2.0)^-1900, BigFloat, 2000)
    @test iszero(N(rs[1]^5 - rs[1] - 1))
    @test isempty(SymJ.free_symbols(rs[1]))
    @test diff(rs[1] * x^2, x) == 2 * rs[1] * x
    @test N(rs[1] + sqrt(Sym(2))) ≈ 1.1673039782614187 + sqrt(2)
    # against the minimal polynomial: equal roots are equal, whatever polynomial named them
    @test SymJ.RootOf(p5 * (x - 2), x, 1) == rs[1]
    @test SymJ.RootOf(p5 * (x - 2), x, 2) == 2
    @test SymJ.RootOf(3 * p5 / 7, x, 1) == rs[1]
    @test SymJ.RootOf((x - 1)^2 * (x^3 - 2), x, 2) == 1                  # a double root counts twice
    @test SymJ.RootOf((x - 1)^2 * (x^3 - 2), x, 3) == SymJ.RootOf(x^3 - 2, x, 1)
    @test SymJ.minimal_polynomial(rs[2], x) == p5
    # rational and quadratic roots in closed form
    @test SymJ.RootOf(2x - 3, x, 1) == Sym(3) // 2
    @test SymJ.RootOf(x^2 - 2, x, 1) == -sqrt(Sym(2))
    @test SymJ.RootOf(x^2 - 2, x, 2) == sqrt(Sym(2))
    @test SymJ.RootOf(x^2 + 1, x, 1) == -IM
    @test N(SymJ.RootOf(x^3 - 2, x, 1)) ≈ cbrt(2)
    @test_throws ArgumentError SymJ.RootOf(p5, x, 6)
    @test_throws ArgumentError SymJ.RootOf(p5, x, 0)
    @test_throws ArgumentError SymJ.RootOf(sin(x), x, 1)
    @test_throws ArgumentError SymJ.RootOf(ra * x^3 + 1, x, 1)          # an index needs numbers
    # some root: no value, symbols allowed
    u = SymJ.RootOf(x^3 + ra * x + 1, x)
    @test string(u) == "RootOf(_Z^3 + _Z*ra + 1)"
    @test SymJ.free_symbols(u) == [ra]
    @test subs(u, ra => 2) == SymJ.RootOf(x^3 + 2x + 1, x)
    @test SymJ.RootOf(2x - 3, x) == Sym(3) // 2
    @test SymJ.RootOf(-2 * p5, x) == SymJ.RootOf(p5, x)
    @test SymJ.RootOf(p5, x) != rs[1]
    @test_throws Exception N(SymJ.RootOf(p5, x))
    @test SymJ.minimal_polynomial(SymJ.RootOf(p5, x), x) == p5
    @test_throws ArgumentError SymJ.minimal_polynomial(SymJ.RootOf(p5 * (x^3 - 2), x), x)

    # as an extension
    r1, v = rs[1], SymJ.RootOf(p5, x)
    @test factor(p5; extension = r1) == (x - r1) * (x^4 + r1 * x^3 + r1^2 * x^2 + r1^3 * x + r1^4 - 1)
    @test factor(p5; extension = v) == (x - v) * (x^4 + v * x^3 + v^2 * x^2 + v^3 * x + v^4 - 1)
    @test x - r1 * y in factor(x^5 - y^4 * x - y^5; extension = r1).args      # (in, not a position: the order is by hash)
    @test factor(expand((x - r1) * (x + r1^2 + 1)); extension = r1) == (x - r1) * (x + r1^2 + 1)
    @test factor(x^5 - x - 1 + r1 - r1) == p5                                            # not asked for
    @test x - rs[2] in factor(p5; extension = rs[2]).args
    @test gcd(p5, x^2 - 2r1 * x + r1^2; extension = r1) == x - r1
    @test cancel(p5 / (x - r1); extension = r1) == x^4 + r1 * x^3 + r1^2 * x^2 + r1^3 * x + r1^4 - 1
    ap = apart(1 / ((x - r1) * (x + 1)); extension = r1)
    @test length(ap.args) == 2
    @test N(subs(ap, x => Sym(7) // 10)) ≈ 1 / ((0.7 - N(r1)) * 1.7)
    f2 = factor(p5 * (x^2 - 2); extension = (r1, sqrt(Sym(2))))
    @test x - r1 in f2.args
    @test x - sqrt(Sym(2)) in f2.args
    @test_throws ArgumentError factor(p5; extension = SymJ.RootOf(p5 * (x^3 - 2), x))     # not irreducible
    @test_throws ArgumentError factor(p5; extension = (v, im))                           # some root, with others
    @test_throws ArgumentError factor(p5; extension = u)                                 # symbols in the polynomial
    # powers from the degree on are reduced by the polynomial, in expand and in simplify
    @test expand(rs[1]^5) == rs[1] + 1
    @test expand(rs[1]^5 - rs[1] - 1) == 0
    @test expand((rs[1] + 1)^6) == 15rs[1]^4 + 20rs[1]^3 + 16rs[1]^2 + 13rs[1] + 7
    @test expand(x * rs[2]^6) == x * rs[2]^2 + x * rs[2]
    @test expand(sin(rs[1]^6)) == sin(rs[1]^2 + rs[1])
    @test N(expand(rs[1]^300)) ≈ N(rs[1])^300 rtol = 1e-9
    @test rs[1]^5 != rs[1] + 1                              # not on construction
    @test expand(rs[1]^-2) == rs[1]^-2                      # an inverse is left by expand
    @test simplify(rs[1]^7 * (rs[1] - 1)) == rs[1]^4 - rs[1]^2
    @test simplify(x + rs[1]^8 - rs[1]^7) == x + rs[1]^4 - rs[1]^2
    @test simplify(rs[1]^4 - 1 - 1 / rs[1]) == 0
    @test simplify(1 / rs[1]) == 1 / rs[1]                  # the smaller form
    # some root: by its polynomial, the coefficients with symbols too
    @test expand(SymJ.RootOf(p5, x)^7) == SymJ.RootOf(p5, x)^3 + SymJ.RootOf(p5, x)^2
    let q = SymJ.RootOf(x^2 - ra, x)
        @test expand(q^5 + q^2) == ra^2 * q + ra
    end
    # two roots: each by its own polynomial
    let s3 = SymJ.RootOf(x^3 - 2, x, 1)
        @test expand(s3^4 * rs[1]^5) == 2 * s3 * rs[1] + 2 * s3
    end

    # all values of some root: every root, in the order of the index
    @test SymJ.allvalues(SymJ.RootOf(p5, x)) == rs
    @test SymJ.allvalues(SymJ.RootOf(x^2 - 2, x)) == [-sqrt(Sym(2)), sqrt(Sym(2))]
    @test SymJ.allvalues(SymJ.RootOf(x^2 - 2, x) + 1) == [1 - sqrt(Sym(2)), 1 + sqrt(Sym(2))]
    @test SymJ.allvalues(x * SymJ.RootOf(p5, x)) == [x * r for r in rs]
    @test SymJ.allvalues(SymJ.RootOf((x - 1)^2 * (x^3 - 2), x)) == [SymJ.RootOf((x - 1)^2 * (x^3 - 2), x, k) for k in 1:5]
    @test SymJ.allvalues(SymJ.RootOf((x - 1)^2 * (x^3 - 2), x))[1:2] == [1, 1]   # a double root twice
    @test SymJ.allvalues(x + 1) == [x + 1]                                     # no root: itself
    @test SymJ.allvalues(rs[2]) == [rs[2]]                                     # a root by its index is one value
    @test SymJ.allvalues(3) == [3]
    # several roots: each combination, the first root changing slowest
    let v2 = SymJ.RootOf(x^2 - 2, x), v3 = SymJ.RootOf(x^2 - 3, x)
        s2, s3 = sqrt(Sym(2)), sqrt(Sym(3))
        a, b = sort([v2, v3]; lt = SymJ._lt)
        av = [SymJ.RootOf(SymJ.minimal_polynomial(a, x), x, k) for k in 1:2]
        bv = [SymJ.RootOf(SymJ.minimal_polynomial(b, x), x, k) for k in 1:2]
        @test SymJ.allvalues(v2 + v3) == [av[1] + bv[1], av[1] + bv[2], av[2] + bv[1], av[2] + bv[2]]
        @test length(SymJ.allvalues(v2 * v3 + v2)) == 4
        @test SymJ.allvalues(v2 + v2) == [-2s2, 2s2]                             # one root, twice
    end
    @test_throws ArgumentError SymJ.allvalues(SymJ.RootOf(x^3 + ra * x + 1, x))    # no order
end

@testset "factor over an extension of any degree (the coefficient domain)" begin
    # K = ℚ(α) by α's minimal polynomial (its coefficients, the constant first); no
    # notation reaches the degrees above 2 yet, so the domain is built directly
    @syms ft
    num(v) = SymNumber[SymNumber(c) for c in v]
    pol(E, e) = SymJ._kred(E, Poly{SymNumber}(expand(e), E.G))
    # the multiplicities of e's factors over K, and the factors (their product checked)
    function fac(E, e)
        f = pol(E, e)
        u, fs = SymJ._kfactor_pieces(E, f)
        back = foldl((r, fm) -> SymJ._kmul(E, r, fm.first^fm.second), fs; init = u)
        back == f || error("the factors' product is not $e")
        sort([fm.second for fm in fs]), Set(first.(fs))
    end
    # a quadratic by the general arithmetic agrees with the arithmetic by conjugates
    for d in (-1, 2)
        Ec = SymJ._Ext([x, y, ft], num([-d, 0, 1]))
        Eg = SymJ._Ext([x, y, ft], num([-d, 0, 1]); conj = false)
        @test Ec.conj
        @test !Eg.conj
        for e in (x^2 - d * y^2, (x^2 - d)^2 * (x + 1), x^4 - d^2, x^2 + x + 1)
            @test fac(Ec, e) == fac(Eg, e)
        end
        c = pol(Eg, 3 + 2ft)
        @test SymJ._kmul(Eg, c, SymJ._kinv(Eg, c)) == one(c)
    end
    E = SymJ._Ext([x, y, ft], num([-2, 0, 0, 1]))                # ℚ(∛2)
    c = pol(E, 1 + ft + 3ft^2)
    @test SymJ._kmul(E, c, SymJ._kinv(E, c)) == one(c)
    @test fac(E, x^3 - 2)[1] == [1, 1]                           # (x - α)(x² + αx + α²)
    @test pol(E, x - ft) in fac(E, x^3 - 2)[2]
    @test fac(E, x^3 - 2y^3)[1] == [1, 1]
    @test fac(E, x^2 - 2)[1] == [1]
    @test fac(E, x^6 - 4)[1] == [1, 1, 1, 1]
    @test fac(E, (x^3 - 2y^3)^2 * (x + 1))[1] == [1, 2, 2]
    a, b = pol(E, (x + ft * y) * (x^2 - ft)), pol(E, (x + ft * y) * (y + ft^2))
    @test SymJ._kgcd(E, a, b) == SymJ._knormal(E, pol(E, x + ft * y))
    @test SymJ._kdivides(E, a, pol(E, 2x + 2ft * y))[1]
    @test !SymJ._kdivides(E, a, pol(E, x - ft * y))[1]
    E8 = SymJ._Ext([x, y, ft], num([1, 0, 0, 0, 1]))             # ℚ(ζ₈), ζ⁴ = -1: i and √2 are in it
    @test fac(E8, x^4 + 1)[1] == [1, 1, 1, 1]
    @test fac(E8, x^2 + 1)[1] == [1, 1]
    @test fac(E8, x^2 - 2)[1] == [1, 1]
    @test fac(E8, x^2 + y^2)[1] == [1, 1]
    @test fac(E8, x^2 - 3)[1] == [1]
    # more variables (the gcd from images modulo primes where the minimal polynomial has
    # all its roots, and the norm as a determinant: over a minute each by a remainder
    # sequence and a resultant)
    E4 = SymJ._Ext([x, y, z, ft], num([1, 0, 0, 0, 1]))
    n8 = SymJ.resultant(x^2 + ft * y * x + z + ft, ft^4 + 1, ft)
    @test fac(E4, n8)[1] == [1, 1, 1, 1]
    @test pol(E4, x^2 + ft * y * x + z + ft) in fac(E4, n8)[2]
    E3 = SymJ._Ext([x, y, z, ft], num([-2, 0, 0, 1]))
    n3 = SymJ.resultant(x + ft * y + z + 1, ft^3 - 2, ft) * SymJ.resultant(x * y + ft^2 * z + 1, ft^3 - 2, ft)
    @test fac(E3, n3)[1] == [1, 1, 1, 1]
    a3, b3 = pol(E3, (x + ft * y + z) * (x^2 - ft * z + y)), pol(E3, (x + ft * y + z) * (y * z + ft^2 * x + 1))
    @test SymJ._kgcd_modular(E3, a3, b3) == SymJ._knormal(E3, pol(E3, x + ft * y + z))
    @test SymJ._kgcd_prs(E3, a3, b3) == SymJ._knormal(E3, pol(E3, x + ft * y + z))
    @test SymJ._knorm(E3, pol(E3, x + ft * y)) == Poly{SymNumber}(x^3 + 2y^3, E3.G)
    Ec = SymJ._Ext([x, y, ft], num([-1, -1, 0, 1]))              # t³ - t - 1
    @test fac(Ec, x^3 - x - 1)[1] == [1, 1]
    @test fac(Ec, x^3 - x * y^2 - y^3)[1] == [1, 1]
end

@testset "RatFun" begin
    R = SymJ.RatFun
    P(e) = Poly(e, x, y)
    r1 = SymJ._ratfun(P(x^2 - y^2), P(2x - 2y))            # reduces to (x + y)/2
    @test SymJ._ispoly(r1) && r1.num == P(x / 2 + y / 2)
    r2 = SymJ._ratfun(P(x), P(-2y))                         # integer num/den, positive den
    @test r2.den == P(2y) && r2.num == P(-x)
    @test r1 + r2 == R(P(x / 2 + y / 2)) + SymJ._ratfun(P(-x), P(2y))
    @test iszero(r1 - r1) && isone(r1 / r1) && r1 * inv(r1) == one(R)
    @test (r2^2) == r2 * r2 && r2^-1 == inv(r2)
    @test R(SymNumber(3)) + R(P(x)) == R(P(x + 3))           # constants mix with polynomials
    @test Sym(r2) == -x / (2y) && zero(R) == R(SymNumber(0))
    @test_throws DivideError inv(zero(R))
end

@testset "Gröbner bases" begin
    @syms gx gy gz gr ga
    same(A, B) = length(A) == length(B) && all(iszero(expand(a - b)) for (a, b) in zip(A, B))
    @test same(groebner([gx^2 + gy^2 - 1, gx - gy], gx, gy), [gx - gy, gy^2 - 1 // 2])
    @test same(groebner([gx^2 + gy^2 - 1, gx - gy], gx, gy; order = :grevlex), [gy^2 - 1 // 2, gx - gy])
    @test same(groebner([gx * gy - 1, gx^2 + gy^2 - 4], gx, gy), [gx + gy^3 - 4gy, gy^4 - 4gy^2 + 1])
    @test same(groebner([gx * gy - 1, gx^2 + gy^2 - 4], gx, gy; order = :grevlex),
               [gy^3 + gx - 4gy, gx^2 + gy^2 - 4, gx * gy - 1])
    @test same(groebner([gx + gy + gz, gx * gy + gy * gz + gz * gx, gx * gy * gz - 1], gx, gy, gz),
               [gx + gy + gz, gy^2 + gy * gz + gz^2, gz^3 - 1])                        # cyclic-3
    @test same(groebner([gx + 2gy + 2gz - 1, gx^2 + 2gy^2 + 2gz^2 - gx, 2gx * gy + 2gy * gz - gy], gx, gy, gz),
               [gx - 60gz^3 + 158gz^2 / 7 + 8gz / 7 - 1, gy + 30gz^3 - 79gz^2 / 7 + 3gz / 7,
                gz^4 - 10gz^3 / 21 + gz^2 / 84 + gz / 84])                              # katsura-2
    @test groebner([gx - 1, gx - 2], gx) == [1]                                          # no common zero
    @test same(groebner([gy - gx^2, gz - gx^3], gz, gy, gx), [gz - gx^3, gy - gx^2])     # infinitely many
    @test same(groebner([gy - gx^2, gz - gx^3], gx, gy, gz; order = :grevlex), [gx^2 - gy, gx * gy - gz, gy^2 - gx * gz])
    @test same(groebner([gx^2 + gy^2 - gr^2, gx - gy], gx, gy), [gx - gy, gy^2 - gr^2 / 2])   # a parameter
    @test same(groebner([ga * gx - 1, gx * gy - ga], gx, gy), [gx - 1 / ga, gy - ga^2])
    @test same(groebner([gx^2 - 2, gy - gx]), [gx - gy, gy^2 - 2])                      # all the symbols
    @test same(groebner([gx^2 + gy^2 ~ 1, gx ~ gy], gx, gy), [gx - gy, gy^2 - 1 // 2])   # equations
    @test same(groebner([gx^300 - 1, gx^200 - 1], gx), [gx^100 - 1])
    vs = [Sym(Symbol("gv$i")) for i in 1:7]                                            # wider words
    @test same(groebner([vs[i]^200 - vs[i+1] for i in 1:6], vs...; order = :grevlex)[end:end], [vs[6]^200 - vs[7]])
    # FGLM agrees with lex computed directly, and the inputs are in the ideal
    for (F, xs) in (([gx^2 + 2gy * gz - 3, gy^2 - gx * gz + 1, gz^2 + gx * gy - 2], [gx, gy, gz]),
                    ([gx + gy + gz, gx * gy + gy * gz + gz * gx, gx * gy * gz - 1], [gx, gy, gz]))
        @test same(groebner(F, xs...), SymJ._groebner(F, xs, Sym[], :lex; fglm = false))
        for ord in (:lex, :grlex, :grevlex)
            G = groebner(F, xs...; order = ord)
            @test all(f -> iszero(reduced(f, G, xs...; order = ord)[2]), F)
        end
    end
    # with parameters, FGLM over Q(params) agrees with lex computed directly
    let F = [gx^2 + gy^2 - ga, gx * gy - gr]
        @test all(iszero, simplify.(groebner(F, gx, gy) .- SymJ._groebner(F, [gx, gy], [ga, gr], :lex; fglm = false)))
    end
    # lex with parameters through grevlex and FGLM, not a lex Buchberger that hangs
    # (SymPy #30609); at numeric values of the parameters, the basis there
    let gb = Sym(:gb), gc = Sym(:gc)
        F1 = (1 + gx * gy)^3 * gz + gy^2 * (1 + gx * gy) * (4 + 3gx * gy)
        F2 = gy + 3gx * (1 + gx * gy)^2 * gz + 3gx * gy^2 * (4 + 3gx * gy)
        F3 = 2gx - 3gx^2 * gy - gx^3 * gz
        t = @elapsed G = groebner([F1, F2 - gb, F3 - gc], gx, gy, gz)
        @test t < 30
        @test all(iszero, simplify.(subs.(G, gb => 2, gc => 3) .- groebner([F1, F2 - 2, F3 - 3], gx, gy, gz)))
    end
    # division
    G = groebner([gx^2 + gy^2 - 1, gx - gy], gx, gy)
    q, r = reduced(gx^3 + gy, G, gx, gy)
    @test r == 3gy / 2 && iszero(expand(q[1] * G[1] + q[2] * G[2] + r - (gx^3 + gy)))
    q, r = reduced(gx^2 * gy - gr * gx, [gx * gy - gr, gy^2 - 1], gx, gy; order = :grevlex)
    @test iszero(expand(q[1] * (gx * gy - gr) + q[2] * (gy^2 - 1) + r - (gx^2 * gy - gr * gx)))
    @test_throws ArgumentError groebner([gx], gx; order = :revlex)
    @test_throws ArgumentError groebner([gx^2 - 0.5], gx)
    @test_throws ArgumentError groebner([sin(gx) - gy], gx, gy)
    @test_throws ArgumentError groebner([gx < gy], gx, gy)
end

@testset "resultants" begin
    @syms ra rb rc rd re rf rg rh ry rz
    for m in (:auto, :modular, :subresultant)
        R(p, q) = resultant(p, q, x; method = m)
        @test R(x^2 - 2, x^2 - 3) == 1
        @test R(x^2 + ry^2 - 1, x - ry) == 2ry^2 - 1
        @test R(ra * x^2 + rb * x + rc, 2ra * x + rb) == 4ra^2 * rc - ra * rb^2
        # res(Π(x - aᵢ), Π(x - cⱼ)) = Π(aᵢ - cⱼ)
        @test iszero(expand(R((x - ra) * (x - rb), (x - rc) * (x - rd)) - (ra - rc) * (ra - rd) * (rb - rc) * (rb - rd)))
        @test R((x - 1) * (x + 2), (x - 1) * (x^2 + 5)) == 0                  # a common root
        @test R(x^2 / 2 - 1 // 3, x / 5 + 1) == Sym(73 // 150)
        @test R(x^3 + ry, x^2 * ry - rz) == ry^5 - rz^3
        @test R(Sym(3), x^2 + 1) == 9 && R(x^2 + 1, Sym(3)) == 9 && R(Sym(2), Sym(3)) == 1
        @test R(ry * x^2 + x + 1, x - ry) == ry^3 + ry + 1                     # lc vanishes at ry = 0
        @test R(x - ry^100, x^3 - 2) == ry^300 - 2
        @test R(Sym(0), x + 1) == 0
        # res(B, A) = (-1)^(mn) res(A, B)
        @test R(x^2 + x + 1, x^3 - ry) == R(x^3 - ry, x^2 + x + 1)          # mn even
        @test R(x + ry, x^3 - 2) == -R(x^3 - 2, x + ry)
    end
    # the methods agree on random dense and sparse inputs
    st = Ref(UInt64(7))                       # a small LCG: no Random dependency
    rnd(r) = (st[] = st[] * 6364136223846793005 + 1442695040888963407; first(r) + Int((st[] >> 33) % length(r)))
    rp(vs, d, k) = sum(rnd(-9:9) * prod(v^rnd(0:d) for v in vs) for _ in 1:k)
    for (vs, d, k) in (([x], 12, 10), ([x, ry], 5, 10), ([x, ry, rz], 3, 8))
        for _ in 1:3
            p, q = rp(vs, d, k), rp(vs, d, k)
            has(p, x) && has(q, x) || continue
            r1 = resultant(p, q, x; method = :modular)
            @test iszero(expand(r1 - resultant(p, q, x; method = :subresultant)))
        end
    end
    @test SymJ.nterms(Poly(resultant(ra*x^3 + rb*x^2 + rc*x + rd, re*x^3 + rf*x^2 + rg*x + rh, x),
                      ra, rb, rc, rd, re, rf, rg, rh)) == 34                  # the known 34 terms
    # polynomials, coefficients in functions, floats
    P = resultant(Poly(x^2 + ry^2 - 1, x, ry), Poly(x - ry, x, ry), x)
    @test P isa Poly && Sym(P) == 2ry^2 - 1
    @test Sym(resultant(Poly(x^2 - 2, x), Poly(x - 3, x))) == 7
    @test resultant(x^2 - sin(ry), x - cos(ry), x) == cos(ry)^2 - sin(ry)
    @test N(resultant(x^2 - 2.0, x - 1.5, x)) ≈ 0.25
    @test_throws ArgumentError resultant(sin(x), x - 1, x)
    @test_throws ArgumentError resultant(x, x, x; method = :fast)
    # discriminants
    @test discriminant(ra * x^2 + rb * x + rc, x) == rb^2 - 4ra * rc
    @test discriminant(x^3 + ra * x + rb, x) == -4ra^3 - 27rb^2
    @test discriminant((x - 1)^2 * (x + 1), x) == 0
    @test discriminant(3x + 1, x) == 1
    @test Sym(discriminant(Poly(x^2 - 5, x))) == 20
    @test_throws ArgumentError discriminant(Sym(4), x)
end

@testset "minimal_polynomial" begin
    MP = SymJ.minimal_polynomial
    s2, s3 = sqrt(Sym(2)), sqrt(Sym(3))
    @test MP(Sym(3) / 4, x) == 4x - 3
    @test MP(s2, x) == x^2 - 2
    @test MP(s2 + s3, x) == x^4 - 10x^2 + 1
    @test MP((1 + sqrt(Sym(5))) / 2, x) == x^2 - x - 1
    @test MP(IM, x) == x^2 + 1
    @test MP(1 / (1 + s2), x) == x^2 + 2x - 1
    @test MP(sqrt(2 + s3), x) == x^4 - 4x^2 + 1
    @test MP(cos(PI / 7), x) == 8x^3 - 4x^2 - 4x + 1
    @test MP(sin(PI / 5), x) == 16x^4 - 20x^2 + 5
    @test MP(tan(PI / 12), x) == x^2 - 4x + 1
    @test MP((-1)^(Sym(2) // 5), x) == x^4 + x^3 + x^2 + x + 1     # a root of unity
    @test MP(Sym(-8)^(Sym(1) // 3), x) == x^2 - 2x + 4                # the principal cube root
    @test MP(cbrt(Sym(-8)), x) == x + 2                               # the real one
    for e in (Sym(2)^(1 // 3) + IM, sqrt(Sym(2)) + sqrt(Sym(3)) + sqrt(Sym(5)), Sym(2)^(1 // 4) + Sym(3)^(1 // 3))
        p = MP(e, x)
        @test abs(N(subs(p, x => e))) < 1e-8
    end
    @test_throws ArgumentError MP(PI, x)
    @test_throws ArgumentError MP(log(Sym(2)), x)
    @test_throws ArgumentError MP(Sym(0.5), x)
    @test_throws ArgumentError MP(x + 1, x)
end

@testset "decompose" begin
    @syms a
    D = SymJ.decompose
    @test D(x^4 + 2x^3 - x - 1, x) == [x^2 - x - 1, x^2 + x]
    @test D(expand((x^2 + x)^3 - 2), x) == [x^3 - 2, x^2 + x]
    @test D(expand((x^3 - 3x)^3 - 3(x^3 - 3x) - 1), x) == [x^3 - 3x - 1, x^3 - 3x]
    p = expand(2((x^2 + 1)^2 + 3)^2 - 5)
    gs = D(p, x)
    @test length(gs) == 3
    @test expand(subs(gs[1], x => subs(gs[2], x => gs[3]))) == p
    @test D(expand((x^2 + a * x)^2 + a), x) == [x^2 + a, x^2 + a * x]   # symbolic coefficients
    @test D(x^5 + x + 1, x) == [x^5 + x + 1]                             # prime degree
    @test D(x^6 + x + 1, x) == [x^6 + x + 1]                             # indecomposable
    @test D(x^2 + 1, x) == [x^2 + 1]
    @test D(Sym(3), x) == [3]
    @test_throws ArgumentError D(sin(x), x)
end

@testset "real root isolation" begin
    RR, RI = SymJ.real_roots, SymJ.root_intervals
    @test RR(x^3 - 2x - 5, x) == [2.0945514815423265] && RR(x^2 + 1, x) == Float64[] && RR(Sym(5), x) == Float64[]
    @test RR((x - 1)^2 * (x^2 - 2), x) == [-sqrt(2), 1.0, 1.0, sqrt(2)]
    @test RR(prod(x - k for k in 1:20), x) == Float64.(1:20)                   # Wilkinson
    @test RR(x * (x - 1 // 2) * (x + 3 // 7), x) == [-3 / 7, 0.0, 0.5]
    @test RR(x^5 - x - 1, x; T = BigFloat)[1] ≈ big"1.167303978261418684256045899854842180720560371525489039140082449275651903429519"
    I = RI((x - 1)^2 * (x^2 - 2), x)
    @test length(I) == 3 && I[2] == (1, 1, 2) && all(t -> t[1] < t[2] || t[1] == t[2], I)
    @test all(t -> t[2] - t[1] < 1 // 100, RI(x^2 - 2, x; width = 1 // 100))
    # an exact root next to an interval of the same factor (its endpoint)
    rs = [-11 // 7, 0, 5 // 7, -27 // 7, -2, -23 // 7, 18 // 7]
    @test RR(prod(x - r for r in rs), x) == sort(Float64.(rs))
    @test_throws ArgumentError RR(x^2 - sqrt(Sym(2)), x)
    @test_throws ArgumentError RR(Sym(0), x)
    @test_throws ArgumentError RR(sin(x), x)
end

@testset "roots with multiplicities" begin
    R = SymJ.roots
    @syms a
    @test R((x - 1)^2 * (x^2 + 1), x) == [-im => 1, im => 1, 1 => 2]
    @test R(x^3 * (x - a)^2, x) == [a => 2, 0 => 3]
    @test R(x^2 - 2, x) == [-sqrt(Sym(2)) => 1, sqrt(Sym(2)) => 1]
    @test R(2 * (x - 1 // 2)^3, x) == [Sym(1 // 2) => 3]
    @test R(Sym(5), x) == Pair{Sym,Int}[]
    @test R(a, x) == Pair{Sym,Int}[]
    @test Dict(R(x^2 * (x - 1), x))[Sym(0)] == 2
    # a root among the coefficients: the repeated root is found by derivatives
    @test R(x^2 - 2 * sqrt(Sym(2)) * x + 2, x) == [sqrt(Sym(2)) => 2]
    @test R(x^2 - 2im * x - 1, x) == [Sym(im) => 2]
    # roots with no closed form
    r5 = R((x^5 - x - 1)^2 * (x - 3), x)
    @test length(r5) == 6
    @test r5[1] == (3 => 1)
    @test all(rm -> rm.second == 2, r5[2:end])
    @test first.(r5[2:end]) == [SymJ.RootOf(x^5 - x - 1, x, k) for k in 1:5]
    @test sum(last, R(expand((x^2 - 3)^2 * (x^3 - 2) * (x + 1)^4), x)) == 11
    @test_throws ArgumentError R(Sym(0), x)
    @test_throws ArgumentError R(sin(x), x)
    @test_throws ArgumentError R(1 / x, x)
    @test_throws ArgumentError R(x^2 - 2.5, x)
    @test_throws ArgumentError R(x^2 - 1, x + 1)
    @test_throws ArgumentError R(x^5 + a * x + 1, x)
end

@testset "together" begin
    T = SymJ.together
    @test T((x + 1) / x + 1 / (x + 1)) == (x^2 + 3x + 1) / (x * (x + 1))
    @test T(1 / x + 1 / y) == (x + y) / (x * y)
    @test T(1 / (x + 1) + 1 / (x^2 - 1)) == x / ((x + 1) * (x - 1))       # cancel: x/(x² - 1)
    @test T((x^2 - 1) / (x - 1) + 1 / x) == (x^3 - 1) / (x * (x - 1))     # nothing cancelled
    @test T(x + 1) == x + 1
    @test T(2) == 2
end

