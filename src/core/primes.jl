# Integers and primes, through Primes.jl. `factor` is Primes' function, so loading
# both packages leaves one `factor`; SymJ adds methods for its own types only. A
# Primes function given a Sym takes the integer it holds; anything else (a free symbol,
# a non-integer number) is an ArgumentError, not a guess.

# the integer held by n, for the Primes function f
function _integer(f::Symbol, n::Sym)
    v = n()
    v isa Integer || throw(ArgumentError("$f needs an integer, got $n"))
    v
end

"""
    SymJ.factorint(n) -> Primes.Factorization

The prime factorization of the integer `n` (a Julia integer or a `Sym` holding one), as
in SymPy's `factorint`: an ordered dictionary of `prime => exponent`, sorted by prime.
A negative `n` has the entry `-1 => 1`; `factorint(0)` is `0 => 1` and `factorint(1)`
is empty. It is `Primes.factor(n)`, which prints as a product:

```julia
SymJ.factorint(360)          # 2^3 * 3^2 * 5
collect(SymJ.factorint(-12)) # [-1 => 1, 2 => 2, 3 => 1]
```

`factor` keeps an expression's sense: `factor(Sym(360))` is `360`, the rational number
(and `factor(360)`, with a Julia integer, is Primes' factorization).

Factoring a large integer can take a long time (minutes for one with two large prime
factors), and the time limits of [`SymJ.with_time_limit`](@ref) do not interrupt it.

For a `Sym` holding an integer the functions of Primes.jl SymJ adds methods to are
`isprime`, `nextprime`, `prevprime`, `prime` (the `n`-th prime), `totient` and
`divisors` (sorted). Each is public, and in [`SymJ.Commands`](@ref); integer results
are `Sym`s:

```julia
SymJ.isprime(Sym(7))       # true
SymJ.nextprime(Sym(100))   # 101
SymJ.prime(Sym(10))        # 29
SymJ.divisors(Sym(12))     # Sym[1, 2, 3, 4, 6, 12]
```

A free symbol or a non-integer number is an `ArgumentError`.
"""
factorint(n::Integer) = Primes.factor(n)
factorint(n::Sym) = Primes.factor(_integer(:factorint, n))

Primes.isprime(n::Sym) = Primes.isprime(_integer(:isprime, n))
Primes.nextprime(n::Sym, i::Integer = 1) = Sym(Primes.nextprime(_integer(:nextprime, n), i))
Primes.prevprime(n::Sym, i::Integer = 1) = Sym(Primes.prevprime(_integer(:prevprime, n), i))
Primes.prime(i::Sym) = Sym(Primes.prime(_integer(:prime, i)))
Primes.totient(n::Sym) = Sym(Primes.totient(_integer(:totient, n)))
Primes.divisors(n::Sym) = Sym.(sort!(Primes.divisors(_integer(:divisors, n))))
