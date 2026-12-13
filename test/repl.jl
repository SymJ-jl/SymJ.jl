# SymJ.repl_fast_completion: the REPL's completion inference skips calls, and back
@testset "repl_fast_completion" begin
    R = Base.require(Base.PkgId(Base.UUID("3fa0cd96-eef1-5676-8a61-b3b8758bbffb"), "REPL"))
    C = R.REPLCompletions
    infer(ex; kws...) = Base.invokelatest(C.repl_eval_ex, ex, Main; kws...)
    @test infer(:(sin(1))) !== nothing                       # the REPL infers a call
    SymJ.repl_fast_completion()
    @test infer(:(sin(1))) === nothing                       # not now
    @test infer(:(sin(1)); limit_aggressive_inference = true) === nothing
    @test infer(:(sin.([1, 2]))) === nothing                 # a broadcast is a call
    @test infer(:(Base.Math)) !== nothing                    # no call: as before
    SymJ.repl_fast_completion()                              # twice: the same
    @test infer(:(sin(1))) === nothing
    SymJ.repl_fast_completion(false)
    @test infer(:(sin(1))) !== nothing                       # restored
    @test infer(:(sin(1)); limit_aggressive_inference = true) !== nothing
    @test Base.invokelatest(which, C.repl_eval_ex, Tuple{Expr,Module}).sig.parameters[2] === Any   # the REPL's own
    SymJ.repl_fast_completion(false)                         # nothing to undo
    @test infer(:(sin(1))) !== nothing
end
