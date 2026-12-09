module TestInvalidations

using Test

@testset "Invalidations" begin
    # Measure the first import of DP after all its dependencies have loaded.
    script = """
    using LinearAlgebra, MultivariatePolynomials, MutableArithmetics
    using Reexport, StarAlgebras
    # MOI compiles generic iteration code that DP used to invalidate.
    using MathOptInterface
    using SnoopCompileCore
    invs = @snoop_invalidations using DynamicPolynomials
    using SnoopCompile
    trees = invalidation_trees(invs)
    show(stderr, MIME"text/plain"(), trees)
    println(stderr)
    println(sum(SnoopCompile.countchildren, trees; init = 0))
    """
    project = dirname(Base.active_project())
    # Measure a normal import even when the test suite collects coverage.
    cmd = `$(Base.julia_cmd()) --code-coverage=none --startup-file=no
           --project=$project -e $script`
    @test parse(Int, readchomp(cmd)) == 0
end

end # module
