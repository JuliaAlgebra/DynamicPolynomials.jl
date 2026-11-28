using DynamicPolynomials
using MultivariatePolynomials
using Test
using LinearAlgebra

function alloc_test_lt(f, n)
    f() # compile
    @test n >= @allocated f()
end

# TODO move to MP
@testset "monomial" begin
    @polyvar x
    @test monomial(x) == monomial(variables(x), exponents(x))
    @polyvar y
    @test monomial([x, y], [2, 3]) == x^2 * y^3
    @test_throws AssertionError monomial([y, x], [2, 3]) == x^2 * y^3
end

# TODO move to MP
@testset "See https://github.com/jump-dev/SumOfSquares.jl/issues/388" begin
    @polyvar x[1:3]
    p = sum(x)
    v = map(_ -> 1, x)
    # I get 208 but let's give some margin
    alloc_test_lt(() -> substitute(Eval(), p, x => v), 300)
    alloc_test_lt(() -> p(x => v), 300)
    alloc_test_lt(() -> substitute(Eval(), p, v), 0)
    alloc_test_lt(() -> p(v), 0)
    err = ArgumentError(
        "Cannot evaluate a polynomial of 3 variables with 2 values",
    )
    @test_throws err p([1, 2])
end

@testset "Issue #70" begin
    @ncpolyvar y0 y1 x0 x1
    p = x1 * x0 * x1
    @test subs(p, x0 => y0, x1 => y1) == y1 * y0 * y1
    @test subs(p, x0 => 1) == x1^2
    @test p(x0 => y0, x1 => y1) == y1 * y0 * y1
end

@testset "Right multiplication of a noncommutative polynomial" begin
    @ncpolyvar x y z
    @test (x + y) * z == x * z + y * z
    @test (2x + 3y) * z == 2x * z + 3y * z

    Δ = x^2 + y^2 + z^2
    product = Δ * x
    @test coefficients(product) == [1, 1, 1]
    @test string.(monomials(product)) == ["z^2*x", "y^2*x", "x^3"]
end

# https://github.com/JuliaAlgebra/DynamicPolynomials.jl/issues/141
@testset "Issue #141" begin
    @polyvar x
    m = x^2
    q = m^2
    # Variable lists are shared and read-only; mutable exponents are separate.
    @test variables(q) === variables(m)
    map_exponents!(+, q, x)
    @test q == x^5
    @test m == x^2
end

@testset "Issue #206" begin
    @ncpolyvar x y z
    p = x + y
    @test 2z * p == 2 * (z * p)
    @test -z * p == -(z * p)
    @test p * 2z == 2 * (x * z + y * z)
    @test p * -z == -(x * z + y * z)
end

@testset "Issue #79, Issue #80 and Issue #92" begin
    @polyvar x[1:2]
    p1 = x[1] * 0.0 + x[2] * 0
    p2 = (x[1] + x[2]) * 0.0
    @test variables(p1) == x
    @test variables(p1) == variables(p2)

    @polyvar χ[1:4]
    poly_array_int = [1 0 1 0; 0 1 0 1] * χ
    poly_array_float = Float64.([1 0 1 0; 0 1 0 1]) * χ

    vars_array_int = variables.(poly_array_int)
    vars_array_float = variables.(poly_array_float)
    @test isa(vars_array_int, Vector{<:Vector{<:Variable}})
    @test isa(vars_array_float, Vector{<:Vector{<:Variable}})
    @test vars_array_int == vars_array_float
    @test vars_array_int[1] == vars_array_float[2] == χ

    # This is for Issue #92
    p3 = subs(p1, x => x)
    @test variables(p3) == x

    p4 = x[1] + x[2]
    @test variables(subs(p4, x[2] => 1)) == [x[1]]
    @test variables(subs(p4, x[1] => 1)) == [x[2]]
end

include("var.jl")
include("mono.jl")
include("poly.jl")
include("type_aliases.jl")
include("invalidations.jl")
include("comp.jl")
include("mutable_arithmetics.jl")

module newmodule
using Test
import DynamicPolynomials
@testset "Polyvar macro hygiene" begin
    # Verify that the @polyvar macro works when the package has been activated
    # with `import` instead of `using`.
    DynamicPolynomials.@polyvar x y
    @test isa(x, DynamicPolynomials.Variable)
    @test isa(y, DynamicPolynomials.Variable)
end
end

include("mvp.jl")
