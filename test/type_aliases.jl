using Test
import DynamicPolynomials as DP
import MultivariatePolynomials as MP
import StarAlgebras as SA

@testset "Polynomial type aliases" begin
    DP.@polyvar x y
    for T in (Int, Float64, ComplexF64)
        term = MP.term(one(T), x^2)
        polynomial = one(T) * x + one(T) * y
        coefficients = SA.SparseCoefficients(
            (term.index,),
            (MP.coefficient(term),),
            MP.ordering(term),
        )
        single = SA.AlgebraElement(coefficients, parent(term))
        @test typeof(polynomial) === DP.Polynomial{T}
        @test typeof(term) === DP.Term{T}
        @test typeof(single) === DP.SingleTermPolynomial{T}
    end
end
