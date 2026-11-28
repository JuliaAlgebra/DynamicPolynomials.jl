module DynamicPolynomials

using Reexport
@reexport using MultivariatePolynomials
import MultivariatePolynomials as MP
# Julia 1.13 also exports Base.isnegative.
const isnegative = MP.isnegative

import MutableArithmetics as MA
import StarAlgebras as SA

include("var.jl")

# Monomials are now MP.BasisElement{MP.Monomial, V, E}
# No separate Monomial struct — variables and exponents live in the basis element.

# Convenience alias for the specific monomial type with DP variables
const DPMonomial{V,M} =
    MP.BasisElement{MP.Monomial,Vector{Variable{V,M}},Vector{Int}}

function MP.variable_union_type(
    ::Union{Variable{V,M},Type{<:Variable{V,M}}},
) where {V,M}
    return Variable{V,M}
end
function MP.variable_union_type(
    ::Union{DPMonomial{V,M},Type{<:DPMonomial{V,M}}},
) where {V,M}
    return Variable{V,M}
end

function MP.constant_monomial(::Type{DPMonomial{V,M}}) where {V,M}
    return MP.BasisElement(MP.Variables{MP.Monomial}(Variable{V,M}[]), Int[])
end
MP.monomial_type(::Type{<:Variable{V,M}}) where {V,M} = DPMonomial{V,M}
MP.monomial_type(::Variable{V,M}) where {V,M} = DPMonomial{V,M}
# MP.ordering for Variable is in var.jl

function MP.similar_variable(
    P::Union{Variable{V,M},Type{<:Variable{V,M}}},
    ::Type{Val{S}},
) where {V,M,S}
    return MP.similar_variable(P, S)
end
function MP.similar_variable(p::Variable{V,M}, s::Symbol) where {V,M}
    return Variable(string(s), V, M, isreal(p) ? REAL : COMPLEX)
end
function MP.similar_variable(::Type{<:Variable{V,M}}, s::Symbol) where {V,M}
    return Variable(string(s), V, M, REAL)
end

# Create monomial from variable: Variable → BasisElement{Monomial,...}
function Base.convert(::Type{DPMonomial{V,M}}, x::Variable{V,M}) where {V,M}
    return MP.BasisElement{MP.Monomial}(x)
end

# monomial(vars, exps) constructs a BasisElement{Monomial,...}
function MP.monomial(vars::Vector{Variable{V,M}}, z::Vector{Int}) where {V,M}
    length(vars) == length(z) ||
        throw(ArgumentError("There should be as many exponents as variables"))
    @assert !iscomm(V) || issorted(vars, rev = true)
    return MP.BasisElement(MP.Variables{MP.Monomial}(vars), z)
end

# exponents for variables is in var.jl

include("comp.jl")
include("promote.jl")
include("div.jl")
include("noncommutative.jl")

# Variable power → monomial
function Base.:(^)(x::Variable{V,M}, i::Int) where {V,M}
    return MP.BasisElement(MP.Variables{MP.Monomial}([x]), [i])
end

# Variable + Variable → uses term + term → AlgebraElement
Base.:(+)(x::Variable, y::Variable) = MP.term(x) + MP.term(y)
Base.:(-)(x::Variable, y::Variable) = MP.term(x) - MP.term(y)

# Short names for the default commutative algebra and coefficient storage.
const _DefaultVariable =
    Variable{Commutative{CreationOrder},MP.Graded{MP.LexOrder}}
const _DefaultAlgebra =
    typeof(MP.algebra(MP.FullBasis{MP.Monomial}(_DefaultVariable[])))
const Polynomial{T} = SA.AlgebraElement{
    T,
    _DefaultAlgebra,
    SA.SparseCoefficients{
        Vector{Int},
        T,
        Vector{Vector{Int}},
        Vector{T},
        MP.Graded{MP.LexOrder},
    },
}
const SingleTermPolynomial{T} = SA.AlgebraElement{
    T,
    _DefaultAlgebra,
    SA.SparseCoefficients{
        Vector{Int},
        T,
        Tuple{Vector{Int}},
        Tuple{T},
        MP.Graded{MP.LexOrder},
    },
}
export SingleTermPolynomial

const Term{T} = SA.Term{T,_DefaultAlgebra,Vector{Int}}

# `const ...` is not enough, we need to overload `show` as well.
# This is even useful for performance reasons, see
# https://github.com/jump-dev/Dualization.jl/pull/242
# Julia searches for type aliases only in the outer type's defining module.
function _show_polynomial_type(io::IO, name, type)
    if type isa Union
        return invoke(show, Tuple{IO,Type}, io, type)
    end
    T = Base.unwrap_unionall(type).parameters[1]
    print(io, "DynamicPolynomials.", name)
    if T isa TypeVar
        if T.ub === Any
            return
        end
        print(io, "{<:")
        show(io, T.ub)
    else
        print(io, "{")
        show(io, T)
    end
    return print(io, "}")
end

function Base.show(io::IO, type::Type{<:Polynomial})
    return _show_polynomial_type(io, "Polynomial", type)
end
function Base.show(io::IO, type::Type{<:SingleTermPolynomial})
    return _show_polynomial_type(io, "SingleTermPolynomial", type)
end
function Base.show(io::IO, type::Type{<:Term})
    return _show_polynomial_type(io, "Term", type)
end

end # module
