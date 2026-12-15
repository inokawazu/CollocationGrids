# Interior grid

"""
    ChebyshevInteriorGrid{T}(N)

N roots of the degree-N Chebyshev polynomial in descending order on `(-1,1)`.
Labels run from 1 to N. Neither endpoint is sampled.
"""
struct ChebyshevInteriorGrid{T} <: Grid{T}
    N::Int

    function ChebyshevInteriorGrid{T}(N::Integer) where T
        N >= 1 || throw(DomainError(N, "Must be positive."))
        return new{T}(N)
    end
end

function interior_gridpoint(T, i::Integer, N::Integer)
    1 <= i <= N || throw(DomainError(i, "i must be in 1 <= i <= N = $N."))
    return cospi(T(2*i-1)/(2*N))
end

gridpoint(ig::ChebyshevInteriorGrid{T}, i) where T = interior_gridpoint(T, i, ig.N)

# Scale the barycentric terms by the nearest distance to avoid overflow
# close to a node. At the node itself the weights are exactly one-hot.
function interior_weights(g::ChebyshevInteriorGrid{T}, x) where T
    offsets = x .- gridpoints(g)
    distance = minimum(abs, offsets)
    iszero(distance) && return T.(iszero.(offsets))
    weight(k) = (-1)^(k-1) * sinpi(T(2*k-1)/(2*g.N))
    terms = [weight(k) * (distance / offsets[k]) for k in eachindex(g)]
    return terms ./ sum(terms)
end

cardinal(g::ChebyshevInteriorGrid, j, x) = interior_weights(g, x)[j]

function interpolate(g::ChebyshevInteriorGrid, coefs, x)
    length(coefs) == length(g) ||
        throw(DimensionMismatch("Expected $(length(g)) coefficients, got $(length(coefs))."))
    return sum(c*w for (c,w) in zip(coefs, interior_weights(g, x)))
end

function interior_derivative(T, i::Integer, j::Integer, N::Integer, order::Integer)::T
    order >= N && return zero(T)

    if order == 0
        return T(i == j)
    elseif order == 1
        xi = interior_gridpoint(T, i, N)
        xj = interior_gridpoint(T, j, N)

        return if i == j
            xj/2/(1-xj^2)
        else 
            (-1)^(i+j) * sqrt((1-xj^2)/(1-xi^2)) / (xi - xj)
        end
    elseif order == 2
        xi = interior_gridpoint(T, i, N)
        xj = interior_gridpoint(T, j, N)

        return if i == j
            xj^2/(1-xj^2)^2 - T(N^2 - 1)/(3*(1-xj^2))
        else
            delta1 = interior_derivative(T, i, j, N, 1)
            delta1 * (xi/T(1-xi^2) - 2/(xi-xj))
        end				   
    end

    throw(DomainError(order, "No derivative for this order."))
end

function derivative(g::ChebyshevInteriorGrid{T}, i, j, order) where T
    order > 2 && return derivative_matrix(g, order)[i,j]
    return interior_derivative(T, i, j, g.N, order)
end

function derivative_matrix(g::ChebyshevInteriorGrid{T}, order::Integer) where T
    order >= g.N && return zeros(T, g.N, g.N)
    order > 2 && return derivative_matrix(g, 1)^order
    return [derivative(g, i, j, order) for i in eachindex(g), j in eachindex(g)]
end

Base.eachindex(ig::ChebyshevInteriorGrid) = 1:ig.N
domain(_::ChebyshevInteriorGrid{T}) where T = (-one(T), one(T))
