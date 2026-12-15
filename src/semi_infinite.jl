abstract type MappedInfiniteGrid{T} <: Grid{T} end

"""
    SemiInfiniteGrid(grid, L)

Map a finite interval `[a,b]` onto the half-line by `y = L*(x-a)/(b-x)`.
The positive scale `L` is the image of the midpoint. A Lobatto base includes
`Inf` and zero; supply limiting values at infinity. Use a Chebyshev interior
base for finite positive nodes. Supports derivative orders 0, 1 and 2.
"""
struct SemiInfiniteGrid{T,G<:Grid{T}} <: MappedInfiniteGrid{T}
    grid::G
    L::T

    function SemiInfiniteGrid(grid::Grid{T}, L) where T
        isfinite(T(L)) && T(L) > 0 || throw(DomainError(L, "L must be finite and positive."))
        return new{T,typeof(grid)}(grid, L)
    end
end

Base.eachindex(g::MappedInfiniteGrid) = eachindex(g.grid)
domain(::SemiInfiniteGrid{T}) where T = (zero(T), T(Inf))

function gridpoint(g::SemiInfiniteGrid, i)
    l, u = domain(g.grid)
    x = gridpoint(g.grid, i)
    return g.L * (x-l) / (u-x)
end

function inverse_coordinate(g::SemiInfiniteGrid, y)
    l, u = domain(g.grid)
    return u - g.L * (u-l) / (g.L+y)
end

cardinal(g::MappedInfiniteGrid, j::Integer, y) = cardinal(g.grid, j, inverse_coordinate(g, y))
interpolate(g::MappedInfiniteGrid, coefs, y) = interpolate(g.grid, coefs, inverse_coordinate(g, y))

# For y = L(x-l)/(u-x), evaluate x'(y) and x''(y) in the original
# coordinate so the endpoint x=u has well-defined zero derivatives.
function inverse_derivatives(g::SemiInfiniteGrid, i)
    l, u = domain(g.grid)
    delta = u - gridpoint(g.grid, i)
    ratio = delta / (g.L * (u-l))
    return delta * ratio, -2 * delta * ratio^2
end

function derivative(g::MappedInfiniteGrid, i, j, order)
    order == 0 && return derivative(g.grid, i, j, 0)
    a, b = inverse_derivatives(g, i)
    order == 1 && return a * derivative(g.grid, i, j, 1)
    order == 2 && return a^2 * derivative(g.grid, i, j, 2) + b * derivative(g.grid, i, j, 1)
    throw(DomainError(order, "No derivative for this order."))
end

function derivative_matrix(g::MappedInfiniteGrid, order)
    order == 0 && return derivative_matrix(g.grid, 0)
    order in (1, 2) || throw(DomainError(order, "No derivative for this order."))
    factors = [inverse_derivatives(g, i) for i in eachindex(g)]
    a = first.(factors)
    D = derivative_matrix(g.grid, 1)
    order == 1 && return a .* D
    return a.^2 .* derivative_matrix(g.grid, 2) .+ last.(factors) .* D
end
