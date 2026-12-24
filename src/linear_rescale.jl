# LinearRescaleGrid

struct LinearRescaleGrid{T,G<:Grid{T}} <: Grid{T}
    grid::G
    a::T
    b::T

    function LinearRescaleGrid(grid::G, a, b) where {T,G<:Grid{T}}
        lo, hi = T(a), T(b)
        isfinite(lo) && isfinite(hi) && lo < hi ||
            throw(DomainError((a, b), "Endpoints must be finite and satisfy a < b."))
        return new{T,G}(grid, lo, hi)
    end
end

domain(lrg::LinearRescaleGrid) = (lrg.a, lrg.b)
Base.eachindex(lrg::LinearRescaleGrid) = eachindex(lrg.grid)

function gridpoint(lrg::LinearRescaleGrid, i)
    xi = gridpoint(lrg.grid, i)
    return scalar_linear_rescale(xi, domain(lrg.grid)..., lrg.a, lrg.b)
end

function cardinal(lrg::LinearRescaleGrid, i, y)
    x = scalar_linear_rescale(y, lrg.a, lrg.b, domain(lrg.grid)...)
    return cardinal(lrg.grid, i, x)
end

function interpolate(g::LinearRescaleGrid, coefs, y)
    x = scalar_linear_rescale(y, g.a, g.b, domain(g.grid)...)
    return interpolate(g.grid, coefs, x)
end

function derivative(lrg::LinearRescaleGrid, i, j, order)
    factor = linear_rescale_factor(lrg.a, lrg.b, domain(lrg.grid)...)^order # dx/dy 
    preder = derivative(lrg.grid, i, j, order) # d/dx
    return factor * preder
end

function derivative_matrix(g::LinearRescaleGrid, order)
    factor = linear_rescale_factor(g.a, g.b, domain(g.grid)...)
    return factor^order * derivative_matrix(g.grid, order)
end

"""
    linear_rescale(g, a, b)

Map a bounded one-dimensional grid affinely to `[a,b]`, with finite `a < b`.
Node order and endpoint inclusion are preserved. Derivatives are with
respect to the new coordinate. For a `FourierGrid`, the new period is `b-a`.
"""
function linear_rescale(g::Grid{T}, a::Real, b::Real) where T
    return LinearRescaleGrid(g, a, b)
end

"""
scalar_linear_rescale(x, a, b, c, d)

Linearly rescales x from [a,b] -> [c,d]
"""
scalar_linear_rescale(x, a, b, c, d) = (d - c) * (x - a) / (b - a) + c

"""
linear_rescale_factor(a, b, c, d)

returns the slope of the transformation, `(d - c) / (b - a)`.
"""
linear_rescale_factor(a, b, c, d) = (d - c) / (b - a) # df/dx
