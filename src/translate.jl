struct TranslatedGrid{T,G<:Grid{T}} <: Grid{T}
    grid::G
    offset::T
end

"""
    translate(g, a)

Return a grid with every coordinate shifted by the finite offset `a`.
Node labels, sample order and differentiation matrices are preserved.
For a `MultiGrid`, shift every axis by `a`.

    g = translate(ChebyshevLobattoGrid{Float64}(8), 3)
    domain(g)  # (2.0, 4.0)
"""
function translate(g::Grid{T}, a::Real) where T
    offset = T(a)
    isfinite(offset) || throw(DomainError(a, "Translation must be finite."))
    return TranslatedGrid(g, offset)
end

translate(g::MultiGrid, a::Real) = MultiGrid(translate.(g.grids, a)...)

Base.eachindex(g::TranslatedGrid) = eachindex(g.grid)
domain(g::TranslatedGrid) = domain(g.grid) .+ g.offset
gridpoint(g::TranslatedGrid, i) = gridpoint(g.grid, i) + g.offset
cardinal(g::TranslatedGrid, j, y) = cardinal(g.grid, j, y - g.offset)
interpolate(g::TranslatedGrid, coefs, y) = interpolate(g.grid, coefs, y - g.offset)
derivative(g::TranslatedGrid, i, j, order) = derivative(g.grid, i, j, order)
derivative_matrix(g::TranslatedGrid, order) = derivative_matrix(g.grid, order)
