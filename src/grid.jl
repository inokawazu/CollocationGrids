"""
    gridpoints(g)

Collect nodes in sample order. Returns a vector for a one-dimensional grid or
an array of coordinate tuples for a [`MultiGrid`](@ref). Matrix row `k`
corresponds to `vec(gridpoints(g))[k]`.
"""
gridpoints(g::Grid) = collect(eachgridpoint(g))

"""
    eachgridpoint(g)

Iterate lazily over the same coordinates as [`gridpoints`](@ref).
Use `zip(eachindex(g), eachgridpoint(g))` for label-coordinate pairs.
"""
eachgridpoint(g::Grid{T}) where T = (gridpoint(g, i) for i in eachindex(g))

"""
    derivative_matrix(g, order)
    derivative_matrix(mg, orders)
    derivative_matrix(mg, order, axis)

Return the matrix acting on a vector of nodal values. Order zero is the
identity. For a [`MultiGrid`](@ref), `(1, 0)` differentiates the first
axis and `(1, 1)` gives the mixed derivative. These matrices act on
`vec(samples)`. The three-argument form returns only the smaller matrix
for component `axis`, not a full tensor-product operator.

Request order two directly: squaring the first derivative can lose modes.
"""
derivative_matrix(g::Grid{T}, order) where T = [
                                                derivative(g, i, j, order) 
                                                for i in eachindex(g), j in eachindex(g)
                                               ]

"""
    interpolate(g, coefs, x)

Evaluate the interpolant at `x` from one value per node, in `gridpoints(g)`
order. For multiple dimensions, pass a coordinate tuple and either a sample
array of shape `size(g)` or its column-major vectorization.

    g = ChebyshevInteriorGrid{Float64}(8)
    interpolate(g, gridpoints(g).^2, 0.5)  # approximately 0.25
"""
function interpolate(g::Grid{T}, coefs, x) where T
    length(coefs) == length(g) ||
        throw(DimensionMismatch("Expected $(length(g)) coefficients, got $(length(coefs))."))
    sum(coef * cardinal(g, j, x) for (j, coef) in zip(eachindex(g), coefs))
end

Base.length(g::Grid) = length(eachindex(g))
Base.size(g::Grid) = size(eachindex(g))
Base.eltype(_::Grid{T}) where T = T

"""
    boundaries(g)

Return `(minimum_node, maximum_node)` per axis. These sampled extrema may
differ from the mathematical [`domain`](@ref), e.g. for interior nodes.
"""
boundaries(g::Grid) = sort(extrema(gridpoints(g)))

"""
    domain(g)

Return the mathematical interval, or a tuple of intervals for a `MultiGrid`.
Endpoints can be infinite or absent from the nodes.
"""
function domain end

"""
    gridpoint(g, i)

Coordinate at the grid label `i ∈ eachindex(g)`. For example, the first
Lobatto node is `gridpoint(g, 0)`. Use a `CartesianIndex` on a `MultiGrid`.
"""
function gridpoint end

"""
    cardinal(g, j, x)

Evaluate the basis function for node label `j` at coordinate `x`. Its value
is one at that node and zero at all other nodes, up to rounding.
"""
function cardinal end

"""
    derivative(g, i, j, order)

Evaluate the requested derivative of cardinal function `j` at node `i`.
Both labels come from `eachindex(g)`, unlike the one-based row and column
positions of [`derivative_matrix`](@ref). For a `MultiGrid`, use Cartesian
indices and a tuple of orders.
"""
function derivative end
