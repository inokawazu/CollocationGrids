"""
    ChebyshevRecombinationGrid{T}(N, left, right=left)

Experimental grid with N interior Lobatto nodes. The degree N+1 interpolant
satisfies homogeneous `:dirichlet` or `:neumann` conditions at each endpoint.
"""
struct ChebyshevRecombinationGrid{T} <: Grid{T}
    N::Int
    bc_left::Symbol
    bc_right::Symbol
    grid::ChebyshevLobattoGrid{T}
    endpoints::Matrix{T}

    function ChebyshevRecombinationGrid{T}(N::Integer, left, right=left) where T
        N > 0 || throw(DomainError(N, "N must be greater than zero."))
        grid = ChebyshevLobattoGrid{T}(N+1)
        # Lobatto nodes run from +1 to -1. Solve the two boundary equations
        # for the endpoint values as linear combinations of interior data.
        B = zeros(T, 2, N+2)
        for (row, i, bc) in ((1, 0, right), (2, N+1, left))
            if bc == :dirichlet
                B[row, i+1] = one(T)
            elseif bc == :neumann
                B[row, :] = [derivative(grid, i, j, 1) for j in eachindex(grid)]
            else
                throw(DomainError(bc, "Expected :dirichlet or :neumann."))
            end
        end
        endpoints = B[:, [1, end]] \ (-B[:, 2:end-1])
        return new{T}(N, left, right, grid, endpoints)
    end
end

Base.eachindex(g::ChebyshevRecombinationGrid) = 1:g.N
domain(g::ChebyshevRecombinationGrid) = domain(g.grid)
gridpoint(g::ChebyshevRecombinationGrid, i) = gridpoint(g.grid, eachindex(g)[i])

function cardinal(g::ChebyshevRecombinationGrid, j, x)
    return cardinal(g.grid, j, x) +
           g.endpoints[1,j] * cardinal(g.grid, 0, x) +
           g.endpoints[2,j] * cardinal(g.grid, g.N+1, x)
end

function derivative_matrix(g::ChebyshevRecombinationGrid, order)
    # Differentiate on the full grid before restricting to interior rows:
    # derivatives need not satisfy the original boundary conditions.
    D = derivative_matrix(g.grid, order)
    return D[2:end-1, 2:end-1] + D[2:end-1, [1, end]] * g.endpoints
end

function derivative(g::ChebyshevRecombinationGrid, i, j, order)
    return derivative_matrix(g, order)[i,j]
end
