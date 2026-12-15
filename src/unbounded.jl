# Boyd, Chebyshev and Fourier Spectral Methods, 2nd ed., Chapter 17.
function grid_scale(T, scale)
    s = T(scale)
    isfinite(s) && s > 0 || throw(DomainError(scale, "Scale must be finite and positive."))
    return s
end

"""
    RationalChebyshevGrid{T}(N, L=1)

Boyd's TB basis on the real line. Maps N interior Chebyshev nodes to
`y = L*x/sqrt(1-x^2)` in descending order. Both infinities are excluded.
"""
struct RationalChebyshevGrid{T} <: MappedInfiniteGrid{T}
    grid::ChebyshevInteriorGrid{T}
    L::T

    function RationalChebyshevGrid{T}(N::Integer, L=1) where T
        new{T}(ChebyshevInteriorGrid{T}(N), grid_scale(T, L))
    end
end

domain(::RationalChebyshevGrid{T}) where T = (-T(Inf), T(Inf))

function gridpoint(g::RationalChebyshevGrid, i)
    x = gridpoint(g.grid, i)
    return g.L * x / sqrt((1-x)*(1+x))
end

function inverse_coordinate(g::RationalChebyshevGrid, y)
    isinf(y) && return copysign(one(g.L), y)
    return y / hypot(g.L, y)
end

function inverse_derivatives(g::RationalChebyshevGrid, i)
    x = gridpoint(g.grid, i)
    s = (1-x)*(1+x)
    return s * sqrt(s) / g.L, -3x * (s/g.L)^2
end

"""
    SincGrid{T}(N, h=1)

Truncated Whittaker cardinal series on the real line. The `2N+1` nodes
are `j*h`, indexed by `-N:N`. The spacing h is independent of N.
"""
struct SincGrid{T} <: Grid{T}
    N::Int
    h::T

    function SincGrid{T}(N::Integer, h=1) where T
        N >= 0 || throw(DomainError(N, "Truncation must be nonnegative."))
        new{T}(N, grid_scale(T, h))
    end
end

Base.eachindex(g::SincGrid) = -g.N:g.N
domain(::SincGrid{T}) where T = (-T(Inf), T(Inf))

function gridpoint(g::SincGrid, j::Integer)
    j in eachindex(g) || throw(BoundsError(g, j))
    return g.h * j
end

function cardinal(g::SincGrid, j::Integer, y)
    yj = gridpoint(g, j)
    isinf(y) && return zero(g.h)
    return sinc((y-yj)/g.h)
end

function derivative(g::SincGrid{T}, i, j, order) where T
    order == 0 && return T(i == j)
    d = i-j
    if order == 1
        return i == j ? zero(T) : (-1)^abs(d) / (g.h*d)
    elseif order == 2
        # Differentiate sinc directly: truncating before squaring D1 loses terms.
        return i == j ? -(T(π)/g.h)^2 / 3 : -2*(-1)^abs(d) / (g.h*d)^2
    end
    throw(DomainError(order, "Expected derivative order 0, 1 or 2."))
end
