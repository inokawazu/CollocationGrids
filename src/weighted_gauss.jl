# Gaussian nodes with decaying basis functions, not bare polynomials.
abstract type WeightedGaussGrid{T} <: Grid{T} end

"""
    HermiteGrid{T}(N, L=1)

N scaled roots of the physicists' Hermite polynomial, in ascending order.
Interpolate `exp(-z^2/2)*p(z)` on the real line, where `z=y/L` and `degree(p)<N`.
"""
struct HermiteGrid{T} <: WeightedGaussGrid{T}
    nodes::Vector{T}
    logslopes::Vector{T}
    L::T

    function HermiteGrid{T}(N::Integer, L=1) where T
        scale = grid_scale(T, L)
        z = gauss_nodes(HermiteGrid, T, N)
        new{T}(z, logslopes(HermiteGrid, z), scale)
    end
end

"""
    LaguerreGrid{T}(N, L=1)

N scaled roots of the ordinary Laguerre polynomial, in ascending order.
Interpolate `exp(-z/2)*p(z)` on the half-line, where `z=y/L` and `degree(p)<N`.
Zero is not a node.
"""
struct LaguerreGrid{T} <: WeightedGaussGrid{T}
    nodes::Vector{T}
    logslopes::Vector{T}
    L::T

    function LaguerreGrid{T}(N::Integer, L=1) where T
        scale = grid_scale(T, L)
        z = gauss_nodes(LaguerreGrid, T, N)
        new{T}(z, logslopes(LaguerreGrid, z), scale)
    end
end

domain(::HermiteGrid{T}) where T = (-T(Inf), T(Inf))
domain(::LaguerreGrid{T}) where T = (zero(T), T(Inf))
Base.eachindex(g::WeightedGaussGrid) = eachindex(g.nodes)
gridpoint(g::WeightedGaussGrid, i) = g.L * g.nodes[i]

# Jacobi matrix diagonal and squared subdiagonal, numbered from one.
jacobi_entry(::Type{HermiteGrid}, k) = (0, k//2)
jacobi_entry(::Type{LaguerreGrid}, k) = (2k-1, k^2)

function gauss_nodes(family, T, N)
    N > 0 || throw(DomainError(N, "Node count must be positive."))
    a = [first(jacobi_entry(family, k)) for k in 1:N]
    b = [last(jacobi_entry(family, k)) for k in 1:N-1]
    roots = eigvals(SymTridiagonal(Float64.(a), sqrt.(Float64.(b))))
    if family === HermiteGrid
        roots = (roots .- reverse(roots)) ./ 2
    end
    # LAPACK supplies initial guesses; refine in the requested precision.
    if T === BigFloat
        return [refine_root(BigFloat(x), a, b) for x in roots]
    end
    return T.(roots)
end

function refine_root(x, a, b)
    for _ in 1:precision(x)
        # Characteristic polynomial and its derivative via the same recurrence.
        p, q = one(x), x-a[1]
        dp, dq = zero(x), one(x)
        for k in 2:length(a)
            dp, dq = dq, q + (x-a[k])*dq - b[k-1]*dp
            p, q = q, (x-a[k])*q - b[k-1]*p
        end
        step = q/dq
        x -= step
        abs(step) <= 4eps(x) && return x
    end
    error("Gaussian node refinement failed to converge.")
end

logweight(::Type{<:HermiteGrid}, z) = -z^2/2
logweight(::Type{<:LaguerreGrid}, z) = -z/2

# F(z) = w(z) * product(z-z_k). Store log|F'(z_i)| to avoid overflowing
# the polynomial or underflowing the envelope at large outer nodes.
function logslopes(family, nodes)
    return [logweight(family, x) +
            sum((log(abs(x-y)) for y in nodes if y != x); init=zero(x))
            for x in nodes]
end

function weighted_cardinals(g::WeightedGaussGrid{T}, y) where T
    isinf(y) && return zeros(T, length(g))
    offsets = (y .- g.L .* g.nodes) ./ g.L
    any(iszero, offsets) && return T.(iszero.(offsets))
    logF = logweight(typeof(g), y/g.L) + sum(log ∘ abs, offsets)
    signF = isodd(count(<(0), offsets)) ? -1 : 1
    return [signF * sign(offsets[j]) * (-1)^(length(g)-j) *
            exp(logF - log(abs(offsets[j])) - g.logslopes[j]) for j in eachindex(g)]
end

cardinal(g::WeightedGaussGrid, j, y) = weighted_cardinals(g, y)[j]

function interpolate(g::WeightedGaussGrid, coefs, y)
    length(coefs) == length(g) || throw(DimensionMismatch("Expected $(length(g)) coefficients."))
    return sum(c*w for (c,w) in zip(coefs, weighted_cardinals(g, y)))
end

# Diagonals F''/(2F') and F'''/(3F') from the weighted polynomial ODEs.
gauss_diagonal(g::HermiteGrid, x) = (zero(x), (x^2 - 2length(g) - 1)/3)
gauss_diagonal(g::LaguerreGrid, x) =
    (-1/(2x), (2/x^2 - (2length(g)+1)/(2x) + one(x)/4)/3)

function derivative(g::WeightedGaussGrid{T}, i, j, order) where T
    order == 0 && return T(i == j)
    order in (1, 2) || throw(DomainError(order, "Expected derivative order 0, 1 or 2."))
    x = g.nodes[i]
    diag = gauss_diagonal(g, x)
    i == j && return diag[order] / g.L^order
    delta = x - g.nodes[j]
    d = (-1)^(i+j) * exp(g.logslopes[i]-g.logslopes[j]) / delta
    return order == 1 ? d/g.L : 2d * (diag[1] - 1/delta) / g.L^2
end
