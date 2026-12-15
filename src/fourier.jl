# FourierGrid 

"""
    FourierGrid{T}(N)

Periodic collocation on `2N` points `π*j/N` for `j=0:2N-1`. The period
is `2π`; the right endpoint is omitted. The Nyquist mode is a cosine.
"""
struct FourierGrid{T} <: Grid{T}
    N::Int

    function FourierGrid{T}(N::Integer) where T
        N >= 1 || throw(DomainError(N, "Must be positive."))
        new{T}(Int(N))
    end
end

function fourier_gridpoint(T, i::Integer, N::Integer)::T
    i >= 0 || throw(DomainError(i, "Must be positive."))
    i < 2N || throw(DomainError(i, "Must be less than 2N = $(2N)"))

    return T(π)*i/N
end

function fourier_cardinal(T, j::Integer, N::Integer, x)
    N >= 0 || throw(DomainError(N, "Must be nonnegative."))
    xj = fourier_gridpoint(T, j, N)
    c(k) = (k == N || k == -N) ? 2 : 1

    return sum(cos(k * (x - xj)) / c(k) for k in 1:N) / N + one(T)/(2*N)
end

function fourier_derivative(T, i::Integer, j::Integer, N::Integer, order::Integer)::T
    if order == 0
        return T(i == j)
    elseif order == 1
        if i == j
            return zero(T)
        else
            s, c = sincospi(T(i-j)/(2*N))
            return (-1)^(i+j) * c / (2*s)
        end
    elseif order == 2
        if i == j
            return -T(1+2*N^2)/6
        else
            return (-1)^(i+j+1)/(2*sinpi(T(i-j)/(2*N))^2)
        end
    end

    return throw(DomainError(order, "No derivative for this order."))
end

gridpoint(fg::FourierGrid{T}, i) where T = fourier_gridpoint(T, i, fg.N)
cardinal(fg::FourierGrid{T}, j, x) where T = fourier_cardinal(T, j, fg.N, x)
function derivative(g::FourierGrid{T}, i, j, order) where T
    order > 2 && return derivative_matrix(g, order)[i+1, j+1]
    return fourier_derivative(T, i, j, g.N, order)
end

function derivative_matrix(g::FourierGrid, order::Integer)
    if order <= 2
        return [derivative(g, i, j, order) for i in eachindex(g), j in eachindex(g)]
    end
    # D1 annihilates the Nyquist cosine, so D1^2 is not D2.
    even = derivative_matrix(g, 2)^(order ÷ 2)
    return iseven(order) ? even : even * derivative_matrix(g, 1)
end

domain(_::FourierGrid{T}) where T = (zero(T), 2*T(π))

Base.eachindex(fg::FourierGrid) = 0:(2*fg.N-1)

