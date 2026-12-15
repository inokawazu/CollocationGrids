using Test
using CollocationGrids

@testset "SemiInfiniteGrid" begin
    lobatto = ChebyshevLobattoGrid{Float64}(6)
    interior = ChebyshevInteriorGrid{Float64}(7)
    rescaled = linear_rescale(lobatto, 1, 4)

    @testset "Mapping and endpoints" begin
        L = 2.5
        g = SemiInfiniteGrid(lobatto, L)
        y = gridpoints(g)
        @test first(y) == Inf
        @test last(y) == 0
        @test y[4] ≈ L
        @test all(diff(y) .< 0)
        @test gridpoints(SemiInfiniteGrid(rescaled, L))[2:end] ≈ y[2:end]
        @test all(t -> 0 < t < Inf, gridpoints(SemiInfiniteGrid(interior, L)))
        @test interpolate(g, 1 .+ exp.(-y), Inf) ≈ 1
        for k in 1:2
            @test all(iszero, derivative_matrix(g, k)[1, :])
        end
    end

    @testset "Exact rational functions: $base, L=$L" for base in (lobatto, interior, rescaled), L in (0.5, 2.5)
        g = SemiInfiniteGrid(base, L)
        y = gridpoints(g)
        @test domain(g) == (0, Inf)
        for (i, t) in zip(eachindex(g), y), j in eachindex(g)
            @test cardinal(g, j, t) ≈ (i == j) atol=1e-13
        end

        # q is affine in the base coordinate. Its cube exercises both
        # terms of the second-order chain rule without truncation error.
        q = L ./ (L .+ y)
        for p in (1, 3)
            f = q.^p
            for t in (0.0, 0.3, L, 10L, Inf)
                @test interpolate(g, f, t) ≈ (L/(L+t))^p atol=1e-13
            end
            @test derivative_matrix(g, 0) * f ≈ f
            @test derivative_matrix(g, 1) * f ≈ -p/L .* q.^(p+1) atol=1e-11
            @test derivative_matrix(g, 2) * f ≈ p*(p+1)/L^2 .* q.^(p+2) atol=1e-10
        end
        for k in 1:2
            D = derivative_matrix(g, k)
            @test maximum(abs, D * ones(length(g))) < 1e-10
            @test D ≈ [derivative(g, i, j, k) for i in eachindex(g), j in eachindex(g)]
        end
    end

    @testset "Convergence for exp(-y)" begin
        function errors(n)
            g = SemiInfiniteGrid(ChebyshevLobattoGrid{Float64}(n), 4)
            f = exp.(-gridpoints(g))
            return (maximum(t -> abs(interpolate(g, f, t) - exp(-t)), 0:0.25:20),
                    maximum(abs, derivative_matrix(g, 1)*f + f),
                    maximum(abs, derivative_matrix(g, 2)*f - f))
        end
        coarse, fine = errors(12), errors(36)
        @test all(fine .< coarse ./ 1000)
        @test all(fine .< (1e-9, 1e-8, 1e-6))
    end

    @testset "Invalid scales and derivative orders" begin
        for L in (-1, 0, Inf, NaN)
            @test_throws DomainError SemiInfiniteGrid(lobatto, L)
        end
        g = SemiInfiniteGrid(lobatto, 1)
        for k in (-1, 3)
            @test_throws DomainError derivative_matrix(g, k)
            @test_throws DomainError derivative(g, 1, 2, k)
        end
    end
end
