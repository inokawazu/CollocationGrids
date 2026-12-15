using Test
using CollocationGrids

@testset "Boyd grids" begin
    @testset "Nodal API: $G" for G in (SincGrid, RationalChebyshevGrid, HermiteGrid, LaguerreGrid)
        g = G{Float64}(7, 0.75)
        nodes = gridpoints(g)
        @test domain(g) == (G === LaguerreGrid ? (0, Inf) : (-Inf, Inf))
        @test all(isfinite, nodes)
        for (i, y) in zip(eachindex(g), nodes), j in eachindex(g)
            @test cardinal(g, j, y) ≈ (i == j) atol=1e-13
        end
        @test derivative_matrix(g, 0)*nodes == nodes
        @test_throws DomainError derivative_matrix(g, 3)
        @test_throws DomainError G{Float64}(-1)
        @test_throws DomainError G{Float64}(4, Inf)
        @test_throws DomainError G{Float64}(4, 0)
    end

    @testset "Rational Chebyshev TB" begin
        L = 2.5
        g = RationalChebyshevGrid{Float64}(11, L)
        y = gridpoints(g)
        @test y ≈ -reverse(y)
        @test y[6] == 0
        u = y ./ hypot.(L, y)
        @test interpolate(g, u, Inf) ≈ 1
        @test interpolate(g, u, -Inf) ≈ -1
        r = L^2 .+ y.^2
        f = L^2 ./ r
        @test interpolate(g, f, 0.7) ≈ L^2/(L^2+0.7^2)
        @test derivative_matrix(g, 1)*f ≈ -2L^2 .* y ./ r.^2 atol=1e-12
        @test derivative_matrix(g, 2)*f ≈ 2L^2 .* (3y.^2 .- L^2) ./ r.^3 atol=1e-12
    end

    @testset "Sinc approximation of a Gaussian" begin
        g = SincGrid{Float64}(32, 0.25)
        y = gridpoints(g)
        @test y == collect(-8:0.25:8)
        f = exp.(-y.^2)
        @test interpolate(g, f, 0.3) ≈ exp(-0.09) atol=1e-13
        @test derivative_matrix(g, 1)*f ≈ -2y .* f atol=1e-12
        @test derivative_matrix(g, 2)*f ≈ (4y.^2 .- 2) .* f atol=1e-12
        @test interpolate(g, f, Inf) == 0
    end

    @testset "Weighted Gauss nodes and exact functions" begin
        @test gridpoints(HermiteGrid{Float64}(2)) ≈ [-1, 1]/sqrt(2)
        @test gridpoints(LaguerreGrid{Float64}(2)) ≈ [2-sqrt(2), 2+sqrt(2)]
        for T in (Float64, BigFloat), G in (HermiteGrid, LaguerreGrid)
            L = T(3)/2
            g = G{T}(10, L)
            z = gridpoints(g) ./ L
            @test issorted(z)
            # A quadratic times the envelope; a and b are the first and
            # second derivatives of the log envelope with respect to z.
            w(t) = G === HermiteGrid ? exp(-t^2/2) : exp(-t/2)
            a = G === HermiteGrid ? -z : fill(-one(T)/2, length(g))
            b = G === HermiteGrid ? -1 : 0
            p = 1 .+ z.^2
            f = w.(z) .* p
            df = w.(z) .* (2z .+ a .* p) ./ L
            d2f = w.(z) .* (2 .+ 4a .* z .+ (a.^2 .+ b) .* p) ./ L^2
            tol = T === BigFloat ? sqrt(eps(T)) : 1e-11
            @test maximum(abs, derivative_matrix(g, 1)*f - df) < tol
            @test maximum(abs, derivative_matrix(g, 2)*f - d2f) < tol
            for t in (zero(T), T(1)/3, T(4))
                @test abs(interpolate(g, f, L*t) - w(t)*(1+t^2)) < tol
            end
            @test interpolate(g, f, Inf) == 0
        end
    end
end
