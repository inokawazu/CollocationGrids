using Test

using CollocationGrids

const TEST_ATOL = 1e-4
const TEST_RTOL = 1e-4
const GRID_TEST_N = 10

function everyn2len(iter, len::Integer = GRID_TEST_N)
    @assert len > 0
    every = max(1, fld(length(iter), len))
    
    filtered_pairs = Iterators.filter(zip(Iterators.countfrom(0), iter)) do (i, _)
        iszero(mod(i, every))
    end

    return Iterators.map(last, filtered_pairs)
end

function value_test(test_grid, tf)
    g = test_grid.grid
    coefs = tf.f.(gridpoints(g))
    a, b = domain(g)
    for x in range(a, b; length=GRID_TEST_N)
        @test isapprox(interpolate(g, coefs, x), tf.f(x), atol=TEST_ATOL, rtol=TEST_RTOL)
    end
end

@testset "Chebyshev polynomials" begin
    for n in 0:8
        @test CollocationGrids.chebU(n, 1.0) == n+1
        @test CollocationGrids.chebU(n, cos(0.7)) ≈ sin((n+1)*0.7)/sin(0.7)
    end
end

@testset "Cardinality and polynomial derivatives" begin
    for base in (ChebyshevLobattoGrid{Float64}(7), ChebyshevInteriorGrid{Float64}(8))
        for g in (base, linear_rescale(base, -2, 3))
            x = gridpoints(g)
            for (i, xi) in zip(eachindex(g), x), j in eachindex(g)
                @test cardinal(g, j, xi) ≈ (i == j) atol=1e-13
            end
            @test interpolate(g, x.^3, nextfloat(x[2])) ≈ x[2]^3 atol=1e-13
            for (k, expected) in enumerate((3x.^2, 6x, fill(6.0, length(x))))
                D = derivative_matrix(g, k)
                @test D * x.^3 ≈ expected atol=1e-10
                @test D * ones(length(g)) ≈ zeros(length(g)) atol=1e-10
                @test D[1,2] ≈ derivative(g, first(eachindex(g)), first(eachindex(g))+1, k)
            end
        end
    end
end

@testset "Grid translation" begin
    base = ChebyshevLobattoGrid{Float64}(8)
    g = translate(base, 3)
    y = gridpoints(g)
    @test y == gridpoints(base) .+ 3
    @test domain(g) == (2, 4)
    @test eachindex(g) == eachindex(base)
    @test cardinal(g, 0, 4.0) ≈ 1
    @test interpolate(g, y.^3, 2.5) ≈ 2.5^3
    @test derivative_matrix(g, 1)*y.^3 ≈ 3y.^2
    @test derivative(g, 0, 1, 2) == derivative(base, 0, 1, 2)

    half = translate(SemiInfiniteGrid(base, 2), -1.5)
    @test domain(half) == (-1.5, Inf)
    @test boundaries(half) == (-1.5, Inf)
    @test interpolate(half, 1 ./ (gridpoints(half) .+ 3.5), 0.0) ≈ 1/3.5

    mg = translate(MultiGrid(base, FourierGrid{Float64}(5)), -2)
    x, t = coordinate_vectors(mg)
    @test domain(mg) == ((-3, -1), (-2, 2π-2))
    @test derivative_matrix(mg, (1, 1)) * (x .* sin.(t)) ≈ cos.(t)
    @test_throws DomainError translate(base, Inf)
end

include("semi_infinite.jl")
include("unbounded.jl")

@testset "Boundary-constrained interpolation" begin
    for (left, right, f, df, d2f) in (
        (:dirichlet, :dirichlet, x->1-x^2, x->-2x, x->-2),
        (:neumann, :neumann, x->x^3-3x, x->3x^2-3, x->6x),
        (:dirichlet, :neumann, x->(x-1)^2-4, x->2x-2, x->2),
        (:neumann, :dirichlet, x->(x+1)^2-4, x->2x+2, x->2))
        g = CollocationGrids.ChebyshevRecombinationGrid{Float64}(6, left, right)
        x = gridpoints(g)
        @test length(x) == 6
        for t in (-1, x..., 0.31, 1)
            @test interpolate(g, f.(x), t) ≈ f(t) atol=1e-13
        end
        @test derivative_matrix(g, 1)*f.(x) ≈ df.(x) atol=1e-12
        @test derivative_matrix(g, 2)*f.(x) ≈ d2f.(x) atol=1e-12
    end
end

@testset "Fourier and tensor products" begin
    g = FourierGrid{Float64}(6)
    t = gridpoints(g)
    nyquist = cos.(6t)
    @test derivative_matrix(g, 1)*nyquist ≈ zeros(length(g)) atol=1e-13
    @test derivative_matrix(g, 2)*nyquist ≈ -36nyquist
    @test derivative_matrix(g, 3)*sin.(2t) ≈ -8cos.(2t)
    @test derivative_matrix(g, 4)*nyquist ≈ 6^4*nyquist
    mg = MultiGrid(ChebyshevLobattoGrid{Float64}(5), g)
    x, y = coordinate_vectors(mg)
    f = x.^2 .* sin.(y)
    @test derivative_array_matrix(mg, 2)[1,2]*f ≈ 2x .* cos.(y)
    @test interpolate(mg, f, (0.3, 0.5)) ≈ 0.3^2*sin(0.5)
    @test_throws DimensionMismatch interpolate(mg, f[2:end], (0.3, 0.5))
end

@testset "Arbitrary precision" begin
    setprecision(192) do
        for g in (FourierGrid{BigFloat}(7), ChebyshevLobattoGrid{BigFloat}(7),
                  ChebyshevInteriorGrid{BigFloat}(7))
            f = ones(BigFloat, length(g))
            @test abs(interpolate(g, f, BigFloat(1)/3)-1) < 1e-50
            for k in 1:2
                @test maximum(abs, derivative_matrix(g, k)*f) < 1e-50
            end
        end
    end
end

@testset "Invalid input" begin
    g = ChebyshevLobattoGrid{Float64}(4)
    @test_throws DomainError linear_rescale(g, 1, 1)
    @test_throws DomainError CollocationGrids.ChebyshevRecombinationGrid{Float64}(0, :neumann)
    @test_throws DimensionMismatch interpolate(g, ones(6), 0.0)
end

function derivative_test(test_grid, tf)
    pnts = gridpoints(test_grid.grid)
    dvals = derivative_matrix(test_grid.grid, 1) * tf.f.(pnts)
    dval_pnts = everyn2len(zip(pnts, dvals))

    @testset "Testng value at $(pnt)" for (pnt, dfpnt) in dval_pnts
        @test isapprox(dfpnt, tf.df(pnt), atol = TEST_ATOL, rtol = TEST_RTOL)
    end
end

struct TestFunction
    label
    f
    df
end

struct TestGrid
    label
    grid
    T
end

const TWO_PI_PERIODIC_TEST_GRIDS = [
              TestGrid("Fourier T = Float64 with order 20", FourierGrid{Float64}(20), Float64)
              TestGrid("Fourier T = Float64 with order 10", FourierGrid{Float64}(10), Float64)
             ]

const TWO_PI_PERIODIC_TEST_FUNCTIONS = [
                        TestFunction("5", x -> one(x)*5, x -> zero(x))
                        TestFunction("sin(x)", x -> sin(x), x -> cos(x))
                        TestFunction("cos(x)^2", x -> cos(x)^2, x -> - 2 *cos(x) * sin(x))
                       ]

const INTERVAL_TEST_FUNCTIONS = [
                                 TWO_PI_PERIODIC_TEST_FUNCTIONS
                                 TestFunction("x", x -> x, x -> one(x))
                                 TestFunction("x^2", x -> x ^ 2, x -> 2x)
                                ]

const INTERVAL_TEST_GRIDS = [
                             TestGrid(
                                      "Chebyshev-Lobatto Grid T = Float64 with order 20",
                                      ChebyshevLobattoGrid{Float64}(20),
                                      Float64
                                     )
                             TestGrid(
                                      "Chebyshev-Lobatto Grid T = Float64 with order 30",
                                      ChebyshevLobattoGrid{Float64}(30),
                                      Float64
                                     )
                            ]

append!(
        INTERVAL_TEST_GRIDS,
        map(INTERVAL_TEST_GRIDS) do tg
            grid = linear_rescale(tg.grid, 0, 5)
            label = "with linear rescale from $(boundaries(tg.grid)) to (0, 5)"
            TestGrid(label, grid, eltype(grid))
        end
       )

@testset "$(test_grid.label)" for test_grid in TWO_PI_PERIODIC_TEST_GRIDS
    @testset "Eltype Test" begin
        @test eltype(test_grid.grid) == test_grid.T
    end

    @testset "Testing function: $(test_function.label)" for test_function in TWO_PI_PERIODIC_TEST_FUNCTIONS
        @testset "Value Test" begin
            value_test(test_grid, test_function)
        end

        @testset "Derivative Test" begin
            derivative_test(test_grid, test_function)
        end
    end
end

@testset "$(test_grid.label)" for test_grid in INTERVAL_TEST_GRIDS 
    @testset "Eltype Test" begin
        @test eltype(test_grid.grid) == test_grid.T
    end

    @testset "Testing function: $(test_function.label)" for test_function in INTERVAL_TEST_FUNCTIONS
        @testset "Value Test" begin
            value_test(test_grid, test_function)
        end

        @testset "Derivative Test" begin
            derivative_test(test_grid, test_function)
        end
    end
end
