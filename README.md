# CollocationGrids.jl

Interpolate functions and differentiate sampled data on finite, periodic,
semi-infinite, and full-line grids in Julia. Combine one-dimensional grids
to build tensor-product operators.

**[Usage guide and method reference](docs/usage.md)** ·
[Choosing a grid](#choosing-a-grid) · [Two dimensions](#two-dimensions)

## Installation

In the Julia REPL:

```julia
using Pkg
Pkg.add(url="https://github.com/inokawazu/CollocationGrids")
```

For a local checkout, run `julia --project=.` in the repository, then
`using Pkg; Pkg.instantiate()`. Run `Pkg.test()` to execute the test suite.

## Quick start

Sample a function once. The same values are the input to both interpolation
and differentiation.

```julia
using CollocationGrids

g = ChebyshevLobattoGrid{Float64}(16)  # 17 nodes from +1 to -1
x = gridpoints(g)
u = sin.(x)

value = interpolate(g, u, 0.25)
du = derivative_matrix(g, 1) * u
d2u = derivative_matrix(g, 2) * u

@assert value ≈ sin(0.25)
@assert maximum(abs, du - cos.(x)) < 1e-11
@assert maximum(abs, d2u + u) < 1e-9
```

Keep samples in grid order. For example, `x[1]` above is `gridpoint(g, 0)`,
not `gridpoint(g, 1)`. Use `eachindex(g)` to get the grid's own labels.

## Choosing a grid

All constructors below use `T = Float64` or `BigFloat`. `L` is a positive
length scale; `h` is the distance between adjacent sinc nodes.

| Constructor | Nodes | Best suited to |
|---|---:|---|
| `ChebyshevLobattoGrid{T}(N)` | N+1 | Smooth functions on `[-1,1]` with endpoint data |
| `ChebyshevInteriorGrid{T}(N)` | N | Finite intervals where endpoints cannot be sampled |
| `FourierGrid{T}(N)` | 2N | Periodic functions on `[0,2π)` |
| `SemiInfiniteGrid(base, L)` | `length(base)` | Half-line problems with a rational coordinate map |
| `RationalChebyshevGrid{T}(N, L)` | N | Full-line functions with algebraic tails or finite limits |
| `SincGrid{T}(N, h)` | 2N+1 | Decaying functions on a uniform full-line grid |
| `HermiteGrid{T}(N, L)` | N | Gaussian decay on the full line |
| `LaguerreGrid{T}(N, L)` | N | Exponential decay on the half-line |

Use `translate(g, a)` to add `a` to every coordinate without changing spacing,
or `linear_rescale(g, a, b)` for a different finite interval or period.
The [guide](docs/usage.md) also covers homogeneous boundary conditions,
precision, and the choice of scale for unbounded domains.

## Two dimensions

The first axis varies fastest. A derivative order tuple specifies how many
times to differentiate along each axis.

```julia
using CollocationGrids

mg = MultiGrid(ChebyshevLobattoGrid{Float64}(8), FourierGrid{Float64}(6))
x, y = coordinate_vectors(mg)
u = x.^2 .* sin.(y)
Dxy = derivative_matrix(mg, (1, 1))

@assert Dxy * u ≈ 2x .* cos.(y)
@assert interpolate(mg, u, (0.3, 0.5)) ≈ 0.3^2 * sin(0.5)
```

For Julia's built-in help, type `?derivative_matrix`, `?SemiInfiniteGrid`,
or any other exported name at the REPL after loading the package.
