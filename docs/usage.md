# Using CollocationGrids.jl

[Grid labels](#grid-labels-and-samples) · [Differentiation](#differentiation-and-interpolation) ·
[Boundary conditions](#boundary-conditions) · [Unbounded domains](#unbounded-domains) ·
[Tensor products](#tensor-products-and-operators) · [Precision](#precision) ·
[Method reference](#method-reference)

See the [README](../README.md) for installation and a grid selection table.
Each example below assumes `using CollocationGrids`.

## Grid labels and samples

A grid describes the coordinates at which you know a function. The library
works with **function values at those coordinates**. You do not need to
compute Fourier coefficients or polynomial expansion coefficients.

```julia
g = ChebyshevLobattoGrid{Float64}(4)
x = gridpoints(g)
@assert eachindex(g) == 0:4
@assert x[1] == gridpoint(g, 0) == 1
@assert x[end] == gridpoint(g, 4) == -1

for (j, t) in zip(eachindex(g), eachgridpoint(g))
    @assert gridpoint(g, j) == t
end
```

The grid labels used by `gridpoint`, `cardinal`, and `derivative` can differ
from the one-based positions in a sample vector or matrix:

| Grid | Labels | Sample order |
|---|---|---|
| Lobatto | `0:N` | Descending |
| Interior Chebyshev, rational Chebyshev, recombination | `1:N` | Descending |
| Fourier | `0:2N-1` | Ascending, right endpoint omitted |
| Sinc | `-N:N` | Ascending, zero at position `N+1` |
| Hermite, Laguerre | `1:N` | Ascending |
| Linear rescaling, semi-infinite mapping | Base labels | Base order |
| `MultiGrid` | `CartesianIndices` of component labels | First axis fastest |

`domain(g)` describes the interval of the approximation. `boundaries(g)`
reports the smallest and largest sampled coordinates. For example, a
Fourier grid has period `2π` but never samples `2π` twice.

## Differentiation and interpolation

`translate(g, a)` returns a new grid with coordinates `y = x + a`. Reuse the
same samples to move a function with its grid, or evaluate the function at the
new nodes to sample it there. The differentiation matrices stay the same.

```julia
g = ChebyshevLobattoGrid{Float64}(10)
u = gridpoints(g).^2
shifted = translate(g, 3)
@assert domain(shifted) == (2, 4)
@assert interpolate(shifted, u, 3.5) ≈ 0.25  # (3.5 - 3)^2
```

Translation also works on unbounded grids. For example,
`translate(SemiInfiniteGrid(g, 1), -2)` starts at `-2` and extends to `Inf`.
On a `MultiGrid`, translation moves every axis by the same amount. To move
only one axis, translate that component before combining the grids.

`linear_rescale` maps the full domain of a bounded grid onto a new finite
interval. Derivatives already account for the scale factor.

```julia
g = linear_rescale(ChebyshevInteriorGrid{Float64}(10), 0, 5)
x = gridpoints(g)
@assert domain(g) == (0, 5)
@assert 0 < minimum(x) < maximum(x) < 5

u = x.^3
D = derivative_matrix(g, 1)
@assert D * u ≈ 3x.^2
@assert derivative_matrix(g, 2) * u ≈ 6x
@assert interpolate(g, u, 1.25) ≈ 1.25^3

# Evaluate at several points without broadcasting over the samples.
targets = [0.0, 0.5, 1.0]
values = interpolate.(Ref(g), Ref(u), targets)
@assert values ≈ targets.^3
```

The cardinal function for label `j` is one at node `j` and zero at all
other nodes. `derivative(g, i, j, k)` evaluates its kth derivative at node
`i`. The matrix stores these entries in sample order.

```julia
g = FourierGrid{Float64}(8)
x = gridpoints(g)
u = cos.(3x)
t = 0.4
@assert interpolate(g, u, t) ≈ sum(v * cardinal(g, j, t)
                                    for (j, v) in zip(eachindex(g), u))
@assert derivative_matrix(g, 1)[2, 4] ≈ derivative(g, 1, 3, 1)
@assert derivative_matrix(g, 2) * u ≈ -9u
```

Order zero is the identity. All standard grids support orders one and two.
Chebyshev and Fourier grids also support higher integer orders. Request the
desired order directly: `D1^2` misses the highest cosine mode on an
even-sized Fourier grid and is generally incorrect for truncated or
boundary-constrained bases.

## Boundary conditions

For prescribed endpoint values, use Lobatto nodes. This example solves
`-u'' = 2` on `[-1,1]` with `u(-1) = u(1) = 0` by solving only for the
interior unknowns.

```julia
g = ChebyshevLobattoGrid{Float64}(12)
x = gridpoints(g)
D2 = derivative_matrix(g, 2)
inside = 2:length(g)-1
u = zeros(length(g))
u[inside] = (-D2[inside, inside]) \ fill(2.0, length(inside))
@assert u ≈ 1 .- x.^2
```

The experimental `CollocationGrids.ChebyshevRecombinationGrid{T}(N, left, right)`
instead stores N interior samples and determines the two endpoint values
from homogeneous conditions. Use `:dirichlet` for zero value and `:neumann`
for zero derivative. The arguments refer to `-1` and `+1`, respectively,
even though the nodes are descending. Omit `right` to repeat `left`.

```julia
g = CollocationGrids.ChebyshevRecombinationGrid{Float64}(8, :dirichlet, :neumann)
x = gridpoints(g)
u = (x .- 1).^2 .- 4  # u(-1) = 0 and u'(1) = 0
@assert abs(interpolate(g, u, -1.0)) < 1e-12
@assert derivative_matrix(g, 1) * u ≈ 2 .* (x .- 1)
```

## Unbounded domains

These grids follow the constructions in John P. Boyd, [*Chebyshev and
Fourier Spectral Methods*, 2nd ed., Chapter 17](https://depts.washington.edu/ph506/Boyd.pdf).
The positive scale `L` controls where nodes concentrate. Start with the
width of the main feature in your function, then compare errors at larger
node counts and nearby scales. Increasing `L` spreads the nodes out.

### Rational half-line map

For base interval `[a,b]`, `SemiInfiniteGrid(base, L)` maps `x` to
`y = L*(x-a)/(b-x)`. For Chebyshev grids this is Boyd's TL mapping.
The midpoint maps to `L`. A Lobatto base samples `Inf` first and zero last.
Use the known limit if direct evaluation at infinity gives `NaN`.

```julia
L = 2.0
g = SemiInfiniteGrid(ChebyshevLobattoGrid{Float64}(12), L)
y = gridpoints(g)
@assert first(y) == Inf && last(y) == 0
u = [isinf(t) ? 1.0 : t/(L+t) for t in y]
@assert interpolate(g, u, Inf) ≈ 1
@assert derivative_matrix(g, 1) * u ≈ L ./ (L .+ y).^2

# Interior nodes avoid both endpoints.
finite = SemiInfiniteGrid(ChebyshevInteriorGrid{Float64}(12), L)
@assert all(t -> 0 < t < Inf, eachgridpoint(finite))
```

### Rational full-line map

`RationalChebyshevGrid{T}(N, L=1)` uses the TB map
`y = L*x/sqrt(1-x^2)` at N interior Chebyshev nodes. This basis can
represent functions with different finite limits at the two ends.

```julia
g = RationalChebyshevGrid{Float64}(15, 2)
y = gridpoints(g)
u = y ./ hypot.(2, y)
@assert interpolate(g, u, -Inf) ≈ -1
@assert interpolate(g, u, Inf) ≈ 1
@assert derivative_matrix(g, 1) * u ≈ 4 ./ (4 .+ y.^2).^(3/2)
```

### Whittaker sinc

`SincGrid{T}(N, h=1)` uses `2N+1` points spaced by `h`, from `-N*h`
to `N*h`. The basis functions are Julia's normalized `sinc((y-yj)/h)`.
To improve the approximation, decrease `h` **and** increase `N*h`, so
that the grid resolves the function and covers its tails.

```julia
g = SincGrid{Float64}(32, 0.25)
y = gridpoints(g)
u = exp.(-y.^2)
@assert boundaries(g) == (-8, 8)
@assert domain(g) == (-Inf, Inf)
@assert derivative_matrix(g, 1) * u ≈ -2y .* u
```

### Hermite and Laguerre functions

Write `z = y/L`. `HermiteGrid{T}(N, L=1)` uses the roots of the physicists'
Hermite polynomial and represents `exp(-z^2/2)*p(z)` on the full line.
`LaguerreGrid{T}(N, L=1)` uses ordinary Laguerre roots and represents
`exp(-z/2)*p(z)` on the positive half-line. In each case `degree(p) < N`.
Supply values of the **whole function**, including the decaying factor.
Neither basis reproduces a nonzero constant on its entire domain.

```julia
g = HermiteGrid{Float64}(12)
y = gridpoints(g)
u = exp.(-y.^2 ./ 2)
@assert derivative_matrix(g, 2) * u ≈ (y.^2 .- 1) .* u

g = LaguerreGrid{Float64}(12, 0.5)  # exp(-z/2) = exp(-y)
y = gridpoints(g)
u = exp.(-y)
@assert minimum(y) > 0
@assert interpolate(g, u, 0.0) ≈ 1
@assert derivative_matrix(g, 1) * u ≈ -u
```

## Tensor products and operators

`MultiGrid` takes grids with a common scalar type. `gridpoints(mg)` returns
an array of coordinate tuples; `coordinate_vectors(mg)` gives one flattened
vector per axis. The sparse derivative matrices act on flattened samples.

```julia
mg = MultiGrid(ChebyshevLobattoGrid{Float64}(8), FourierGrid{Float64}(6))
@assert size(mg) == (9, 12)
x, y = coordinate_vectors(mg)
f(p) = p[1]^2 * sin(p[2])  # one tuple argument
u = function_vector(f, mg)
@assert u == vec(f.(gridpoints(mg)))

Dx, Dy = derivative_array_matrix(mg, 1)
H = derivative_array_matrix(mg, 2)
@assert Dx * u ≈ 2x .* sin.(y)
@assert Dy * u ≈ x.^2 .* cos.(y)
@assert H[1, 2] * u ≈ 2x .* cos.(y)

laplacian = derivative_matrix(mg, (2, 0)) + derivative_matrix(mg, (0, 2))
result = reshape(laplacian * u, size(mg))
@assert vec(result) ≈ (2 .- x.^2) .* sin.(y)
@assert interpolate(mg, reshape(u, size(mg)), (0.5, 0.3)) ≈ 0.25*sin(0.3)

X, Y = coordinate_operators(mg)
V = function_operator(p -> p[1]^2 + p[2], mg)
@assert V * u ≈ (X^2 + Y) * u
```

For a function `f(x,y)` that takes two arguments, use `p -> f(p...)`.
To apply a derivative on just one axis without building a full
tensor-product matrix, use the three-argument method:

```julia
mg = MultiGrid(ChebyshevLobattoGrid{Float64}(8), FourierGrid{Float64}(6))
U = function_vector(p -> p[1]^2 * sin(p[2]), mg)
Dx_small = derivative_matrix(mg, 1, 1)  # first derivative, first axis
@assert size(Dx_small) == (9, 9)
@assert vec(Dx_small * reshape(U, size(mg))) ≈ derivative_matrix(mg, (1, 0)) * U
```

## Precision

Construct the grid and its inputs inside the same precision block. A decimal
literal such as `0.1` is already rounded to `Float64` before conversion.

```julia
setprecision(192) do
    g = ChebyshevInteriorGrid{BigFloat}(12)
    x = gridpoints(g)
    t = BigFloat(1)/10
    @assert abs(interpolate(g, x.^3, t) - t^3) < 1e-50
end
```

## Method reference

In the Julia REPL, enter `?` followed by a name for its help entry.

| Call | Result |
|---|---|
| `length(g)`, `size(g)`, `eltype(g)` | Total samples, sample array dimensions, coordinate scalar type |
| `domain(g)`, `boundaries(g)` | Mathematical interval and sampled extrema, per axis |
| `eachindex(g)` | Grid labels, including Cartesian indices for tensor products |
| `gridpoint(g, i)` | Coordinate at label `i` |
| `eachgridpoint(g)`, `gridpoints(g)` | Lazy coordinate iterator and collected sample array |
| `linear_rescale(g, a, b)` | Affine mapping of a bounded 1D grid to a new interval |
| `translate(g, a)` | Shift all coordinates by `a`, preserving spacing and node order |
| `cardinal(g, j, x)` | Value at `x` of the cardinal function associated with label `j` |
| `interpolate(g, values, x)` | Interpolated scalar or field value at a point |
| `derivative(g, i, j, k)` | Order-`k` derivative of cardinal function `j` at node `i` |
| `derivative_matrix(g, k)` | Matrix acting on samples; use an order tuple for a tensor grid |
| `derivative_matrix(mg, k, axis)` | Order-`k` matrix for just one component grid |
| `derivative_array_matrix(mg, k)` | Tensor of matrices of exactly order `k > 0`; includes mixed permutations |
| `coordinate_vectors(g)`, `coordinate_operators(g)` | Coordinate vector and diagonal multiplication matrix, per axis |
| `function_vector(f, g)`, `function_operator(f, g)` | Flat samples and diagonal multiplication matrix for `f` |
