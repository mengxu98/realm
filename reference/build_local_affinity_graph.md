# Build a local-scale symmetric k-NN affinity graph from an embedding

Constructs a strictly positive, symmetric sparse `dgCMatrix` affinity
graph from a low-dimensional embedding by row-normalizing local-scale
k-NN weights and symmetrizing via `(W + t(W)) / 2` (matching
`build_local_affinity_graph()` in `py-realm`).

## Usage

``` r
build_local_affinity_graph(
  embedding,
  k = 15L,
  seed = 11L,
  local_bandwidth = TRUE,
  cores = 8L
)
```

## Arguments

- embedding:

  Numeric matrix of shape `(n, d)`.

- k:

  Neighborhood size. Default is `15L`.

- seed:

  Random seed for approximate k-NN above 15,000 observations. Default is
  `11L`.

- local_bandwidth:

  Whether to use local self-tuning Gaussian bandwidths. Default is
  `TRUE`.

- cores:

  Number of CPU threads. Default is `8L`.

## Value

A symmetric sparse `dgCMatrix` of shape `(n, n)` with positive edge
weights.

## Examples

``` r
set.seed(1)
Z <- matrix(rnorm(80 * 10), nrow = 80, ncol = 10)
A_local <- build_local_affinity_graph(Z, k = 15L)
dim(A_local)
#> [1] 80 80
```
