# Estimate adaptive spatial scale and mixing weight via cross-fit Noise2Self

Splits genes into two disjoint halves, aligns whitened low-rank views
via two-fold out-of-sample ridge regression, and computes the
MSE-optimal one-hop spatial smoothing weight `a_cv` on the spatial k-NN
graph, mapped to `omega = min(0.65, 2 * a_cv / (1 + a_cv))`. When
`k_spat = "auto"`, selects between `k = 6` and `k = 15` by maximizing
`a_cv` on irregular single-cell arrays (`d6 / d1 >= 1.65`) while keeping
`k = 6` on regular spot grids.

## Usage

``` r
estimate_spatial_weight(
  object,
  coords,
  k_spat = "auto",
  seed = 11L,
  local_bandwidth = TRUE,
  cores = 8L
)
```

## Arguments

- object:

  Cell-by-gene numeric matrix or sparse `dgCMatrix`.

- coords:

  Numeric matrix of spatial coordinates (cells by 2 or 3).

- k_spat:

  Spatial k-NN neighborhood size or `"auto"`. Default is `"auto"`.

- seed:

  Random seed. Default is `11L`.

- local_bandwidth:

  Whether to use local self-tuning Gaussian bandwidths. Default is
  `TRUE`.

- cores:

  Number of CPU threads. Default is `8L`.

## Value

A list with numeric scalars `a_cv`, `r2_self`, `omega`, `lam`, and
integer `k_spat`.

## Examples

``` r
set.seed(1)
X <- matrix(rnorm(80 * 30), nrow = 80, ncol = 30)
coords <- matrix(rnorm(80 * 2), nrow = 80, ncol = 2)
est <- estimate_spatial_weight(X, coords)
est$omega
#> [1] 0.65
```
