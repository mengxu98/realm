# Optional permutation single-cluster guard for spatial transcriptomics

Tests whether expression residuals (after regressing out linear spatial
coordinates) exhibit stronger local spatial cosine coherence than random
spatial index permutations. Designed as an opt-in guard for homogeneous
or purely linear-gradient tissue controls where unsupervised graph
clustering would otherwise over-split noise into spurious domains. If
`labels` is supplied and no residual spatial structure exceeds the
permutation null, the returned `labels` vector is collapsed to a single
cluster (all zeros).

## Usage

``` r
check_single_cluster(
  object,
  coords,
  labels = NULL,
  k = 16L,
  n_permutations = 19L,
  seed = 11L
)
```

## Arguments

- object:

  Numeric matrix or sparse `dgCMatrix` (cells by genes).

- coords:

  Numeric matrix of spatial coordinates (cells by 2 or 3).

- labels:

  Optional vector of candidate cluster labels of length `nrow(object)`.

- k:

  Spatial neighborhood size including self. Default is `16L`.

- n_permutations:

  Number of spatial permutations for the null distribution. Default is
  `19L`.

- seed:

  Random seed. Default is `11L`.

## Value

A list with elements `is_single_cluster`, `has_structure`,
`mean_coherence`, `null_max_mean_coherence`, `max_coherence`,
`null_max_coherence`, and `labels` (`NULL` if not provided).

## Examples

``` r
set.seed(1)
coords <- matrix(runif(160 * 2, 0, 10), nrow = 160, ncol = 2)
X <- matrix(rnorm(160 * 30), nrow = 160, ncol = 30)
res <- check_single_cluster(X, coords, labels = rep(1:2, each = 80))
res$is_single_cluster
#> [1] TRUE
```
