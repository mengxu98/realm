# Optional lazy random-walk diffusion on a learned affinity graph

Applies opt-in post-hoc lazy random-walk diffusion \\((1 - \omega) I +
\omega D^{-1} A)^m Z\\ to a REALM embedding using a learned sparse
affinity matrix (for example, `res$affinity` returned when
`return_graphs = TRUE`). This helper is never applied automatically
inside [realm](https://mengxu98.github.io/realm/reference/realm.md).
When `omega = 0` or `steps = 0`, the input embedding is returned
unchanged. Intended for coarse spatial tissue domains when stronger
post-hoc smoothing is desired; avoid applying for fine mosaic regions or
single-cell typing.

## Usage

``` r
diffuse_embedding(embedding, affinity, omega = 0.6, steps = 2L)
```

## Arguments

- embedding:

  Numeric matrix of shape `(n, d)`.

- affinity:

  Square numeric or sparse `dgCMatrix` affinity graph of shape `(n, n)`.

- omega:

  Lazy diffusion weight in `[0, 1]`. Default is `0.6`.

- steps:

  Non-negative integer number of diffusion steps. Default is `2L`.

## Value

Numeric matrix of the same dimensions and `dimnames` as `embedding`.

## Examples

``` r
set.seed(1)
X <- matrix(rnorm(80 * 30), nrow = 80, ncol = 30)
coords <- matrix(rnorm(80 * 2), nrow = 80, ncol = 2)
res <- realm(X, coords = coords, d = 6L, max_iters = 3L, return_graphs = TRUE)
Z_smooth <- diffuse_embedding(res$embedding, res$affinity, omega = 0.6, steps = 2L)
dim(Z_smooth)
#> [1] 80  6
```
