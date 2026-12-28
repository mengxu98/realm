# Run REALM on matrix or sparse matrix inputs

Executes iterative manifold learning directly on a cell-by-gene
expression matrix (dense numeric matrix or sparse `dgCMatrix`) with
optional spatial coordinates.

## Usage

``` r
# Default S3 method
realm(
  object,
  coords = NULL,
  d = 20L,
  k_spat = "auto",
  k_expr = 15L,
  omega = "auto",
  lam = "auto",
  gamma = 0.15,
  beta = 0.5,
  tilde_eta_s = 5,
  tilde_eta_e = 3,
  tilde_tau = 0.25,
  macro_resolution = 0.6,
  subspace_rank = 3L,
  eb_shrink = 1.5,
  schatten_p = 1.5,
  schatten_kappa_lam = 0.07,
  spatial_gate_eta = 2.5,
  spatial_noise_kappa = 1.5,
  freeze_p = FALSE,
  max_iters = 6L,
  energy_tol = 5e-05,
  subspace_tol = 0.001,
  cg_tol = 1e-05,
  warm_start = TRUE,
  seed = 11L,
  update_edges = TRUE,
  update_basis = TRUE,
  use_macro = TRUE,
  check_connectivity = FALSE,
  cores = 8L,
  p_inner_steps = 2L,
  adaptive_rank = TRUE,
  local_bandwidth = TRUE,
  return_graphs = FALSE,
  inexact_cg = TRUE,
  mixed_precision_pcg = TRUE,
  dual_readout = "zm_z",
  alpha_temper = 0.08,
  ...
)
```

## Arguments

- object:

  A numeric matrix, sparse `dgCMatrix` (cells by genes), or a `Seurat`
  object.

- coords:

  Optional numeric matrix of spatial coordinates (cells by 2 or 3). Set
  to `NULL` or `omega = 0` for non-spatial scRNA-seq mode.

- d:

  Target embedding dimension.

- k_spat:

  Spatial k-NN neighborhood size, or `"auto"` to keep `6` on regular
  spot grids and select between `6` and `15` on irregular arrays.

- k_expr:

  Expression k-NN neighborhood size.

- omega:

  Spatial-to-expression graph mixing weight in `[0, 1]`, or `"auto"` for
  two-fold cross-fit Noise2Self calibration (automatically set to `0`
  when `coords = NULL`).

- lam:

  Graph Laplacian smoothness weight, or `"auto"` for cross-fit
  self-predictive variance calibration (`3.5` when `coords = NULL`).

- gamma:

  Local affine subspace attraction weight.

- beta:

  Macro-boundary edge-reweighting ratio.

- tilde_eta_s:

  Scale-invariant spatial KL damping temperature.

- tilde_eta_e:

  Scale-invariant expression KL damping temperature.

- tilde_tau:

  Scale-invariant macro assignment entropy scale.

- macro_resolution:

  Unsupervised Louvain resolution for round-0 macro subspaces.

- subspace_rank:

  Upper bound on each local affine subspace rank.

- eb_shrink:

  Empirical-Bayes shrinkage multiplier for local affine subspaces.

- schatten_p:

  Exponent for stabilized Schatten-p spectral dispersion.

- schatten_kappa_lam:

  Relative dispersion scale anchored to `lam`.

- spatial_gate_eta:

  SNR-calibrated damping scale for per-cell spatial trust gates.

- spatial_noise_kappa:

  Non-negative scale for local reconstruction-noise spatial KL
  temperature modulation. Set to `0` for uniform temperature.

- freeze_p:

  Whether to keep initial group memberships fixed across rounds.

- max_iters:

  Total recorded states including initialization (round 0).

- energy_tol:

  Relative energy stopping threshold after round 4.

- subspace_tol:

  Principal subspace drift stopping threshold.

- cg_tol:

  Relative residual tolerance for fused PCG.

- warm_start:

  Whether to warm-start fused PCG across rounds.

- seed:

  Random seed.

- update_edges:

  Whether to enable KL-regularized Gibbs edge updates.

- update_basis:

  Whether to enable orthogonal Procrustes gene-basis updates.

- use_macro:

  Whether to enable local affine macro-feedback.

- check_connectivity:

  Whether to compute connected-component counts per round.

- cores:

  Number of CPU threads.

- p_inner_steps:

  Inner mirror-descent steps for graph-coupled membership updates.

- adaptive_rank:

  Whether to adapt subspace rank via Kish effective sample size.

- local_bandwidth:

  Whether to use local self-tuning k-NN kernel bandwidths.

- return_graphs:

  Whether to export the final learned sparse affinity graphs
  (`affinity`, `expression_affinity`, and `spatial_affinity`) as
  `dgCMatrix` objects.

- inexact_cg:

  Whether to use staged PCG residual tolerances across rounds.

- mixed_precision_pcg:

  Whether to use mixed-precision Jacobi-PCG with double-precision outer
  energy verification.

- dual_readout:

  Post-iteration spectral readout mode (`"zm_z"`, `"zm_xwg"`, or
  `"none"`).

- alpha_temper:

  Spectral tempering exponent applied in readout.

- ...:

  Additional arguments passed to methods.

## Value

A list containing `embedding`, `core_embedding`, `gene_basis`,
`trajectory`, convergence and calibration diagnostics, `wall_seconds`,
and optional sparse affinity graphs when `return_graphs = TRUE`.

## Examples

``` r
set.seed(1)
X <- matrix(rnorm(80 * 30), nrow = 80, ncol = 30)
coords <- matrix(rnorm(80 * 2), nrow = 80, ncol = 2)
res <- realm(X, coords = coords, d = 6L, max_iters = 3L)
dim(res$embedding)
#> [1] 80  6
```
