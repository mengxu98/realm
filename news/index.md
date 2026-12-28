# Changelog

## realm 0.5.0

- **feat**: Add local reconstruction-noise-aware spatial KL temperature
  modulation (`spatial_noise_kappa = 1.5`) inside the iterative affinity
  update.

## realm 0.4.0

- **feat**: Add unsupervised two-fold cross-fit spatial calibration
  (`k_spat = "auto"`, `omega = "auto"`, `lam = "auto"`), continuous
  per-cell spatial trust gating, Empirical-Bayes local affine subspace
  shrinkage, stabilized Schatten-p spectral dispersion and gated
  dual-channel readout.
- **perf**: Switch to zero-copy C++ multi-level Louvain initialization,
  staged mixed-precision AVX2 Jacobi-PCG and 6-state default budget
  (`max_iters = 6L`).
- **fix**: Guard zero-expression spatial calibration against singular
  ridge systems.

## realm 0.2.0

- **compatibility**: Align the R and Python interfaces. Use
  [`realm()`](https://mengxu98.github.io/realm/reference/realm.md) for
  matrices and Seurat objects.
- **feat**: Set `return_graphs = TRUE` to return the learned sparse
  affinity graphs (`affinity`, `expression_affinity` and
  `spatial_affinity`).
- **feat**: Build local affinity graphs with
  [`build_local_affinity_graph()`](https://mengxu98.github.io/realm/reference/build_local_affinity_graph.md),
  diffuse embeddings with
  [`diffuse_embedding()`](https://mengxu98.github.io/realm/reference/diffuse_embedding.md)
  and test spatial coherence with
  [`check_single_cluster()`](https://mengxu98.github.io/realm/reference/check_single_cluster.md).
- **perf**: Speed up neighbor search and the sparse solver. Set
  `inexact_cg = TRUE` to use progressive solver tolerances on large
  inputs.

## realm 0.1.0

- **feat**: Add `RunREALM()` for dense matrices, sparse `dgCMatrix`
  inputs and Seurat v4 and v5 objects.
- **perf**: Implement parallel nearest-neighbor search and sparse linear
  solves.
