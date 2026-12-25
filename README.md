# **realm** <img src="man/figures/logo.svg" align="right" width="120" alt="realm logo"/>

<!-- badges: start -->

[![version](https://img.shields.io/github/r-package/v/mengxu98/realm?label=version&color=blue)](https://github.com/mengxu98/realm/blob/main/DESCRIPTION) [![R-CMD-check](https://github.com/mengxu98/realm/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/mengxu98/realm/actions/workflows/R-CMD-check.yaml) [![pkgdown](https://github.com/mengxu98/realm/actions/workflows/pkgdown.yaml/badge.svg)](https://mengxu98.github.io/realm/reference/index.html)

<!-- badges: end -->

## **Overview**

[realm](https://mengxu98.github.io/realm/) implements **REALM** (**R**eciprocal **E**mbedding and **A**ffinity **L**earning on **M**anifolds), an iterative manifold learning method for spatial and single-cell transcriptomics. The Python package is available in [py-realm](https://github.com/mengxu98/py-realm).

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/realm/realm.svg#gh-light-mode-only" alt="REALM workflow diagram" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/realm/realm-dark.svg#gh-dark-mode-only" alt="REALM workflow diagram" width="100%"/>

## **Installation**

``` r
if (!require("pak", quietly = TRUE)) install.packages("pak")
pak::pak("mengxu98/realm")
```

## **Quick Start**

``` r
library(realm)

# Seurat object (spatial or scRNA-seq)
obj <- realm(seurat_object, d = 20L)

# Expression matrix (cells x genes) with or without spatial coordinates
res <- realm(X, coords = coords, d = 20L)
res <- realm(X, coords = NULL, d = 20L)
```

## **Cross-Language Consistency with Python (`py-realm`)**

Both `realm` and `py-realm` share the same C++17 solver (`realm_core.cpp`, `realm_kernels.h`) and are verified on a shared deterministic regression fixture under a two-layer standard:

- **Fixed graphs & explicit `omega` / `lam`**: embeddings align within PCG tolerance (Procrustes relative error `< 1e-4`), preserving 15-NN neighborhoods and downstream Leiden partitions.
- **Auto-calibrated mode (`omega = "auto"`, `lam = "auto"`)**: two-fold Noise2Self cross-fitting uses language-native RNGs, so exact coordinate equality is not promised; verify monotone energy, PCG convergence, local k-NN overlap, and downstream clustering consistency.

Full documentation is available in the [function reference](https://mengxu98.github.io/realm/reference/index.html).
