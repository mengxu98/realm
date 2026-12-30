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

Use a dense or sparse cell-by-gene expression matrix. Match the optional coordinates to its row order.

```r
library(realm)
i <- 0:256
X <- outer(i, 1:48, function(a, b) {
  ((a * 31 + b * 19 + a * b) %% 149) / 128 + 4 * ((a %/% 86) == (b %% 3))
})
xy <- cbind(i %% 17, i %/% 17)
fit <- realm(X, coords = xy)
dim(fit$embedding)
```

For non-spatial matrix input, call `realm(X)`. For a Seurat object, `realm(obj)` returns the object with a new reduction. See the [function reference](https://mengxu98.github.io/realm/reference/index.html).
