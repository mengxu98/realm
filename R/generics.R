#' @title Run Reciprocal Embedding and Affinity Learning on Manifolds
#'
#' @description
#' Computes a low-dimensional manifold representation by minimizing the REALM
#' joint energy across spatial and expression graphs.
#'
#' @md
#' @param object A numeric matrix, sparse `dgCMatrix` (cells by genes), or a
#' `Seurat` object.
#' @param ... Additional parameters to other functions.
#'
#' @return
#' For matrix inputs, a list containing `embedding` (cells by `d`), `gene_basis`
#' (genes by `d`), convergence `trajectory`, energy diagnostics, and
#' `wall_seconds`. For `Seurat` inputs, returns the updated `Seurat` object with
#' a new `DimReduc` stored under `reduction_name`.
#'
#' @export
realm <- function(object, ...) {
  UseMethod("realm")
}
