#' @title Build a local-scale symmetric k-NN affinity graph from an embedding
#'
#' @description
#' Constructs a strictly positive, symmetric sparse `dgCMatrix` affinity graph
#' from a low-dimensional embedding by row-normalizing local-scale k-NN weights
#' and symmetrizing via `(W + t(W)) / 2` (matching
#' `build_local_affinity_graph()` in `py-realm`).
#'
#' @md
#' @param embedding Numeric matrix of shape `(n, d)`. For a sparse input, the
#' dense double representation must fit within 256 MiB.
#' @param k Neighborhood size.
#' @param seed Random seed for approximate k-NN above 8,192 observations.
#' @param local_bandwidth Whether to use local self-tuning Gaussian bandwidths.
#' @param cores Number of CPU threads.
#'
#' @return A symmetric sparse `dgCMatrix` of shape `(n, n)` with positive edge
#' weights.
#'
#' @export
#' @examples
#' set.seed(1)
#' Z <- matrix(stats::rnorm(80 * 10), nrow = 80, ncol = 10)
#' A_local <- build_local_affinity_graph(Z, k = 15L)
#' dim(A_local)
build_local_affinity_graph <- function(
  embedding,
  k = 15L,
  seed = 11L,
  local_bandwidth = TRUE,
  cores = 8L
) {
  Z <- embedding
  if (length(dim(Z)) != 2L || nrow(Z) < 2L) {
    thisutils::log_message(
      "{.arg embedding} must be a 2D numeric matrix with at least 2 rows",
      message_type = "error"
    )
  }
  options <- list(k_expr = k, seed = seed, local_bandwidth = local_bandwidth)
  fit <- with_threads(cores, native_fit(Z, NULL, options, 2L))
  native_graph(fit[[7L]], nrow(Z), rownames(Z))
}
