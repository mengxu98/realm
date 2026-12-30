#' @title Estimate adaptive spatial scale and mixing weight via cross-fit Noise2Self
#'
#' @description
#' Splits genes into two disjoint halves, aligns whitened low-rank views via
#' two-fold out-of-sample ridge regression, and computes the MSE-optimal
#' one-hop spatial smoothing weight `a_cv` on the spatial k-NN graph, mapped to
#' `omega = min(0.65, 2 * a_cv / (1 + a_cv))`. When `k_spat = "auto"`, selects
#' between `k = 6` and `k = 15` by maximizing `a_cv` on irregular single-cell
#' arrays (`d6 / d1 >= 1.65`) while keeping `k = 6` on regular spot grids.
#'
#' @md
#' @param object Cell-by-gene numeric matrix or sparse `dgCMatrix`.
#' @param coords Numeric matrix of spatial coordinates (cells by 2 or 3).
#' Named rows are matched to named observations. Otherwise use input order.
#' @param k_spat Spatial k-NN neighborhood size or `"auto"`.
#' @param seed Non-negative seed for the shared permutation stream.
#' @param local_bandwidth Whether to use local self-tuning Gaussian bandwidths.
#' @param cores Number of CPU threads.
#'
#' @return A list with numeric scalars `a_cv`, `r2_self`, `omega`, `lam`, and
#' integer `k_spat`.
#'
#' @export
#' @examples
#' set.seed(1)
#' X <- matrix(stats::rnorm(80 * 30), nrow = 80, ncol = 30)
#' coords <- matrix(stats::rnorm(80 * 2), nrow = 80, ncol = 2)
#' est <- estimate_spatial_weight(X, coords)
#' est$omega
estimate_spatial_weight <- function(
  object,
  coords,
  k_spat = "auto",
  seed = 11L,
  local_bandwidth = TRUE,
  cores = 8L
) {
  if (is.null(coords)) {
    thisutils::log_message("{.arg coords} are required", message_type = "error")
  }
  options <- list(
    k_spat = auto_value(k_spat, "k_spat"),
    seed = seed,
    local_bandwidth = local_bandwidth,
    omega = -1,
    lam = -1,
    spatial_gate_eta = 2.5
  )
  stats <- with_threads(cores, native_fit(object, coords, options, 1L))[[6L]]
  list(
    a_cv = stats[1L],
    r2_self = stats[2L],
    omega = stats[3L],
    lam = stats[4L],
    k_spat = as.integer(stats[5L])
  )
}
