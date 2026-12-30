#' @title Run REALM on matrix or sparse matrix inputs
#'
#' @description
#' Executes iterative manifold learning directly on a cell-by-gene expression
#' matrix (dense numeric matrix or sparse `dgCMatrix`) with optional spatial
#' coordinates.
#'
#' @md
#' @inheritParams realm
#' @param coords Optional numeric matrix of spatial coordinates (cells by 2 or
#' 3). Named rows are matched to named observations and must be unique.
#' Otherwise use input order. Set to `NULL` or `omega = 0` for non-spatial scRNA-seq mode.
#' @param d Target embedding dimension.
#' @param k_spat Spatial k-NN neighborhood size, or `"auto"` to keep `6` on
#' regular spot grids and select between `6` and `15` on irregular arrays.
#' @param k_expr Expression k-NN neighborhood size.
#' @param omega Spatial-to-expression graph mixing weight in `[0, 1]`, or
#' `"auto"` for two-fold cross-fit Noise2Self calibration (automatically set to
#' `0` when `coords = NULL`).
#' @param lam Graph Laplacian smoothness weight, or `"auto"` for cross-fit
#' self-predictive variance calibration (`3.5` when `coords = NULL`).
#' @param gamma Local affine subspace attraction weight.
#' @param beta Macro-boundary edge-reweighting ratio.
#' @param tilde_eta_s Scale-invariant spatial KL damping temperature.
#' @param tilde_eta_e Scale-invariant expression KL damping temperature.
#' @param tilde_tau Scale-invariant macro assignment entropy scale.
#' @param macro_resolution Unsupervised Louvain resolution for round-0 macro
#' subspaces.
#' @param subspace_rank Upper bound on each local affine subspace rank.
#' @param eb_shrink Empirical-Bayes shrinkage multiplier for local affine
#' subspaces.
#' @param schatten_p Exponent for stabilized Schatten-p spectral dispersion.
#' @param schatten_kappa_lam Relative dispersion scale anchored to `lam`.
#' @param spatial_gate_eta SNR-calibrated damping scale for per-cell spatial
#' trust gates.
#' @param spatial_noise_kappa Non-negative scale for local reconstruction-noise
#' spatial KL temperature modulation. Set to `0` for uniform temperature.
#' @param freeze_p Whether to keep initial group memberships fixed across
#' rounds.
#' @param max_iters Total recorded states including initialization (round 0).
#' @param energy_tol Relative energy stopping threshold after round 4.
#' @param subspace_tol Principal subspace drift stopping threshold.
#' @param cg_tol Relative residual tolerance for fused PCG.
#' @param warm_start Whether to warm-start fused PCG across rounds.
#' @param seed Random seed.
#' @param update_edges Whether to enable KL-regularized Gibbs edge updates.
#' @param update_basis Whether to enable orthogonal Procrustes gene-basis
#' updates.
#' @param use_macro Whether to enable local affine macro-feedback.
#' @param check_connectivity Whether to compute connected-component counts per
#' round.
#' @param cores Number of CPU threads.
#' @param p_inner_steps Inner mirror-descent steps for graph-coupled membership
#' updates.
#' @param adaptive_rank Whether to adapt subspace rank via Kish effective sample
#' size.
#' @param local_bandwidth Whether to use local self-tuning k-NN kernel
#' bandwidths.
#' @param return_graphs Whether to export the final learned sparse affinity
#' graphs (`affinity`, `expression_affinity`, and `spatial_affinity`) as
#' `dgCMatrix` objects.
#' @param inexact_cg Whether to use staged PCG residual tolerances across
#' rounds.
#' @param mixed_precision_pcg Whether to use mixed-precision Jacobi-PCG
#' with double-precision outer energy verification.
#' @param dual_readout Post-iteration spectral readout mode (`"zm_z"`,
#' `"zm_xwg"`, or `"none"`).
#' @param alpha_temper Spectral tempering exponent applied in readout.
#'
#' @return A list containing `embedding`, `core_embedding`, `gene_basis`,
#' `trajectory`, convergence and calibration diagnostics, `wall_seconds`, and
#' optional sparse affinity graphs when `return_graphs = TRUE`.
#'
#' @details
#' For reproducible fits across languages, match the ordered matrix, storage
#' format, coordinates, seed, options and native build. The iteration budget
#' includes initialization. The default permits up to five updates.
#' Dense packing of sparse expression data is limited to 256 MiB.
#'
#' @method realm default
#' @export
#' @examples
#' set.seed(1)
#' X <- matrix(stats::rnorm(80 * 30), nrow = 80, ncol = 30)
#' coords <- matrix(stats::rnorm(80 * 2), nrow = 80, ncol = 2)
#' res <- realm(X, coords = coords, d = 6L, max_iters = 3L)
#' dim(res$embedding)
realm.default <- function(
  object,
  coords = NULL,
  d = 20L,
  k_spat = "auto",
  k_expr = 15L,
  omega = "auto",
  lam = "auto",
  gamma = 0.15,
  beta = 0.5,
  tilde_eta_s = 5.0,
  tilde_eta_e = 3.0,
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
  energy_tol = 5e-5,
  subspace_tol = 1e-3,
  cg_tol = 1e-5,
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
) {
  t0 <- proc.time()[["elapsed"]]
  dots <- list(...)
  if ("n_jobs" %in% names(dots)) {
    thisutils::log_message(
      "Parameter {.arg n_jobs} is not supported; use {.arg cores} instead",
      message_type = "error"
    )
  }
  if (length(dots)) {
    thisutils::log_message(
      "Unexpected fitting arguments: {.arg {names(dots)}}",
      message_type = "error"
    )
  }
  with_threads(cores, {
    omp_info <- openmp_info()
    backend_name <- if (isTRUE(omp_info$has_openmp)) {
      "cpp_openmp"
    } else {
      "cpp_serial"
    }

    if (
      !is.character(dual_readout) ||
        length(dual_readout) != 1L ||
        is.na(dual_readout)
    ) {
      thisutils::log_message(
        "{.arg dual_readout} must be a single string",
        message_type = "error"
      )
    }
    dual_mode <- tolower(trimws(dual_readout))
    if (!(dual_mode %in% c("zm_z", "zm_xwg", "none"))) {
      thisutils::log_message(
        "{.arg dual_readout} must be {.val zm_z}, {.val zm_xwg}, or {.val none}",
        message_type = "error"
      )
    }

    keys <- setdiff(
      names(formals(realm.default)),
      c("object", "coords", "cores", "...")
    )
    options <- mget(keys, envir = environment(), inherits = FALSE)
    for (key in c("omega", "lam", "k_spat")) {
      options[[key]] <- auto_value(options[[key]], key)
    }
    options$dual_readout <- match(dual_mode, c("none", "zm_z", "zm_xwg")) - 1L
    ans <- native_fit(object, coords, options)
    labels <- rownames(object)
    columns <- paste0("REALM_", seq_len(ncol(ans[[1L]])))
    dimnames(ans[[1L]]) <- list(labels, columns)
    dimnames(ans[[2L]]) <- list(colnames(object), columns)
    dimnames(ans[[3L]]) <- list(labels, columns)
    history <- ans[[5L]]
    traj <- data.frame(
      iter = as.integer(history[, 1L]),
      energy = history[, 2L],
      rel_energy_drop = history[, 3L],
      subspace_delta = history[, 4L],
      n_components = as.integer(history[, 5L]),
      max_cg_rel_residual = history[, 6L],
      cg_iters = as.integer(history[, 7L]),
      proposal = history[, 8L],
      edge_step = history[, 9L],
      membership_source = as.integer(history[, 10L]),
      rollback = as.logical(history[, 11L])
    )
    n <- nrow(object)
    stats <- ans[[6L]]
    if (!stats[8L]) {
      thisutils::log_message(
        "REALM PCG reached its iteration limit",
        message_type = "warning"
      )
    }
    list(
      embedding = ans[[1L]],
      gene_basis = ans[[2L]],
      trajectory = traj,
      n_iters_run = nrow(traj) - 1L,
      total_cg_iters = as.integer(stats[7L]),
      max_cg_rel_residual = max(traj$max_cg_rel_residual),
      cg_converged = as.logical(stats[8L]),
      energy_init = traj$energy[1L],
      energy_final = traj$energy[nrow(traj)],
      energy_monotone = all(diff(traj$energy) <= 1e-8),
      n_components_init = traj$n_components[1L],
      n_components_final = traj$n_components[nrow(traj)],
      wall_seconds = proc.time()[["elapsed"]] - t0,
      backend = backend_name,
      openmp_threads = as.integer(omp_info$max_threads),
      omega_eff = stats[3L],
      lam_eff = stats[4L],
      k_spat_eff = as.integer(stats[5L]),
      k_macro = as.integer(stats[6L]),
      r2_self = stats[2L],
      spatial_trust = if (!is.null(ans[[4L]])) as.numeric(ans[[4L]]) else NULL,
      core_embedding = ans[[3L]],
      affinity = native_graph(ans[[7L]], n, labels),
      expression_affinity = native_graph(ans[[8L]], n, labels),
      spatial_affinity = native_graph(ans[[9L]], n, labels)
    )
  })
}
