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
#' 3). Set to `NULL` or `omega = 0` for non-spatial scRNA-seq mode.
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
#' @method realm default
#' @export
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(80 * 30), nrow = 80, ncol = 30)
#' coords <- matrix(rnorm(80 * 2), nrow = 80, ncol = 2)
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
  cpp_set_num_threads(thisutils::detect_cores(max_threads = cores))
  omp_info <- cpp_openmp_info()
  backend_name <- if (isTRUE(omp_info$has_openmp)) {
    "cpp_openmp"
  } else {
    "cpp_serial"
  }

  unit_op <- make_unit_matrix_op(object)
  n <- unit_op$n
  g <- unit_op$g
  d_eff <- min(as.integer(d), n - 1L, g)
  x_norm2 <- unit_op$norm2

  is_auto_omega <- is.character(omega) &&
    length(omega) == 1L &&
    tolower(trimws(omega)) == "auto"
  if (is.character(omega) && !is_auto_omega) {
    thisutils::log_message(
      "{.arg omega} must be a number in [0, 1] or {.val auto}",
      message_type = "error"
    )
  }
  if (
    !is_auto_omega &&
      (!is.finite(as.numeric(omega)) ||
        as.numeric(omega) < 0.0 ||
        as.numeric(omega) > 1.0)
  ) {
    thisutils::log_message(
      "{.arg omega} must be in [0, 1]",
      message_type = "error"
    )
  }

  is_auto_lam <- is.character(lam) &&
    length(lam) == 1L &&
    tolower(trimws(lam)) == "auto"
  if (is.character(lam) && !is_auto_lam) {
    thisutils::log_message(
      "{.arg lam} must be a non-negative number or {.val auto}",
      message_type = "error"
    )
  }
  if (!is_auto_lam && (!is.finite(as.numeric(lam)) || as.numeric(lam) < 0.0)) {
    thisutils::log_message(
      "{.arg lam} must be non-negative",
      message_type = "error"
    )
  }

  is_auto_ks <- is.character(k_spat) &&
    length(k_spat) == 1L &&
    tolower(trimws(k_spat)) == "auto"
  if (is.character(k_spat) && !is_auto_ks) {
    thisutils::log_message(
      "{.arg k_spat} must be a positive integer or {.val auto}",
      message_type = "error"
    )
  }
  dual_mode <- tolower(trimws(as.character(dual_readout)[1L]))
  if (!(dual_mode %in% c("zm_z", "zm_xwg", "none"))) {
    thisutils::log_message(
      "{.arg dual_readout} must be {.val zm_z}, {.val zm_xwg}, or {.val none}",
      message_type = "error"
    )
  }

  has_spatial <- !is.null(coords) && (is_auto_omega || as.numeric(omega) > 0.0)
  if (has_spatial && nrow(as.matrix(coords)) != n) {
    thisutils::log_message(
      "{.arg coords} must have the same number of rows as {.arg object}",
      message_type = "error"
    )
  }
  gamma_eff <- if (isTRUE(use_macro)) as.numeric(gamma) else 0.0
  n_rounds <- if (
    isTRUE(update_edges) || isTRUE(update_basis) || isTRUE(use_macro)
  ) {
    as.integer(max_iters)
  } else {
    1L
  }

  d_pca <- min(max(20L, d_eff), n - 1L, g)
  C_gram <- NULL
  set.seed(as.integer(seed))
  gram_limit <- if (isTRUE(unit_op$is_sparse)) 2200L else 512L
  if (n >= 2L * g && g <= gram_limit) {
    C_gram <- unit_op$gram()
    eg0 <- eigen(C_gram, symmetric = TRUE)
    V0 <- eg0$vectors[, seq_len(d_pca), drop = FALSE]
    Z_pca <- unit_op$mm_xw(V0)
    for (j in seq_len(ncol(Z_pca))) {
      im <- which.max(abs(Z_pca[, j]))
      if (Z_pca[im, j] < 0.0) {
        Z_pca[, j] <- -Z_pca[, j]
        V0[, j] <- -V0[, j]
      }
    }
    sv0 <- list(v = V0)
  } else {
    sv0 <- unit_op$svd_all(d_pca, as.integer(seed))
    Z_pca <- sweep(sv0$u, 2L, sv0$d, "*")
  }

  Ae0 <- build_sym_knn(
    Z_pca,
    k = k_expr,
    seed = seed,
    local_bandwidth = local_bandwidth
  )

  k_spat_eff <- 6L
  r2_self <- 0.5
  if (has_spatial) {
    max_ks <- min(if (is_auto_ks) 15L else as.integer(k_spat), max(1L, n - 1L))
    nn_sp <- find_knn_fast(coords, k = max_ks, seed = as.integer(seed))
    grid_ratio <- if (ncol(nn_sp$dists) >= 6L) {
      stats::median(nn_sp$dists[, 6L] / pmax(nn_sp$dists[, 1L], 1e-12))
    } else {
      0.0
    }
    As_list <- list()
    if (is_auto_ks) {
      k6 <- min(6L, ncol(nn_sp$idx))
      As_list[[as.character(k6)]] <- build_sym_knn_from_nn(
        nn_sp$dists[, seq_len(k6), drop = FALSE],
        nn_sp$idx[, seq_len(k6), drop = FALSE],
        n = n,
        local_bandwidth = isTRUE(local_bandwidth)
      )
      if (grid_ratio >= 1.65 && ncol(nn_sp$idx) >= 15L) {
        As_list[["15"]] <- build_sym_knn_from_nn(
          nn_sp$dists[, seq_len(15L), drop = FALSE],
          nn_sp$idx[, seq_len(15L), drop = FALSE],
          n = n,
          local_bandwidth = isTRUE(local_bandwidth)
        )
      }
    } else {
      ks_req <- min(as.integer(k_spat), ncol(nn_sp$idx))
      As_list[[as.character(ks_req)]] <- build_sym_knn_from_nn(
        nn_sp$dists[, seq_len(ks_req), drop = FALSE],
        nn_sp$idx[, seq_len(ks_req), drop = FALSE],
        n = n,
        local_bandwidth = isTRUE(local_bandwidth)
      )
    }
    if (
      is_auto_omega ||
        is_auto_lam ||
        length(As_list) > 1L ||
        as.numeric(spatial_gate_eta) > 0.0
    ) {
      est_ms <- estimate_spatial_weight_multiscale(
        unit_op,
        As_list,
        C_gram = C_gram,
        seed = as.integer(seed)
      )
      acvs <- vapply(est_ms, function(x) x$a_cv, numeric(1L))
      best_nm <- names(est_ms)[which.max(acvs)]
      k_spat_eff <- as.integer(best_nm)
      As0 <- As_list[[best_nm]]
      est_w <- est_ms[[best_nm]]
      omega_eff <- if (is_auto_omega) est_w$omega else as.numeric(omega)
      lam_eff <- if (is_auto_lam) est_w$lam else as.numeric(lam)
      r2_self <- as.numeric(est_w$r2_self)
    } else {
      best_nm <- names(As_list)[1L]
      k_spat_eff <- as.integer(best_nm)
      As0 <- As_list[[best_nm]]
      omega_eff <- as.numeric(omega)
      lam_eff <- as.numeric(lam)
    }
    we0 <- as.numeric(Ae0@x)
    ws0 <- as.numeric(As0@x)
    Au <- methods::as(Ae0 + As0, "dgCMatrix")
    cache <- cpp_create_graph_cache(
      n,
      Ae0@p,
      Ae0@i,
      we0,
      As0@p,
      As0@i,
      ws0,
      Au@p,
      Au@i
    )
    u_indptr <- Au@p
    u_indices <- Au@i
  } else {
    omega_eff <- 0.0
    lam_eff <- if (is_auto_lam) 3.5 else as.numeric(lam)
    we0 <- as.numeric(Ae0@x)
    ws0 <- NULL
    cache <- cpp_create_graph_cache(
      n,
      Ae0@p,
      Ae0@i,
      we0,
      NULL,
      NULL,
      NULL,
      Ae0@p,
      Ae0@i
    )
    u_indptr <- Ae0@p
    u_indices <- Ae0@i
  }

  we_cur <- we0
  ws_cur <- ws0
  w_cell_cur <- rep(as.numeric(omega_eff), n)
  wu_cur <- cpp_fuse_cached(cache, we_cur, ws_cur, omega_eff)

  cg_all_converged <- TRUE
  solve_cg <- function(
    wu,
    rhs_t,
    gamma_c,
    x_init_t = NULL,
    tol_override = NULL,
    lam_override = NULL,
    is_spatial = FALSE
  ) {
    init_mat <- if (is.null(x_init_t)) {
      matrix(0.0, nrow = d_eff, ncol = n)
    } else {
      x_init_t
    }
    tol_use <- if (is.null(tol_override)) cg_tol else tol_override
    lam_use <- if (is.null(lam_override)) lam_eff else as.numeric(lam_override)
    use_f32 <- isTRUE(mixed_precision_pcg)
    res <- cpp_block_pcg_cached(
      cache,
      wu,
      gamma_c,
      lam_use,
      rhs_t,
      init_mat,
      tol_use,
      if (use_f32) 200L else 300L,
      use_f32,
      isTRUE(is_spatial)
    )
    if (!isTRUE(res$converged)) {
      cg_all_converged <<- FALSE
      max_rel_res_fmt <- formatC(res$max_rel_res, format = "e", digits = 2)
      thisutils::log_message(
        "REALM PCG reached maxiter with max_rel_res = {.val {max_rel_res_fmt}}",
        message_type = "warning"
      )
    }
    res
  }

  W_g <- sv0$v[, seq_len(d_eff), drop = FALSE]
  XWg0_t <- t(unit_op$mm_xw(W_g))
  tol0 <- if (isTRUE(inexact_cg) && n_rounds > 1L) {
    max(as.numeric(cg_tol), 5e-4)
  } else {
    as.numeric(cg_tol)
  }
  s0_res <- solve_cg(wu_cur, XWg0_t, 0.0, NULL, tol_override = tol0)
  Z_cur_t <- s0_res$Z_t
  Zc0_t <- sweep(Z_cur_t, 1L, rowMeans(Z_cur_t), "-")
  s_ref <- sqrt(sum(Zc0_t * Zc0_t) / max(as.numeric(d_eff), 1.0)) + 1e-12
  kappa_rel <- if (n_rounds > 1L && as.numeric(schatten_kappa_lam) > 0.0) {
    as.numeric(schatten_kappa_lam) * lam_eff
  } else {
    0.0
  }
  p_sch <- as.numeric(schatten_p)

  W_g <- polar_orthonormal(unit_op$mm_xtz(t(Z_cur_t)))
  XWg_cur_t <- t(unit_op$mm_xw(W_g))
  total_cg_iters <- as.integer(s0_res$total_iters)

  Zd0_t <- cpp_deg_normalize_cached(cache, wu_cur, Z_cur_t)
  eta_e <- max(
    as.numeric(tilde_eta_e) *
      cpp_edge_median_energy_cached(cache, Zd0_t, lam_eff, FALSE),
    1e-6
  )
  eta_s <- if (has_spatial) {
    max(
      as.numeric(tilde_eta_s) *
        cpp_edge_median_energy_cached(cache, Zd0_t, lam_eff, TRUE),
      1e-6
    )
  } else {
    1.0
  }

  snr_scale <- min(max((r2_self - 0.14) / 0.05, 0.0), 1.0)
  node_temp_s <- NULL
  kappa_noise <- as.numeric(spatial_noise_kappa)
  if (
    has_spatial &&
      isTRUE(update_edges) &&
      (n_rounds > 1L) &&
      is.finite(kappa_noise) &&
      (kappa_noise > 0.0) &&
      (snr_scale < 1.0 - 1e-12)
  ) {
    resid_i <- pmax(
      unit_op$row_norm2() -
        2.0 * colSums(Z_cur_t * XWg_cur_t) +
        colSums(Z_cur_t * Z_cur_t),
      0.0
    )
    med_r <- stats::median(resid_i)
    if (is.finite(med_r) && med_r > 1e-12) {
      v_rel <- pmin(pmax(resid_i / med_r, 0.25), 3.0)
      node_temp_s <- as.numeric(1.0 + kappa_noise * (1.0 - snr_scale) * v_rel)
    }
  }
  gate_active <- (as.numeric(spatial_gate_eta) > 0.0) &&
    has_spatial &&
    (omega_eff > 1e-6) &&
    (snr_scale > 1e-3) &&
    isTRUE(update_edges) &&
    (n_rounds > 1L)
  eta_w_fixed <- if (gate_active) {
    ee0_row <- cpp_row_dirichlet_energy_cached(
      cache,
      FALSE,
      we0,
      Zd0_t,
      lam_eff
    )
    max(
      (as.numeric(spatial_gate_eta) / max(snr_scale, 1e-4)) *
        stats::median(ee0_row),
      1e-6
    )
  } else {
    1e9
  }

  b_e <- if (isTRUE(use_macro) && isTRUE(update_edges)) {
    as.numeric(beta) * eta_e
  } else {
    0.0
  }
  b_s <- if (isTRUE(use_macro) && isTRUE(update_edges) && has_spatial) {
    as.numeric(beta) * eta_s
  } else {
    0.0
  }

  P_cur_t <- NULL
  R_cur_t <- NULL
  sub_cur <- NULL
  tau_p <- 0.05
  if (isTRUE(use_macro)) {
    P0_t <- unsupervised_macro_init(
      Z_cur_t,
      resolution = macro_resolution,
      seed = seed
    )
    sub_cur <- fit_macro_subspaces(
      Z_cur_t,
      P0_t,
      subspace_rank = subspace_rank,
      adaptive_rank = adaptive_rank,
      eb_shrink = eb_shrink
    )
    d2_init <- cpp_macro_eb_eval_d2(
      Z_cur_t,
      sub_cur$M_t,
      sub_cur$V_flat,
      sub_cur$rho_flat,
      sub_cur$r_effs,
      sub_cur$r_max,
      TRUE
    )
    tau_p <- max(
      as.numeric(tilde_tau) *
        gamma_eff *
        (stats::median(d2_init$d2_gap) + 1e-6),
      1e-6
    )
    P_cur_t <- if (isTRUE(freeze_p)) {
      P0_t
    } else {
      cpp_macro_p_update_coupled_cached(
        cache,
        d2_init$d2_t,
        P0_t,
        we_cur,
        ws_cur,
        omega_eff,
        gamma_eff,
        tau_p,
        b_e,
        b_s,
        as.integer(p_inner_steps)
      )
    }
    res_init <- cpp_macro_eb_target_and_energy(
      Z_cur_t,
      sub_cur$M_t,
      sub_cur$V_flat,
      sub_cur$rho_flat,
      sub_cur$r_effs,
      sub_cur$r_max,
      P_cur_t,
      TRUE
    )
    R_cur_t <- res_init$R_t
    res_sum_cur <- res_init$residual_sum
  } else {
    res_sum_cur <- NULL
  }

  edge_and_gate_energy <- function(Z_t, wu, we, ws, w_cell, P_t) {
    e_edge <- cpp_edge_energy_cached(
      cache,
      wu,
      we,
      ws,
      Z_t,
      P_t,
      omega_eff,
      lam_eff,
      eta_e,
      eta_s,
      b_e,
      b_s,
      node_temp_s
    )
    e_gate <- if (gate_active) {
      eta_w_fixed * bern_kl_sum(w_cell, omega_eff)
    } else {
      0.0
    }
    e_edge + e_gate
  }

  exact_macro_residual <- function(Z_t, P_t, sub_s, pre_res = NULL) {
    if (gamma_eff <= 0.0 || is.null(P_t) || is.null(sub_s)) {
      return(0.0)
    }
    res_sum <- if (is.null(pre_res)) {
      cpp_macro_eb_target_and_energy(
        Z_t,
        sub_s$M_t,
        sub_s$V_flat,
        sub_s$rho_flat,
        sub_s$r_effs,
        sub_s$r_max,
        P_t,
        FALSE
      )$residual_sum
    } else {
      pre_res
    }
    Pc <- pmin(pmax(P_t, 1e-12), 1.0)
    gamma_eff * res_sum + tau_p * sum(Pc * log(Pc))
  }

  full_energy_with_edge <- function(
    Z_t,
    XWg_t,
    wu,
    we,
    ws,
    w_cell,
    P_t,
    sub_s,
    pre_res = NULL
  ) {
    recon <- x_norm2 - 2.0 * sum(Z_t * XWg_t) + sum(Z_t * Z_t)
    sp_val <- schatten_tangent_and_val(Z_t, p_sch, kappa_rel, s_ref)$val
    e_edge <- edge_and_gate_energy(Z_t, wu, we, ws, w_cell, P_t)
    list(
      total = recon +
        sp_val +
        e_edge +
        exact_macro_residual(Z_t, P_t, sub_s, pre_res),
      edge = e_edge
    )
  }

  e0_obj <- full_energy_with_edge(
    Z_cur_t,
    XWg_cur_t,
    wu_cur,
    we_cur,
    ws_cur,
    w_cell_cur,
    P_cur_t,
    sub_cur,
    res_sum_cur
  )
  energy_prev <- e0_obj$total
  e_edge_cur <- e0_obj$edge
  basis_prev <- subspace_basis(Z_cur_t, d_eff)
  n_comp0 <- count_components(n, u_indptr, u_indices, wu_cur)

  traj_list <- list(data.frame(
    iter = 0L,
    energy = energy_prev,
    rel_energy_drop = 0.0,
    subspace_delta = 0.0,
    n_components = n_comp0,
    max_cg_rel_residual = s0_res$max_rel_res,
    cg_iters = as.integer(s0_res$total_iters)
  ))

  if (n_rounds > 1L) {
    for (it in seq_len(n_rounds - 1L)) {
      we_next <- we_cur
      ws_next <- ws_cur
      wu_next <- wu_cur
      w_cell_next <- w_cell_cur

      if (isTRUE(update_edges)) {
        Zd_t <- cpp_deg_normalize_cached(cache, wu_cur, Z_cur_t)
        we_cand <- cpp_gibbs_cached(
          cache,
          FALSE,
          Zd_t,
          P_cur_t,
          lam_eff,
          b_e,
          eta_e
        )
        ws_cand <- if (has_spatial) {
          cpp_gibbs_cached(
            cache,
            TRUE,
            Zd_t,
            P_cur_t,
            lam_eff,
            b_s,
            eta_s,
            node_temp_s
          )
        } else {
          NULL
        }
        w_cell_cand <- if (gate_active && !is.null(ws_cand)) {
          cpp_per_cell_spatial_gate_cached(
            cache,
            we_cand,
            ws_cand,
            Zd_t,
            lam_eff,
            omega_eff,
            eta_w_fixed
          )
        } else {
          w_cell_cur
        }
        e0_edge <- e_edge_cur
        alpha <- 1.0
        for (bt in seq_len(6L)) {
          we_try <- cpp_blend_weights(we_cur, we_cand, alpha)
          ws_try <- if (has_spatial) {
            cpp_blend_weights(ws_cur, ws_cand, alpha)
          } else {
            NULL
          }
          if (gate_active) {
            w_cell_try <- cpp_blend_weights(w_cell_cur, w_cell_cand, alpha)
            wu_try <- cpp_fuse_per_cell_cached(
              cache,
              we_try,
              ws_try,
              w_cell_try
            )
          } else {
            w_cell_try <- w_cell_cur
            wu_try <- cpp_fuse_cached(cache, we_try, ws_try, omega_eff)
          }
          e_try_edge <- edge_and_gate_energy(
            Z_cur_t,
            wu_try,
            we_try,
            ws_try,
            w_cell_try,
            P_cur_t
          )
          if (is.finite(e_try_edge) && e_try_edge <= e0_edge + 1e-8) {
            we_next <- we_try
            ws_next <- ws_try
            wu_next <- wu_try
            w_cell_next <- w_cell_try
            break
          }
          alpha <- alpha * 0.5
        }
      }

      sp_step <- schatten_tangent_and_val(Z_cur_t, p_sch, kappa_rel, s_ref)
      rhs_t <- if (isTRUE(use_macro) && !is.null(R_cur_t)) {
        XWg_cur_t + gamma_eff * R_cur_t
      } else {
        XWg_cur_t
      }
      if (!is.null(sp_step$tangent_t)) {
        rhs_t <- rhs_t + sp_step$tangent_t
      }
      tol_it <- if (isTRUE(inexact_cg)) {
        if (it == n_rounds - 1L) {
          as.numeric(cg_tol)
        } else if (it <= 2L) {
          max(as.numeric(cg_tol), 2e-3)
        } else {
          max(as.numeric(cg_tol), 5e-4)
        }
      } else {
        as.numeric(cg_tol)
      }
      sa <- solve_cg(
        wu_next,
        rhs_t,
        gamma_eff,
        if (isTRUE(warm_start)) Z_cur_t else NULL,
        tol_override = tol_it
      )
      Z_next_t <- sa$Z_t
      iter_cg_iters <- as.integer(sa$total_iters)
      total_cg_iters <- total_cg_iters + iter_cg_iters

      W_next <- W_g
      XWg_next_t <- XWg_cur_t
      if (isTRUE(update_basis)) {
        W_next <- polar_orthonormal(unit_op$mm_xtz(t(Z_next_t)))
        XWg_next_t <- t(unit_op$mm_xw(W_next))
      }

      P_next_t <- P_cur_t
      R_next_t <- R_cur_t
      sub_next <- sub_cur
      res_sum_next <- NULL
      if (isTRUE(use_macro) && !is.null(P_cur_t)) {
        e_sub_old <- cpp_macro_eb_target_and_energy(
          Z_next_t,
          sub_cur$M_t,
          sub_cur$V_flat,
          sub_cur$rho_flat,
          sub_cur$r_effs,
          sub_cur$r_max,
          P_cur_t,
          FALSE
        )$residual_sum
        sub_cand <- fit_macro_subspaces(
          Z_next_t,
          P_cur_t,
          subspace_rank = subspace_rank,
          adaptive_rank = adaptive_rank,
          eb_shrink = eb_shrink
        )
        e_sub_check <- cpp_macro_eb_target_and_energy(
          Z_next_t,
          sub_cand$M_t,
          sub_cand$V_flat,
          sub_cand$rho_flat,
          sub_cand$r_effs,
          sub_cand$r_max,
          P_cur_t,
          FALSE
        )$residual_sum
        if (is.finite(e_sub_check) && e_sub_check <= e_sub_old + 1e-9) {
          sub_next <- sub_cand
        }
        d2_now <- cpp_macro_eb_eval_d2(
          Z_next_t,
          sub_next$M_t,
          sub_next$V_flat,
          sub_next$rho_flat,
          sub_next$r_effs,
          sub_next$r_max,
          FALSE
        )
        if (!isTRUE(freeze_p)) {
          e_mac_before <- cpp_macro_p_obj_from_d2_cached(
            cache,
            d2_now$d2_t,
            P_cur_t,
            we_next,
            ws_next,
            omega_eff,
            gamma_eff,
            tau_p,
            b_e,
            b_s
          )
          P_cand_t <- cpp_macro_p_update_coupled_cached(
            cache,
            d2_now$d2_t,
            P_cur_t,
            we_next,
            ws_next,
            omega_eff,
            gamma_eff,
            tau_p,
            b_e,
            b_s,
            as.integer(p_inner_steps)
          )
          e_mac_after <- cpp_macro_p_obj_from_d2_cached(
            cache,
            d2_now$d2_t,
            P_cand_t,
            we_next,
            ws_next,
            omega_eff,
            gamma_eff,
            tau_p,
            b_e,
            b_s
          )
          if (is.finite(e_mac_after) && e_mac_after <= e_mac_before + 1e-9) {
            P_next_t <- P_cand_t
          } else {
            alpha_p <- 0.5
            for (bt in seq_len(5L)) {
              P_try_t <- (1.0 - alpha_p) * P_cur_t + alpha_p * P_cand_t
              e_try <- cpp_macro_p_obj_from_d2_cached(
                cache,
                d2_now$d2_t,
                P_try_t,
                we_next,
                ws_next,
                omega_eff,
                gamma_eff,
                tau_p,
                b_e,
                b_s
              )
              if (is.finite(e_try) && e_try <= e_mac_before + 1e-9) {
                P_next_t <- P_try_t
                break
              }
              alpha_p <- alpha_p * 0.5
            }
          }
        }
        r_res <- cpp_macro_eb_target_and_energy(
          Z_next_t,
          sub_next$M_t,
          sub_next$V_flat,
          sub_next$rho_flat,
          sub_next$r_effs,
          sub_next$r_max,
          P_next_t,
          TRUE
        )
        R_next_t <- r_res$R_t
        res_sum_next <- r_res$residual_sum
      }

      e_now_obj <- full_energy_with_edge(
        Z_next_t,
        XWg_next_t,
        wu_next,
        we_next,
        ws_next,
        w_cell_next,
        P_next_t,
        sub_next,
        res_sum_next
      )
      energy_now <- e_now_obj$total
      e_edge_next <- e_now_obj$edge
      if (!is.finite(energy_now) || energy_now > energy_prev + 1e-8) {
        we_next <- we_cur
        ws_next <- ws_cur
        wu_next <- wu_cur
        w_cell_next <- w_cell_cur
        Z_next_t <- Z_cur_t
        W_next <- W_g
        XWg_next_t <- XWg_cur_t
        P_next_t <- P_cur_t
        R_next_t <- R_cur_t
        sub_next <- sub_cur
        energy_now <- energy_prev
        e_edge_next <- e_edge_cur
      }

      basis_now <- subspace_basis(Z_next_t, d_eff)
      cross_q <- basis_now$rot %*%
        tcrossprod(basis_now$centered_t, basis_prev$centered_t) %*%
        t(basis_prev$rot)
      sub_delta <- sqrt(max(
        0.0,
        1.0 - sum(cross_q * cross_q) / as.numeric(d_eff)
      ))
      if (abs(sub_delta - subspace_tol) < 1e-7 || sub_delta < 1e-6) {
        q_prev_exact <- qr.Q(qr(sweep(t(Z_cur_t), 2L, rowMeans(Z_cur_t), "-")))
        q_now_exact <- qr.Q(qr(sweep(t(Z_next_t), 2L, rowMeans(Z_next_t), "-")))
        cross_q <- crossprod(q_now_exact, q_prev_exact)
        sub_delta <- sqrt(max(
          0.0,
          1.0 - sum(cross_q * cross_q) / as.numeric(d_eff)
        ))
      }
      rel_drop <- (energy_prev - energy_now) / (abs(energy_prev) + 1e-12)
      n_comp <- if (isTRUE(check_connectivity)) {
        count_components(n, u_indptr, u_indices, wu_next)
      } else {
        n_comp0
      }

      traj_list[[length(traj_list) + 1L]] <- data.frame(
        iter = as.integer(it),
        energy = energy_now,
        rel_energy_drop = rel_drop,
        subspace_delta = sub_delta,
        n_components = n_comp,
        max_cg_rel_residual = sa$max_rel_res,
        cg_iters = iter_cg_iters
      )

      we_cur <- we_next
      ws_cur <- ws_next
      wu_cur <- wu_next
      w_cell_cur <- w_cell_next
      Z_cur_t <- Z_next_t
      W_g <- W_next
      XWg_cur_t <- XWg_next_t
      P_cur_t <- P_next_t
      R_cur_t <- R_next_t
      sub_cur <- sub_next
      energy_prev <- energy_now
      e_edge_cur <- e_edge_next
      basis_prev <- basis_now

      if (it >= 4L && abs(rel_drop) < energy_tol && sub_delta < subspace_tol) {
        break
      }
    }
  }

  traj <- do.call(rbind, traj_list)
  n_comp_final <- count_components(n, u_indptr, u_indices, wu_cur)
  traj$n_components[nrow(traj)] <- n_comp_final

  core_emb <- t(Z_cur_t)
  if (dual_mode == "none") {
    emb <- core_emb
  } else if (has_spatial && omega_eff > 0.0) {
    tol_ro <- if (isTRUE(inexact_cg)) {
      max(as.numeric(cg_tol), 5e-4)
    } else {
      as.numeric(cg_tol)
    }
    sm_res <- solve_cg(
      wu_cur,
      Z_cur_t,
      0.0,
      Z_cur_t,
      tol_override = tol_ro,
      lam_override = 0.4 * lam_eff,
      is_spatial = FALSE
    )
    rhs_s_t <- if (dual_mode == "zm_xwg") XWg_cur_t else Z_cur_t
    ss_res <- solve_cg(
      ws_cur,
      rhs_s_t,
      0.0,
      Z_cur_t,
      tol_override = tol_ro,
      lam_override = lam_eff,
      is_spatial = TRUE
    )
    total_cg_iters <- total_cg_iters +
      as.integer(sm_res$total_iters) +
      as.integer(ss_res$total_iters)
    if (gate_active) {
      emb <- fuse_views_per_cell(
        t(sm_res$Z_t),
        t(ss_res$Z_t),
        w_cell_cur,
        d = d_eff,
        alpha = alpha_temper
      )
    } else {
      w_s <- 0.5 * omega_eff
      emb <- fuse_views_fast(
        list(t(sm_res$Z_t), t(ss_res$Z_t)),
        c(1.0 - w_s, w_s),
        d = d_eff,
        alpha = alpha_temper
      )
    }
  } else {
    emb <- fuse_views_fast(
      list(core_emb),
      c(1.0),
      d = d_eff,
      alpha = alpha_temper
    )
  }

  if (!is.null(unit_op$rownames)) {
    rownames(emb) <- unit_op$rownames
    rownames(core_emb) <- unit_op$rownames
  }
  colnames(emb) <- paste0("REALM_", seq_len(d_eff))
  colnames(core_emb) <- paste0("REALM_", seq_len(d_eff))
  if (!is.null(unit_op$colnames)) {
    rownames(W_g) <- unit_op$colnames
  }
  colnames(W_g) <- paste0("REALM_", seq_len(d_eff))

  e_vals <- traj$energy
  is_mono <- if (length(e_vals) <= 1L) TRUE else all(diff(e_vals) <= 1e-8)

  affinity_out <- NULL
  expr_affinity_out <- NULL
  spat_affinity_out <- NULL
  if (isTRUE(return_graphs)) {
    cell_names <- unit_op$rownames
    dim_names <- if (!is.null(cell_names)) {
      list(cell_names, cell_names)
    } else {
      NULL
    }
    affinity_out <- Matrix::drop0(methods::new(
      "dgCMatrix",
      i = as.integer(u_indices),
      p = as.integer(u_indptr),
      x = as.numeric(wu_cur),
      Dim = c(as.integer(n), as.integer(n))
    ))
    expr_affinity_out <- methods::new(
      "dgCMatrix",
      i = as.integer(Ae0@i),
      p = as.integer(Ae0@p),
      x = as.numeric(we_cur),
      Dim = c(as.integer(n), as.integer(n))
    )
    if (!is.null(dim_names)) {
      dimnames(affinity_out) <- dim_names
      dimnames(expr_affinity_out) <- dim_names
    }
    if (has_spatial) {
      spat_affinity_out <- methods::new(
        "dgCMatrix",
        i = as.integer(As0@i),
        p = as.integer(As0@p),
        x = as.numeric(ws_cur),
        Dim = c(as.integer(n), as.integer(n))
      )
      if (!is.null(dim_names)) {
        dimnames(spat_affinity_out) <- dim_names
      }
    }
  }

  list(
    embedding = emb,
    gene_basis = W_g,
    trajectory = traj,
    n_iters_run = nrow(traj) - 1L,
    total_cg_iters = total_cg_iters,
    max_cg_rel_residual = max(traj$max_cg_rel_residual),
    cg_converged = cg_all_converged,
    energy_init = e_vals[1L],
    energy_final = e_vals[length(e_vals)],
    energy_monotone = is_mono,
    n_components_init = n_comp0,
    n_components_final = n_comp_final,
    wall_seconds = proc.time()[["elapsed"]] - t0,
    backend = backend_name,
    openmp_threads = as.integer(omp_info$max_threads),
    omega_eff = as.numeric(omega_eff),
    lam_eff = as.numeric(lam_eff),
    k_spat_eff = as.integer(k_spat_eff),
    k_macro = if (!is.null(P_cur_t)) as.integer(nrow(P_cur_t)) else 0L,
    r2_self = as.numeric(r2_self),
    spatial_trust = if (has_spatial) as.numeric(w_cell_cur) else NULL,
    core_embedding = core_emb,
    affinity = affinity_out,
    expression_affinity = expr_affinity_out,
    spatial_affinity = spat_affinity_out
  )
}
