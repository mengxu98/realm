test_that("matrix defaults match the shared fitting configuration", {
  expected <- list(
    adaptive_rank = TRUE,
    alpha_temper = 0.08,
    beta = 0.5,
    cg_tol = 1e-05,
    check_connectivity = FALSE,
    cores = 8L,
    d = 20L,
    dual_readout = "zm_z",
    eb_shrink = 1.5,
    energy_tol = 5e-05,
    freeze_p = FALSE,
    gamma = 0.15,
    inexact_cg = TRUE,
    k_expr = 15L,
    k_spat = "auto",
    lam = "auto",
    local_bandwidth = TRUE,
    macro_resolution = 0.6,
    max_iters = 6L,
    mixed_precision_pcg = TRUE,
    omega = "auto",
    p_inner_steps = 2L,
    return_graphs = FALSE,
    schatten_kappa_lam = 0.07,
    schatten_p = 1.5,
    seed = 11L,
    spatial_gate_eta = 2.5,
    spatial_noise_kappa = 1.5,
    subspace_rank = 3L,
    subspace_tol = 0.001,
    tilde_eta_e = 3.0,
    tilde_eta_s = 5.0,
    tilde_tau = 0.25,
    update_basis = TRUE,
    update_edges = TRUE,
    use_macro = TRUE,
    warm_start = TRUE
  )
  args <- formals(getS3method("realm", "default"))
  actual <- args[setdiff(names(args), c("object", "coords", "..."))]
  expect_setequal(names(actual), names(expected))
  expect_identical(lapply(actual[names(expected)], eval), expected)
})

test_that("default calibration and five update steps match the shared example", {
  i <- 0:256
  x <- outer(i, 1:48, function(a, b) {
    ((a * 31 + b * 19 + a * b) %% 149) / 128 + 4 * ((a %/% 86) == (b %% 3))
  })
  fit <- realm(x, coords = cbind(i %% 17, i %/% 17))
  expect_identical(fit$n_iters_run, 5L)
  expect_identical(fit$trajectory$iter, 0:5)
  expect_identical(fit$trajectory$edge_step, c(0, 1, 0.5, 0.5, 0.5, 1))
  expect_false(any(fit$trajectory$rollback))
  expect_identical(fit$k_spat_eff, 6L)
  expect_true(fit$cg_converged && fit$energy_monotone)
  expect_lte(abs(fit$omega_eff - 0.20457678592133624), 1e-12)
  expect_lte(abs(fit$lam_eff - 4.715418062251195), 1e-12)
  expected <- c(
    4.483239032515801,
    4.387285893691603,
    -2.850936484145737,
    -1.9452973219859109,
    -1.820676795555841
  )
  expect_lte(max(abs(fit$embedding[seq(1L, 257L, 64L), 1L] - expected)), 1e-12)
})
