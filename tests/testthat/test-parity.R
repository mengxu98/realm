make_deterministic_parity_fixture <- function(n = 120L, g = 40L) {
  i <- seq_len(n)
  j <- seq_len(g)
  grp <- floor(((i - 1L) * 3L) / n)
  coords <- cbind(
    (grp * 4.0) + cos(0.7 * i) * 0.6 + 0.15 * sin(1.9 * i),
    sin(0.5 * i) * 0.6 + 0.15 * cos(2.3 * i)
  )
  X <- outer(grp + 1.0, j, function(a, b) 1.5 * cos(0.35 * a * b)) +
    outer(i, j, function(a, b) 0.45 * sin(0.17 * a + 0.29 * b)) +
    outer(i, j, function(a, b) 0.25 * cos(0.61 * a * ((b %% 5) + 1.0)))
  list(X = X, coords = coords)
}

test_that("realm matches deterministic parity fixture (non-spatial)", {
  dat <- make_deterministic_parity_fixture()
  res <- realm(
    dat$X,
    coords = NULL,
    d = 8L,
    omega = 0.0,
    lam = 3.5,
    k_spat = 6L,
    k_expr = 12L,
    seed = 11L,
    cores = 1L,
    check_connectivity = TRUE
  )
  expect_true(res$energy_monotone)
  expect_true(res$cg_converged)
  expect_equal(res$n_components_final, res$n_components_init)
  expect_equal(res$k_macro, 3L)
  expect_equal(res$n_iters_run, 5L)
  expect_equal(res$energy_init, -11.6481384, tolerance = 1e-3)
  expect_equal(res$energy_final, -22.4467950, tolerance = 1e-3)
  dists <- as.numeric(stats::dist(res$embedding))
  expect_equal(mean(dists), 3.602577, tolerance = 1e-3)
  expect_equal(stats::median(dists), 4.617238, tolerance = 1e-3)
  expect_equal(unname(stats::quantile(dists, 0.9)), 5.166597, tolerance = 1e-3)
})

test_that("realm matches deterministic parity fixture (spatial)", {
  dat <- make_deterministic_parity_fixture()
  res <- realm(
    dat$X,
    coords = dat$coords,
    d = 8L,
    omega = 0.6,
    lam = 3.5,
    k_spat = 6L,
    k_expr = 12L,
    seed = 11L,
    cores = 1L,
    check_connectivity = TRUE
  )
  expect_true(res$energy_monotone)
  expect_true(res$cg_converged)
  expect_equal(res$n_components_final, res$n_components_init)
  expect_equal(res$k_macro, 3L)
  expect_equal(res$n_iters_run, 5L)
  expect_equal(res$energy_init, -5.8606566, tolerance = 1e-3)
  expect_equal(res$energy_final, -16.9236502, tolerance = 1e-3)
  dists <- as.numeric(stats::dist(res$embedding))
  expect_equal(mean(dists), 3.535587, tolerance = 1e-3)
  expect_equal(stats::median(dists), 4.725518, tolerance = 1e-3)
  expect_equal(unname(stats::quantile(dists, 0.9)), 5.070504, tolerance = 1e-3)
})
