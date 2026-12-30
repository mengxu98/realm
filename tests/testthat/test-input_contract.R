test_that("the public interface exposes fitting and manifold utilities", {
  expect_setequal(
    getNamespaceExports("realm"),
    c(
      "build_local_affinity_graph",
      "estimate_spatial_weight",
      "realm",
      "realm_logo"
    )
  )
})

test_that("invalid flags, unknown options and oversized sparse graphs fail early", {
  x <- matrix(seq_len(400) %% 37, nrow = 40)
  expect_error(realm(x, d = 4, return_graphs = NA), "return_graphs")
  expect_error(realm(x, d = 4, local_bandwidth = 1), "local_bandwidth")
  expect_error(realm(x, d = 4, spatial_noise_kappa = -1), "spatial_noise_kappa")
  expect_error(realm(x, retun_graphs = TRUE), "retun_graphs")
  huge <- Matrix::sparseMatrix(i = 1L, j = 1L, x = 1, dims = c(65537L, 512L))
  expect_error(build_local_affinity_graph(huge), "256 MiB")
})

test_that("fitting rejects ambiguous scalar options", {
  x <- matrix(seq_len(400) %% 37, nrow = 40)
  for (value in list(0, 1.5, TRUE, Inf, NA, c(1L, 2L))) {
    expect_error(realm(x, cores = value), "cores")
  }
  expect_error(realm(x, k_spat = TRUE), "k_spat")
  expect_error(realm(x, omega = "0.5"), "omega")
  expect_error(realm(x, dual_readout = c("none", "zm_z")), "dual_readout")
  expect_error(realm(x, n_jobs = 1), "cores")
})

test_that("named coordinates follow expression rows for fitting and calibration", {
  set.seed(7L)
  x <- matrix(stats::rnorm(2400), 80L)
  xy <- matrix(stats::rnorm(160), 80L)
  rownames(x) <- rownames(xy) <- paste0("cell", seq_len(80L))
  shuffled <- xy[80:1, ]
  fit <- realm(x, xy, d = 4, omega = 0.55)
  expect_identical(
    realm(x, shuffled, d = 4, omega = 0.55)$embedding,
    fit$embedding
  )
  expect_identical(
    realm(x, as.data.frame(unname(xy)), d = 4, omega = 0.55)$embedding,
    fit$embedding
  )
  expect_identical(
    estimate_spatial_weight(x, xy),
    estimate_spatial_weight(x, shuffled)
  )
  for (bad in c("unknown", "cell1", NA_character_, "")) {
    rownames(shuffled)[1] <- bad
    expect_error(realm(x, shuffled, d = 4), "coords")
    expect_error(estimate_spatial_weight(x, shuffled), "coords")
  }
})

test_that("spatial coordinates have two or three dimensions", {
  x <- matrix(sin(seq_len(600)), 50, 12)
  for (cols in c(1L, 4L)) {
    xy <- x[, seq_len(cols), drop = FALSE]
    expect_error(realm(x, coords = xy, d = 4L), "2 or 3 columns")
    expect_error(estimate_spatial_weight(x, xy), "2 or 3 columns")
  }
  xy <- x[, 1:3]
  expect_true(is.finite(estimate_spatial_weight(x, xy)$omega))
  expect_equal(nrow(realm(x, coords = xy, d = 4L)$embedding), nrow(x))
})
