test_that("spatial fits and auxiliary graphs are invariant to the OpenMP limit", {
  set.seed(530L)
  n <- 2053L
  x <- matrix(stats::rnorm(n * 96L), n)
  xy <- matrix(stats::rnorm(n * 2L), n)
  sparse_x <- x
  sparse_x[abs(x) < 1.65] <- 0
  initial <- openmp_info()
  for (input in list(x, Matrix::Matrix(sparse_x, sparse = TRUE))) {
    fit <- function(cores) {
      realm(
        input,
        coords = xy,
        d = 20L,
        seed = 19L,
        cores = cores,
        mixed_precision_pcg = is.matrix(input),
        max_iters = 3L,
        return_graphs = TRUE
      )
    }
    baseline <- fit(1L)
    expect_identical(openmp_info(), initial)
    for (cores in c(2L, 4L, 8L)) {
      result <- fit(cores)
      expected <- if (initial$has_openmp) {
        thisutils::detect_cores(max_threads = cores)
      } else {
        1L
      }
      expect_identical(result$openmp_threads, as.integer(expected))
      fields <- setdiff(names(result), c("wall_seconds", "openmp_threads"))
      expect_identical(result[fields], baseline[fields])
      expect_identical(openmp_info(), initial)
    }
  }
  expect_identical(
    estimate_spatial_weight(x, xy, cores = 1L),
    estimate_spatial_weight(x, xy, cores = 4L)
  )
  expect_identical(openmp_info(), initial)
  expect_identical(
    build_local_affinity_graph(x, cores = 1L),
    build_local_affinity_graph(x, cores = 4L)
  )
  expect_identical(openmp_info(), initial)
  expect_error(estimate_spatial_weight(x, xy[-1L, ], cores = 1L))
  expect_identical(openmp_info(), initial)
})

test_that("spatial neighbors resolve distance ties by row", {
  i <- 0:192
  xy <- cbind(i %% 17, i %/% 17)
  xy[i %% 23 == 0, ] <- 0
  distances <- as.matrix(stats::dist(xy))
  diag(distances) <- Inf
  expected <- matrix(FALSE, length(i), length(i))
  for (j in seq_along(i)) {
    expected[j, order(distances[j, ], i)[1:6]] <- TRUE
  }
  graph <- build_local_affinity_graph(xy, k = 6L, cores = 2L)
  expect_identical(unname(as.matrix(graph)) != 0, expected | t(expected))
})

test_that("proposals match recorded decisions without changing the R random stream", {
  set.seed(391L)
  x <- matrix(stats::rnorm(124L * 45L), 124L)
  xy <- matrix(0:247, ncol = 2L, byrow = TRUE)
  before <- .Random.seed
  result <- realm(x, coords = xy, seed = 29L, cores = 2L)
  expect_identical(.Random.seed, before)
  expect_true(result$cg_converged && result$n_iters_run > 0)
  trial <- result$trajectory[-1L, ]
  prev <- head(result$trajectory$energy, -1L)
  rollback <- !is.finite(trial$proposal) | trial$proposal > prev + 1e-8
  expect_identical(as.logical(trial$rollback), rollback)
  expect_identical(trial$energy, ifelse(rollback, prev, trial$proposal))
})
