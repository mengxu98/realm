make_synthetic_spatial <- function(n = 240L, g = 80L, seed = 7L) {
  set.seed(seed)
  n_half <- as.integer(n / 2L)
  coords <- rbind(
    cbind(stats::rnorm(n_half, 0, 0.6), stats::rnorm(n_half, 0, 0.6)),
    cbind(stats::rnorm(n - n_half, 4, 0.6), stats::rnorm(n - n_half, 0, 0.6))
  )
  w1 <- matrix(stats::rnorm(3L * g), nrow = 3L, ncol = g)
  w2 <- matrix(stats::rnorm(3L * g), nrow = 3L, ncol = g)
  x1 <- matrix(stats::rnorm(n_half * 3L), nrow = n_half, ncol = 3L) %*%
    w1 +
    2.0 +
    matrix(stats::rnorm(n_half * g, 0, 0.3), nrow = n_half, ncol = g)
  x2 <- matrix(
    stats::rnorm((n - n_half) * 3L),
    nrow = n - n_half,
    ncol = 3L
  ) %*%
    w2 -
    2.0 +
    matrix(stats::rnorm((n - n_half) * g, 0, 0.3), nrow = n - n_half, ncol = g)
  X <- rbind(x1, x2)
  rownames(X) <- paste0("Cell", seq_len(n))
  colnames(X) <- paste0("Gene", seq_len(g))
  rownames(coords) <- rownames(X)
  colnames(coords) <- c("x", "y")
  list(X = X, coords = coords)
}

test_that("realm spatial mode preserves monotonicity, orthonormality, and connectivity", {
  dat <- make_synthetic_spatial()
  res <- realm(
    dat$X,
    coords = dat$coords,
    d = 12L,
    check_connectivity = TRUE,
    seed = 11L
  )
  expect_equal(dim(res$embedding), c(240L, 12L))
  expect_equal(dim(res$gene_basis), c(80L, 12L))
  expect_true(res$energy_monotone)
  expect_lte(res$energy_final, res$energy_init + 1e-8)
  expect_equal(res$n_components_final, res$n_components_init)
  expect_lt(res$trajectory$max_cg_rel_residual[nrow(res$trajectory)], 1e-4)
  expect_equal(dim(res$core_embedding), c(240L, 12L))
  gram <- crossprod(res$gene_basis)
  expect_lt(max(abs(gram - diag(12L))), 1e-6)
})

test_that("realm non-spatial scRNA-seq mode works without coordinates", {
  dat <- make_synthetic_spatial()
  res <- realm(dat$X, coords = NULL, omega = 0.0, d = 10L, seed = 19L)
  expect_equal(dim(res$embedding), c(240L, 10L))
  expect_true(res$energy_monotone)
  expect_lt(res$trajectory$max_cg_rel_residual[nrow(res$trajectory)], 1e-4)
})

test_that("realm.Seurat integrates cleanly with Seurat v4/v5 objects", {
  skip_if_not_installed("SeuratObject")
  dat <- make_synthetic_spatial(n = 180L, g = 60L, seed = 13L)
  counts <- Matrix::Matrix(pmax(round(exp(t(dat$X) * 0.2)), 0), sparse = TRUE)
  obj <- SeuratObject::CreateSeuratObject(counts = counts)
  if ("LayerData" %in% getNamespaceExports("SeuratObject")) {
    SeuratObject::LayerData(obj, layer = "data") <- Matrix::Matrix(
      t(dat$X),
      sparse = TRUE
    )
  } else {
    obj <- SeuratObject::SetAssayData(
      obj,
      slot = "data",
      new.data = Matrix::Matrix(t(dat$X), sparse = TRUE)
    )
  }
  obj$x <- dat$coords[, 1]
  obj$y <- dat$coords[, 2]
  obj <- realm(obj, d = 10L, seed = 11L, verbose = FALSE)
  expect_true("realm" %in% SeuratObject::Reductions(obj))
  emb <- SeuratObject::Embeddings(obj, "realm")
  expect_equal(dim(emb), c(180L, 10L))
  expect_true(obj[["realm"]]@misc$energy_monotone)
  expect_true(
    obj[["realm"]]@misc$omega >= 0.0 && obj[["realm"]]@misc$omega <= 0.85
  )
  expect_true(obj[["realm"]]@misc$lam >= 2.5 && obj[["realm"]]@misc$lam <= 9.0)

  obj_g <- realm(
    obj,
    d = 10L,
    seed = 11L,
    return_graphs = TRUE,
    verbose = FALSE
  )
  expect_true("realm_affinity" %in% SeuratObject::Graphs(obj_g))
  expect_true("realm_expression_affinity" %in% SeuratObject::Graphs(obj_g))
  expect_true("realm_spatial_affinity" %in% SeuratObject::Graphs(obj_g))
})

test_that("realm return_graphs exports symmetric positive learned affinity graphs", {
  dat <- make_synthetic_spatial()
  r0 <- realm(dat$X, coords = dat$coords, d = 10L, seed = 11L)
  rg <- realm(
    dat$X,
    coords = dat$coords,
    d = 10L,
    seed = 11L,
    return_graphs = TRUE
  )
  expect_null(r0$affinity)
  expect_null(r0$expression_affinity)
  expect_null(r0$spatial_affinity)
  expect_equal(rg$embedding, r0$embedding, tolerance = 1e-12)
  expect_s4_class(rg$affinity, "dgCMatrix")
  expect_s4_class(rg$expression_affinity, "dgCMatrix")
  expect_s4_class(rg$spatial_affinity, "dgCMatrix")
  expect_equal(dim(rg$affinity), c(240L, 240L))
  expect_true(all(rg$affinity@x > 0))
  expect_lt(max(abs(rg$affinity - Matrix::t(rg$affinity))), 1e-12)
  w_tr <- if (!is.null(rg$spatial_trust)) {
    rg$spatial_trust
  } else {
    rep(rg$omega_eff, nrow(dat$X))
  }
  W_ij <- 0.5 * outer(w_tr, w_tr, "+")
  fused <- W_ij *
    as.matrix(rg$spatial_affinity) +
    (1.0 - W_ij) * as.matrix(rg$expression_affinity)
  expect_lt(max(abs(as.matrix(rg$affinity) - fused)), 1e-12)

  r_ns <- realm(
    dat$X,
    coords = NULL,
    omega = 0.0,
    d = 10L,
    seed = 11L,
    return_graphs = TRUE
  )
  expect_null(r_ns$spatial_affinity)
  expect_lt(max(abs(r_ns$affinity - r_ns$expression_affinity)), 1e-12)
})

test_that("realm_logo returns printable logo object", {
  lg <- realm_logo(unicode = FALSE)
  expect_s3_class(lg, "realm_logo")
  expect_output(print(lg))
})

test_that("subspace basis matches QR and handles rank-deficient inputs", {
  set.seed(41L)
  Z1_t <- matrix(stats::rnorm(12L * 300L), nrow = 12L, ncol = 300L)
  Z2_t <- Z1_t +
    0.15 * matrix(stats::rnorm(12L * 300L), nrow = 12L, ncol = 300L)
  b1 <- realm:::subspace_basis(Z1_t, 12L)
  b2 <- realm:::subspace_basis(Z2_t, 12L)
  cross_fast <- b2$rot %*%
    tcrossprod(b2$centered_t, b1$centered_t) %*%
    t(b1$rot)
  delta_fast <- sqrt(max(0.0, 1.0 - sum(cross_fast * cross_fast) / 12.0))

  q1 <- qr.Q(qr(sweep(t(Z1_t), 2L, rowMeans(Z1_t), "-")))
  q2 <- qr.Q(qr(sweep(t(Z2_t), 2L, rowMeans(Z2_t), "-")))
  cross_qr <- crossprod(q2, q1)
  delta_qr <- sqrt(max(0.0, 1.0 - sum(cross_qr * cross_qr) / 12.0))
  expect_lt(abs(delta_fast - delta_qr), 1e-12)

  Z_rd <- Z1_t
  Z_rd[12L, ] <- Z_rd[1L, ]
  b_rd <- realm:::subspace_basis(Z_rd, 12L)
  expect_equal(b_rd$rot, diag(12L))
  expect_equal(dim(b_rd$centered_t), c(12L, 300L))
})

test_that("build_local_affinity_graph constructs symmetric positive dgCMatrix with dimnames", {
  dat <- make_synthetic_spatial(n = 180L, g = 60L, seed = 13L)
  res <- realm(dat$X, coords = dat$coords, d = 10L, seed = 11L)
  A_loc <- build_local_affinity_graph(res$embedding, k = 15L, seed = 11L)
  expect_s4_class(A_loc, "dgCMatrix")
  expect_equal(dim(A_loc), c(180L, 180L))
  expect_equal(rownames(A_loc), rownames(dat$X))
  expect_equal(colnames(A_loc), rownames(dat$X))
  expect_true(all(A_loc@x > 0))
  expect_lt(max(abs(A_loc - Matrix::t(A_loc))), 1e-12)
})

test_that("diffuse_embedding preserves identity at zero and smooths for positive steps", {
  dat <- make_synthetic_spatial(n = 180L, g = 60L, seed = 13L)
  res <- realm(
    dat$X,
    coords = dat$coords,
    d = 10L,
    seed = 11L,
    return_graphs = TRUE
  )
  Z0 <- diffuse_embedding(res$embedding, res$affinity, omega = 0.0, steps = 2L)
  Z_zero <- diffuse_embedding(
    res$embedding,
    res$affinity,
    omega = 0.6,
    steps = 0L
  )
  expect_identical(Z0, res$embedding)
  expect_identical(Z_zero, res$embedding)

  Z_sm <- diffuse_embedding(
    res$embedding,
    res$affinity,
    omega = 0.6,
    steps = 2L
  )
  expect_equal(dim(Z_sm), dim(res$embedding))
  expect_equal(dimnames(Z_sm), dimnames(res$embedding))
  expect_true(all(is.finite(Z_sm)))
  expect_lt(stats::var(as.numeric(Z_sm)), stats::var(as.numeric(res$embedding)))
  expect_error(diffuse_embedding(
    res$embedding,
    res$affinity,
    omega = 1.5,
    steps = 1L
  ))
  expect_error(diffuse_embedding(
    res$embedding,
    res$affinity,
    omega = 0.6,
    steps = -1L
  ))
})

test_that("check_single_cluster distinguishes linear-gradient null from structured tissue", {
  set.seed(73L)
  n <- 240L
  g <- 50L
  coords_null <- matrix(stats::runif(n * 2L, 0, 10), nrow = n, ncol = 2L)
  X_null <- outer(coords_null[, 1L], stats::rnorm(g, 0, 0.8)) +
    matrix(stats::rnorm(n * g), nrow = n, ncol = g)
  fake_labels <- rep(1:3, each = n / 3L)
  g_null <- check_single_cluster(
    X_null,
    coords_null,
    labels = fake_labels,
    k = 16L,
    n_permutations = 19L,
    seed = 11L
  )
  expect_true(g_null$is_single_cluster)
  expect_false(g_null$has_structure)
  expect_true(all(g_null$labels == 0L))

  dat <- make_synthetic_spatial(n = 240L, g = 60L, seed = 7L)
  cand_labels <- rep(1:2, each = 120L)
  g_str <- check_single_cluster(
    dat$X,
    dat$coords,
    labels = cand_labels,
    k = 16L,
    n_permutations = 19L,
    seed = 11L
  )
  expect_false(g_str$is_single_cluster)
  expect_true(g_str$has_structure)
  expect_identical(g_str$labels, cand_labels)

  g_str_sp <- check_single_cluster(
    Matrix::Matrix(dat$X, sparse = TRUE),
    dat$coords,
    labels = cand_labels,
    k = 16L,
    n_permutations = 19L,
    seed = 11L
  )
  expect_equal(g_str$mean_coherence, g_str_sp$mean_coherence, tolerance = 1e-12)
  expect_equal(g_str$max_coherence, g_str_sp$max_coherence, tolerance = 1e-12)
})

test_that("realm inexact_cg reduces CG iterations while preserving embedding", {
  dat <- make_synthetic_spatial(n = 240L, g = 80L, seed = 7L)
  r_ex <- realm(
    dat$X,
    coords = dat$coords,
    d = 12L,
    seed = 11L,
    inexact_cg = FALSE,
    mixed_precision_pcg = FALSE,
    cg_tol = 1e-6
  )
  r_in <- realm(
    dat$X,
    coords = dat$coords,
    d = 12L,
    seed = 11L,
    inexact_cg = TRUE,
    mixed_precision_pcg = TRUE
  )
  expect_true(r_in$energy_monotone)
  expect_true(r_in$cg_converged)
  expect_lte(r_in$total_cg_iters, r_ex$total_cg_iters)
  sv <- svd(crossprod(r_in$embedding, r_ex$embedding))
  expect_lt(
    max(abs(r_in$embedding %*% (sv$u %*% t(sv$v)) - r_ex$embedding)),
    2e-2
  )
})

test_that("realm supports d > 30 and rejects legacy n_jobs parameter", {
  dat <- make_synthetic_spatial(n = 120L, g = 80L, seed = 13L)
  res <- realm(
    dat$X,
    coords = dat$coords,
    d = 32L,
    max_iters = 3L,
    seed = 11L,
    cores = 2L
  )
  expect_equal(dim(res$embedding), c(120L, 32L))
  expect_equal(dim(res$gene_basis), c(80L, 32L))
  expect_true(res$energy_monotone)
  expect_true(res$cg_converged)
  expect_error(realm(dat$X, coords = dat$coords, d = 8L, n_jobs = 2L), "cores")
})

test_that("realm omega = 'auto' estimates adaptive Noise2Self spatial weight", {
  set.seed(7L)
  k_dom <- 6L
  per_dom <- 50L
  n <- k_dom * per_dom
  g <- 80L
  cx <- c(0, 5, 10, 0, 5, 10)
  cy <- c(0, 0, 0, 5, 5, 5)
  coords <- do.call(
    rbind,
    lapply(seq_len(k_dom), function(c) {
      cbind(
        stats::rnorm(per_dom, cx[c], 0.6),
        stats::rnorm(per_dom, cy[c], 0.6)
      )
    })
  )
  mus <- matrix(stats::rnorm(k_dom * g, 0, 1.2), nrow = k_dom, ncol = g)
  X <- do.call(
    rbind,
    lapply(seq_len(k_dom), function(c) {
      sweep(
        matrix(stats::rnorm(per_dom * g, 0, 1.5), nrow = per_dom, ncol = g),
        2L,
        mus[c, ],
        "+"
      )
    })
  )
  est_str <- estimate_spatial_weight(
    X,
    coords,
    k_spat = "auto",
    seed = 11L,
    cores = 2L
  )
  set.seed(11L)
  coords_shuf <- coords[sample.int(n), , drop = FALSE]
  est_null <- estimate_spatial_weight(
    X,
    coords_shuf,
    k_spat = "auto",
    seed = 11L,
    cores = 2L
  )
  expect_true(
    est_null$omega >= 0.0 &&
      est_null$omega < est_str$omega &&
      est_str$omega <= 0.65
  )
  expect_lt(est_null$omega, 0.15)
  expect_gt(est_str$omega, 0.50)

  r_auto <- realm(
    X,
    coords = coords,
    omega = "auto",
    lam = "auto",
    d = 10L,
    seed = 11L,
    cores = 2L
  )
  expect_equal(dim(r_auto$embedding), c(n, 10L))
  expect_true(r_auto$energy_monotone && r_auto$cg_converged)
  expect_equal(r_auto$omega_eff, est_str$omega, tolerance = 1e-12)
  expect_equal(r_auto$lam_eff, est_str$lam, tolerance = 1e-12)
  expect_equal(r_auto$k_spat_eff, est_str$k_spat)
  expect_true(r_auto$lam_eff >= 2.5 && r_auto$lam_eff <= 9.0)
  expect_equal(sqrt(mean(r_auto$embedding^2)), 1.0, tolerance = 1e-6)

  for (mode in c("zm_z", "zm_xwg", "none")) {
    rm <- realm(
      X,
      coords = coords,
      d = 10L,
      seed = 11L,
      cores = 2L,
      dual_readout = mode
    )
    expect_equal(dim(rm$embedding), c(n, 10L))
    expect_true(rm$energy_monotone)
  }

  r_ns <- realm(
    X,
    coords = NULL,
    omega = "auto",
    lam = "auto",
    d = 10L,
    seed = 11L,
    cores = 2L
  )
  expect_equal(r_ns$omega_eff, 0.0)
  expect_equal(r_ns$lam_eff, 3.5)
  expect_true(r_ns$energy_monotone)
})

test_that("realm v4 components and ablation flags work cleanly", {
  dat <- make_synthetic_spatial(n = 240L, g = 80L, seed = 7L)
  r_full <- realm(
    dat$X,
    coords = dat$coords,
    d = 10L,
    omega = 0.5,
    seed = 11L,
    cores = 2L
  )
  expect_true(r_full$energy_monotone && r_full$cg_converged)
  expect_true(r_full$r2_self >= 0.0 && r_full$r2_self <= 1.0)
  expect_equal(length(r_full$spatial_trust), 240L)
  expect_true(all(r_full$spatial_trust > 0.0))
  expect_true(all(r_full$spatial_trust <= r_full$omega_eff + 1e-12))

  r_ng <- realm(
    dat$X,
    coords = dat$coords,
    d = 10L,
    omega = 0.5,
    seed = 11L,
    cores = 2L,
    spatial_gate_eta = 0.0,
    return_graphs = TRUE
  )
  expect_true(r_ng$energy_monotone)
  expect_equal(r_ng$spatial_trust, rep(r_ng$omega_eff, 240L), tolerance = 1e-12)
  fused <- r_ng$omega_eff *
    r_ng$spatial_affinity +
    (1.0 - r_ng$omega_eff) * r_ng$expression_affinity
  expect_lt(max(abs(r_ng$affinity - fused)), 1e-12)

  for (args in list(
    list(freeze_p = TRUE),
    list(schatten_kappa_lam = 0.0),
    list(eb_shrink = 0.0),
    list(subspace_rank = 0L),
    list(use_macro = FALSE),
    list(update_edges = FALSE)
  )) {
    ra <- do.call(
      realm,
      c(
        list(
          object = dat$X,
          coords = dat$coords,
          d = 10L,
          seed = 11L,
          cores = 2L
        ),
        args
      )
    )
    expect_equal(dim(ra$embedding), c(240L, 10L))
    expect_true(ra$energy_monotone && ra$cg_converged)
  }
})

test_that("realm sparse implicit-centering matches dense input", {
  set.seed(17L)
  n <- 220L
  g <- 120L
  coords <- cbind(
    stats::rnorm(n, ifelse(seq_len(n) <= n / 2L, 0, 4), 0.6),
    stats::rnorm(n, 0, 0.6)
  )
  X_sp <- Matrix::rsparsematrix(n, g, density = 0.08)
  X_sp[seq_len(n / 2L), seq_len(15L)] <- abs(
    X_sp[seq_len(n / 2L), seq_len(15L)]
  ) +
    1.0
  X_sp <- methods::as(Matrix::drop0(X_sp), "dgCMatrix")
  rownames(X_sp) <- paste0("C", seq_len(n))
  colnames(X_sp) <- paste0("G", seq_len(g))
  X_dn <- as.matrix(X_sp)

  op_sp <- realm:::make_unit_matrix_op(X_sp)
  op_dn <- realm:::make_unit_matrix_op(X_dn)
  expect_true(op_sp$is_sparse)
  expect_false(op_dn$is_sparse)
  expect_equal(op_sp$norm2, op_dn$norm2, tolerance = 1e-10)
  W <- matrix(stats::rnorm(g * 6L), nrow = g, ncol = 6L)
  Z <- matrix(stats::rnorm(n * 6L), nrow = n, ncol = 6L)
  expect_equal(op_sp$mm_xw(W), op_dn$mm_xw(W), tolerance = 1e-10)
  expect_equal(op_sp$mm_xtz(Z), op_dn$mm_xtz(Z), tolerance = 1e-10)
  expect_equal(op_sp$gram(), op_dn$gram(), tolerance = 1e-10)

  est_sp <- estimate_spatial_weight(X_sp, coords, seed = 11L, cores = 2L)
  est_dn <- estimate_spatial_weight(X_dn, coords, seed = 11L, cores = 2L)
  expect_equal(est_sp$omega, est_dn$omega, tolerance = 1e-5)
  expect_equal(est_sp$lam, est_dn$lam, tolerance = 1e-5)

  r_sp <- realm(X_sp, coords = coords, d = 10L, seed = 11L, cores = 2L)
  r_dn <- realm(X_dn, coords = coords, d = 10L, seed = 11L, cores = 2L)
  expect_true(r_sp$energy_monotone && r_sp$cg_converged)
  expect_equal(dim(r_sp$embedding), c(n, 10L))
  expect_equal(rownames(r_sp$embedding), rownames(X_sp))
  expect_equal(rownames(r_sp$gene_basis), colnames(X_sp))
  expect_equal(r_sp$energy_final, r_dn$energy_final, tolerance = 1e-3)
})
