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
  for (key in list("", "bad key", NA_character_, c("a", "b"))) {
    expect_error(realm(obj_g, reduction_name = key), "reduction_name")
  }
  expect_error(realm(obj_g, spatial_key = "realm"), "reduction_name")
  replaced <- unserialize(serialize(obj_g, NULL))
  graph <- replaced[["realm_affinity"]]
  graph@x <- graph@x * 0.5
  replaced[["realm_affinity"]] <- graph
  expect_error(
    realm(replaced, d = 10L, return_graphs = TRUE, verbose = FALSE),
    "already in use"
  )
  kept <- realm(replaced, d = 10L, verbose = FALSE)
  expect_identical(SeuratObject::Graphs(kept), "realm_affinity")
  expect_identical(kept[["realm_affinity"]], graph)
  expect_error(realm(obj_g, spatial_key = "missing"), "spatial_key")
  expect_error(realm(obj_g, image = "missing"), "image")
  xy <- dat$coords[180:1, ]
  reordered <- realm(obj_g, coords = xy, d = 10L, verbose = FALSE)
  expect_identical(SeuratObject::Embeddings(reordered, "realm"), emb)
  rownames(xy)[1] <- "unknown"
  expect_error(realm(obj_g, coords = xy), "coords")
  expect_length(SeuratObject::Graphs(obj_g), 3L)
  other <- realm(
    obj_g,
    reduction_name = "other",
    reduction_key = "OTHER_",
    d = 10L,
    return_graphs = TRUE,
    verbose = FALSE
  )
  plain <- realm(
    other,
    d = 10L,
    omega = 0,
    return_graphs = TRUE,
    verbose = FALSE
  )
  expect_setequal(
    setdiff(SeuratObject::Graphs(plain), SeuratObject::Graphs(obj_g)),
    paste0("other_", c("affinity", "expression_affinity", "spatial_affinity"))
  )
  expect_false("realm_spatial_affinity" %in% SeuratObject::Graphs(plain))
  expect_length(SeuratObject::Graphs(plain), 5L)
  clean <- realm(plain, d = 10L, verbose = FALSE)
  expect_length(SeuratObject::Graphs(clean), 3L)
  expect_identical(clean[["other_affinity"]], other[["other_affinity"]])
  obj[["realm_affinity"]] <- obj_g[["realm_affinity"]]
  expect_error(
    realm(obj, d = 10L, return_graphs = TRUE, verbose = FALSE),
    "already in use"
  )
  untouched <- realm(obj, d = 10L, verbose = FALSE)
  expect_identical(untouched[["realm_affinity"]], obj[["realm_affinity"]])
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

test_that("fit subspace drift matches QR for full and deficient input ranks", {
  set.seed(1L)
  x <- matrix(stats::rnorm(180L * 60L), nrow = 180L)
  for (input in list(x, x[, rep(1L, 60L)])) {
    bases <- list()
    for (rounds in 2:3) {
      fit <- realm(
        input,
        d = 8L,
        cores = 1L,
        max_iters = rounds,
        inexact_cg = FALSE,
        dual_readout = "none",
        mixed_precision_pcg = FALSE
      )
      expect_false(fit$trajectory$rollback[rounds])
      bases[[rounds - 1L]] <- qr.Q(qr(scale(fit$core_embedding, scale = FALSE)))
    }
    overlap <- crossprod(bases[[1L]], bases[[2L]])
    delta <- sqrt(max(0, 1 - sum(overlap^2) / 8))
    expect_gt(delta, 0)
    expect_equal(fit$trajectory$subspace_delta[3L], delta, tolerance = 1e-12)
  }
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

test_that("realm adaptive components and ablation flags work cleanly", {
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
