#' @title Build a local-scale symmetric k-NN affinity graph from an embedding
#'
#' @description
#' Constructs a strictly positive, symmetric sparse `dgCMatrix` affinity graph
#' from a low-dimensional embedding by row-normalizing local-scale k-NN weights
#' and symmetrizing via `(W + t(W)) / 2` (matching
#' `build_local_affinity_graph()` in `py-realm`).
#'
#' @md
#' @param embedding Numeric matrix of shape `(n, d)`.
#' @param k Neighborhood size. Default is `15L`.
#' @param seed Random seed for approximate k-NN above 8,192 observations.
#' Default is `11L`.
#' @param local_bandwidth Whether to use local self-tuning Gaussian bandwidths.
#' Default is `TRUE`.
#' @param cores Number of CPU threads. Default is `8L`.
#'
#' @return A symmetric sparse `dgCMatrix` of shape `(n, n)` with positive edge
#' weights.
#'
#' @export
#' @examples
#' set.seed(1)
#' Z <- matrix(rnorm(80 * 10), nrow = 80, ncol = 10)
#' A_local <- build_local_affinity_graph(Z, k = 15L)
#' dim(A_local)
build_local_affinity_graph <- function(
  embedding,
  k = 15L,
  seed = 11L,
  local_bandwidth = TRUE,
  cores = 8L
) {
  cpp_set_num_threads(thisutils::detect_cores(max_threads = cores))
  Z <- as.matrix(embedding)
  storage.mode(Z) <- "double"
  if (length(dim(Z)) != 2L || nrow(Z) < 2L) {
    thisutils::log_message(
      "{.arg embedding} must be a 2D numeric matrix with at least 2 rows",
      message_type = "error"
    )
  }
  A <- build_sym_knn(
    features = Z,
    k = as.integer(k),
    seed = as.integer(seed),
    local_bandwidth = isTRUE(local_bandwidth)
  )
  rn <- rownames(Z)
  if (!is.null(rn)) {
    dimnames(A) <- list(rn, rn)
  }
  A
}

#' @title Optional lazy random-walk diffusion on a learned affinity graph
#'
#' @description
#' Applies opt-in post-hoc lazy random-walk diffusion
#' \eqn{((1 - \omega) I + \omega D^{-1} A)^m Z} to a REALM embedding using a
#' learned sparse affinity matrix (for example, `res$affinity` returned when
#' `return_graphs = TRUE`). This helper is never applied automatically inside
#' [realm]. When `omega = 0` or `steps = 0`, the input embedding is returned
#' unchanged. Intended for coarse spatial tissue domains when stronger post-hoc
#' smoothing is desired; avoid applying for fine mosaic regions or single-cell
#' typing.
#'
#' @md
#' @param embedding Numeric matrix of shape `(n, d)`.
#' @param affinity Square numeric or sparse `dgCMatrix` affinity graph of shape
#' `(n, n)`.
#' @param omega Lazy diffusion weight in `[0, 1]`. Default is `0.6`.
#' @param steps Non-negative integer number of diffusion steps. Default is `2L`.
#'
#' @return Numeric matrix of the same dimensions and `dimnames` as `embedding`.
#'
#' @export
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(80 * 30), nrow = 80, ncol = 30)
#' coords <- matrix(rnorm(80 * 2), nrow = 80, ncol = 2)
#' res <- realm(X, coords = coords, d = 6L, max_iters = 3L, return_graphs = TRUE)
#' Z_smooth <- diffuse_embedding(res$embedding, res$affinity, omega = 0.6, steps = 2L)
#' dim(Z_smooth)
diffuse_embedding <- function(embedding, affinity, omega = 0.6, steps = 2L) {
  Z <- as.matrix(embedding)
  storage.mode(Z) <- "double"
  if (length(dim(Z)) != 2L) {
    thisutils::log_message(
      "{.arg embedding} must be a 2D numeric matrix",
      message_type = "error"
    )
  }
  n <- nrow(Z)
  w <- as.numeric(omega)
  m <- as.integer(steps)
  if (!is.finite(w) || w < 0.0 || w > 1.0) {
    thisutils::log_message(
      "{.arg omega} must be in [0, 1]",
      message_type = "error"
    )
  }
  if (is.na(m) || m < 0L) {
    thisutils::log_message(
      "{.arg steps} must be a non-negative integer",
      message_type = "error"
    )
  }
  A <- if (methods::is(affinity, "sparseMatrix")) {
    methods::as(affinity, "dgCMatrix")
  } else {
    Matrix::Matrix(as.matrix(affinity), sparse = TRUE)
  }
  if (nrow(A) != n || ncol(A) != n) {
    thisutils::log_message(
      "{.arg affinity} dimensions ({nrow(A)}x{ncol(A)}) do not match {.arg embedding} rows ({n})",
      message_type = "error"
    )
  }
  if (m == 0L || w == 0.0) {
    return(Z)
  }
  deg <- Matrix::rowSums(A)
  isolated <- deg <= 1e-12
  inv_deg <- ifelse(isolated, 0.0, 1.0 / deg)
  P <- Matrix::Diagonal(x = inv_deg) %*% A
  dn <- dimnames(Z)
  for (s in seq_len(m)) {
    Z_nbr <- as.matrix(P %*% Z)
    if (any(isolated)) {
      Z_nbr[isolated, ] <- Z[isolated, , drop = FALSE]
    }
    Z <- (1.0 - w) * Z + w * Z_nbr
  }
  dimnames(Z) <- dn
  Z
}

#' @title Optional permutation single-cluster guard for spatial transcriptomics
#'
#' @description
#' Tests whether expression residuals (after regressing out linear spatial
#' coordinates) exhibit stronger local spatial cosine coherence than random
#' spatial index permutations. Designed as an opt-in guard for homogeneous or
#' purely linear-gradient tissue controls where unsupervised graph clustering
#' would otherwise over-split noise into spurious domains. If `labels` is
#' supplied and no residual spatial structure exceeds the permutation null, the
#' returned `labels` vector is collapsed to a single cluster (all zeros).
#'
#' @md
#' @param object Numeric matrix or sparse `dgCMatrix` (cells by genes).
#' @param coords Numeric matrix of spatial coordinates (cells by 2 or 3).
#' @param labels Optional vector of candidate cluster labels of length `nrow(object)`.
#' @param k Spatial neighborhood size including self. Default is `16L`.
#' @param n_permutations Number of spatial permutations for the null
#' distribution. Default is `19L`.
#' @param seed Random seed. Default is `11L`.
#'
#' @return A list with elements `is_single_cluster`, `has_structure`,
#' `mean_coherence`, `null_max_mean_coherence`, `max_coherence`,
#' `null_max_coherence`, and `labels` (`NULL` if not provided).
#'
#' @export
#' @examples
#' set.seed(1)
#' coords <- matrix(runif(160 * 2, 0, 10), nrow = 160, ncol = 2)
#' X <- matrix(rnorm(160 * 30), nrow = 160, ncol = 30)
#' res <- check_single_cluster(X, coords, labels = rep(1:2, each = 80))
#' res$is_single_cluster
check_single_cluster <- function(
  object,
  coords,
  labels = NULL,
  k = 16L,
  n_permutations = 19L,
  seed = 11L
) {
  xy <- as.matrix(coords)
  storage.mode(xy) <- "double"
  if (length(dim(xy)) != 2L) {
    thisutils::log_message(
      "{.arg coords} must be a 2D numeric matrix",
      message_type = "error"
    )
  }
  n <- nrow(xy)
  if (nrow(object) != n) {
    thisutils::log_message(
      "{.arg object} and {.arg coords} must have the same number of rows",
      message_type = "error"
    )
  }
  n_perm <- as.integer(n_permutations)
  if (is.na(n_perm) || n_perm < 1L) {
    thisutils::log_message(
      "{.arg n_permutations} must be >= 1",
      message_type = "error"
    )
  }
  if (!is.null(labels) && length(labels) != n) {
    thisutils::log_message(
      "{.arg labels} must have the same length as rows of {.arg object}",
      message_type = "error"
    )
  }

  k_eff <- min(as.integer(k), n)
  if (n < 4L || k_eff < 2L) {
    return(list(
      is_single_cluster = TRUE,
      has_structure = FALSE,
      mean_coherence = 0.0,
      null_max_mean_coherence = 0.0,
      max_coherence = 0.0,
      null_max_coherence = 0.0,
      labels = if (!is.null(labels)) integer(n) else NULL
    ))
  }

  X_arr <- thisutils::as_matrix(object)
  storage.mode(X_arr) <- "double"
  design <- cbind(1.0, sweep(xy, 2L, colMeans(xy), "-"))
  resid <- qr.resid(qr(design), X_arr)
  norms <- sqrt(rowSums(resid * resid))
  resid <- resid / pmax(norms, 1e-10)
  r_norm2 <- rowSums(resid * resid)

  idx <- RANN::nn2(data = xy, query = xy, k = k_eff)$nn.idx
  denom <- as.numeric(k_eff * (k_eff - 1L))

  local_coherence <- function(nn_mat) {
    acc <- matrix(0.0, nrow = n, ncol = ncol(resid))
    n2 <- numeric(n)
    for (a in seq_len(k_eff)) {
      ia <- nn_mat[, a]
      acc <- acc + resid[ia, , drop = FALSE]
      n2 <- n2 + r_norm2[ia]
    }
    (rowSums(acc * acc) - n2) / denom
  }

  actual <- local_coherence(idx)
  set.seed(as.integer(seed) + 6107L)
  null_mat <- matrix(0.0, nrow = n_perm, ncol = n)
  for (p_idx in seq_len(n_perm)) {
    perm <- sample.int(n)
    perm_idx <- matrix(perm[idx], nrow = n, ncol = k_eff)
    null_mat[p_idx, ] <- local_coherence(perm_idx)
  }

  mean_coh <- mean(actual)
  null_max_mean <- max(rowMeans(null_mat))
  max_coh <- max(actual)
  null_max <- max(null_mat)
  has_structure <- isTRUE((mean_coh > null_max_mean) || (max_coh > null_max))

  out_labels <- if (is.null(labels)) {
    NULL
  } else if (has_structure) {
    labels
  } else {
    integer(n)
  }

  list(
    is_single_cluster = !has_structure,
    has_structure = has_structure,
    mean_coherence = mean_coh,
    null_max_mean_coherence = null_max_mean,
    max_coherence = max_coh,
    null_max_coherence = null_max,
    labels = out_labels
  )
}

make_unit_matrix_op <- function(object, sparse_threshold = 0.25) {
  is_sp <- methods::is(object, "sparseMatrix")
  n <- nrow(object)
  g <- ncol(object)
  if (n < 3L || g < 2L) {
    thisutils::log_message(
      "{.arg object} must have at least 3 observations and 2 features",
      message_type = "error"
    )
  }
  use_sparse <- FALSE
  if (is_sp) {
    X_sp <- methods::as(object, "dgCMatrix")
    density <- length(X_sp@x) / (as.double(n) * as.double(g))
    use_sparse <- density < sparse_threshold
  }
  if (use_sparse) {
    mu <- as.numeric(Matrix::colMeans(X_sp))
    X_sq <- X_sp
    X_sq@x <- X_sq@x * X_sq@x
    col_sq <- as.numeric(Matrix::colSums(X_sq))
    total_sq <- max(sum(col_sq) - as.double(n) * sum(mu * mu), 0.0)
    rms <- sqrt(total_sq / as.double(n)) + 1e-12
    inv_rms <- 1.0 / rms
    norm2 <- total_sq * (inv_rms * inv_rms)
    return(list(
      is_sparse = TRUE,
      n = n,
      g = g,
      rownames = rownames(X_sp),
      colnames = colnames(X_sp),
      X_sp = X_sp,
      mu = mu,
      rms = rms,
      inv_rms = inv_rms,
      norm2 = norm2,
      row_norm2 = function() {
        pmax(
          as.numeric(Matrix::rowSums(X_sq)) -
            2.0 * as.numeric(X_sp %*% mu) +
            sum(mu * mu),
          0.0
        ) *
          (inv_rms * inv_rms)
      },
      mm_xw = function(W) {
        W_mat <- as.matrix(W)
        shift <- as.numeric(crossprod(mu, W_mat))
        sweep(as.matrix(X_sp %*% W_mat), 2L, shift, "-") * inv_rms
      },
      mm_xtz = function(Z) {
        Z_mat <- as.matrix(Z)
        (as.matrix(Matrix::crossprod(X_sp, Z_mat)) -
          tcrossprod(mu, colSums(Z_mat))) *
          inv_rms
      },
      sub_mm_xw = function(cols, W) {
        W_mat <- as.matrix(W)
        Xs <- X_sp[, cols, drop = FALSE]
        mu_s <- mu[cols]
        shift <- as.numeric(crossprod(mu_s, W_mat))
        sweep(as.matrix(Xs %*% W_mat), 2L, shift, "-") * inv_rms
      },
      gram = function() {
        Cg <- (as.matrix(Matrix::crossprod(X_sp)) -
          as.double(n) * tcrossprod(mu)) *
          (inv_rms * inv_rms)
        0.5 * (Cg + t(Cg))
      },
      svd_sub = function(cols, dv, s_seed) {
        Xs <- X_sp[, cols, drop = FALSE]
        mu_s <- mu[cols]
        set.seed(as.integer(s_seed))
        if (
          dv < as.integer(0.45 * min(n, length(cols))) &&
            min(n, length(cols)) > 40L
        ) {
          sv <- irlba::irlba(
            Xs,
            nv = dv,
            nu = dv,
            center = mu_s,
            scale = rep(rms, length(cols))
          )
          list(u = sv$u, d = sv$d, v = sv$v)
        } else {
          Xd <- sweep(as.matrix(Xs), 2L, mu_s, "-") * inv_rms
          sv_full <- svd(Xd, nu = dv, nv = dv)
          list(
            u = sv_full$u,
            d = sv_full$d[seq_len(dv)],
            v = sv_full$v
          )
        }
      },
      svd_all = function(dv, s_seed) {
        set.seed(as.integer(s_seed))
        if (dv < as.integer(0.45 * min(n, g)) && min(n, g) > 40L) {
          sv <- irlba::irlba(
            X_sp,
            nv = dv,
            nu = dv,
            center = mu,
            scale = rep(rms, g)
          )
          list(u = sv$u, d = sv$d, v = sv$v)
        } else {
          Xd <- sweep(as.matrix(X_sp), 2L, mu, "-") * inv_rms
          sv_full <- svd(Xd, nu = dv, nv = dv)
          list(
            u = sv_full$u,
            d = sv_full$d[seq_len(dv)],
            v = sv_full$v
          )
        }
      }
    ))
  }

  X_raw <- thisutils::as_matrix(object)
  storage.mode(X_raw) <- "double"
  Xc <- sweep(X_raw, 2L, colMeans(X_raw), "-")
  rms <- sqrt(mean(rowSums(Xc * Xc))) + 1e-12
  X_unit <- Xc / rms
  list(
    is_sparse = FALSE,
    n = n,
    g = g,
    rownames = rownames(X_raw),
    colnames = colnames(X_raw),
    X_unit = X_unit,
    rms = rms,
    inv_rms = 1.0 / rms,
    norm2 = sum(X_unit * X_unit),
    row_norm2 = function() rowSums(X_unit * X_unit),
    mm_xw = function(W) X_unit %*% W,
    mm_xtz = function(Z) crossprod(X_unit, Z),
    sub_mm_xw = function(cols, W) X_unit[, cols, drop = FALSE] %*% W,
    gram = function() {
      Cg <- crossprod(X_unit)
      0.5 * (Cg + t(Cg))
    },
    svd_sub = function(cols, dv, s_seed) {
      Xs <- X_unit[, cols, drop = FALSE]
      set.seed(as.integer(s_seed))
      if (
        dv < as.integer(0.45 * min(n, length(cols))) &&
          min(n, length(cols)) > 40L
      ) {
        sv <- irlba::irlba(Xs, nv = dv, nu = dv)
        list(u = sv$u, d = sv$d, v = sv$v)
      } else {
        sv_full <- svd(Xs, nu = dv, nv = dv)
        list(
          u = sv_full$u,
          d = sv_full$d[seq_len(dv)],
          v = sv_full$v
        )
      }
    },
    svd_all = function(dv, s_seed) {
      set.seed(as.integer(s_seed))
      if (dv < as.integer(0.45 * min(n, g)) && min(n, g) > 40L) {
        sv <- irlba::irlba(X_unit, nv = dv, nu = dv)
        list(u = sv$u, d = sv$d, v = sv$v)
      } else {
        sv_full <- svd(X_unit, nu = dv, nv = dv)
        list(
          u = sv_full$u,
          d = sv_full$d[seq_len(dv)],
          v = sv_full$v
        )
      }
    }
  )
}

unit_median_degree <- function(A) {
  deg <- Matrix::rowSums(A)
  pos <- deg[deg > 1e-12]
  med <- if (length(pos) > 0L) stats::median(pos) else 1.0
  A_out <- A
  A_out@x <- A_out@x / max(med, 1e-12)
  A_out
}

estimate_spatial_weight_multiscale <- function(
  X_unit,
  As_list,
  C_gram = NULL,
  seed = 11L
) {
  is_op <- is.list(X_unit) && !is.null(X_unit$sub_mm_xw)
  n <- if (is_op) X_unit$n else nrow(X_unit)
  g <- if (is_op) X_unit$g else ncol(X_unit)
  if (n < 6L || g < 4L) {
    out <- lapply(As_list, function(...) {
      list(a_cv = 0.0, r2_self = 0.5, omega = 0.0, lam = 3.5)
    })
    return(out)
  }
  set.seed(as.integer(seed) + 101L)
  perm_g <- sample.int(g)
  half <- max(1L, as.integer(g / 2L))
  g1 <- perm_g[seq_len(half)]
  g2 <- if (half < g) perm_g[(half + 1L):g] else perm_g[seq_len(half)]
  dv <- min(20L, max(5L, as.integer(n / 50L)), n - 1L, length(g1), length(g2))
  dv <- max(1L, dv)

  sub_svd <- function(cols, s_seed) {
    if (!is.null(C_gram)) {
      Cg <- C_gram[cols, cols, drop = FALSE]
      Cg <- 0.5 * (Cg + t(Cg))
      eg <- eigen(Cg, symmetric = TRUE)
      V_sub <- eg$vectors[, seq_len(dv), drop = FALSE]
      if (is_op) {
        return(X_unit$sub_mm_xw(cols, V_sub))
      }
      return(X_unit[, cols, drop = FALSE] %*% V_sub)
    }
    if (is_op) {
      sv <- X_unit$svd_sub(cols, dv, s_seed)
      return(sweep(sv$u, 2L, sv$d, "*"))
    }
    Xs <- X_unit[, cols, drop = FALSE]
    set.seed(as.integer(s_seed))
    if (
      dv < as.integer(0.45 * min(nrow(Xs), ncol(Xs))) &&
        min(nrow(Xs), ncol(Xs)) > 40L
    ) {
      sv <- irlba::irlba(Xs, nv = dv, nu = dv)
      sweep(sv$u, 2L, sv$d, "*")
    } else {
      sv <- svd(Xs, nu = dv, nv = dv)
      sweep(sv$u, 2L, sv$d[seq_len(dv)], "*")
    }
  }

  F1 <- sub_svd(g1, as.integer(seed) + 101L)
  F2 <- sub_svd(g2, as.integer(seed) + 202L)
  F1c <- sweep(F1, 2L, colMeans(F1), "-")
  F2c <- sweep(F2, 2L, colMeans(F2), "-")

  set.seed(as.integer(seed) + 77L)
  perm_c <- sample.int(n)
  n_half <- as.integer(n / 2L)
  fA <- perm_c[seq_len(n_half)]
  fB <- perm_c[(n_half + 1L):n]
  trA <- if (length(fA) > 16384L) fA[seq_len(16384L)] else fA
  trB <- if (length(fB) > 16384L) fB[seq_len(16384L)] else fB

  prep_dir <- function(Fa, Fb) {
    sds <- apply(Fb, 2L, stats::sd)
    sds <- pmax(ifelse(is.finite(sds), sds, 1.0), 1e-6)
    Ft <- sweep(Fb, 2L, sds, "/")
    Ys <- matrix(0.0, nrow = n, ncol = ncol(Ft))
    p_dim <- ncol(Fa)
    for (fold in list(list(tr = trA, te = fB), list(tr = trB, te = fA))) {
      G <- crossprod(Fa[fold$tr, , drop = FALSE])
      reg <- max(1e-2 * sum(diag(G)) / max(p_dim, 1L), 1e-6)
      B <- solve(
        G + diag(reg, p_dim),
        crossprod(Fa[fold$tr, , drop = FALSE], Ft[fold$tr, , drop = FALSE])
      )
      Ys[fold$te, ] <- Fa[fold$te, , drop = FALSE] %*% B
    }
    E0 <- Ft - Ys
    r2_val <- min(max(1.0 - mean(E0 * E0), 0.0), 1.0)
    list(Ft = Ft, Ys = Ys, E0 = E0, r2 = r2_val)
  }

  p1 <- prep_dir(F1c, F2c)
  p2 <- prep_dir(F2c, F1c)
  r2_self <- 0.5 * (p1$r2 + p2$r2)
  lam_hat <- min(max(3.5 * ((1.0 - r2_self) / 0.45), 2.5), 9.0)

  out <- list()
  for (nm in names(As_list)) {
    As0 <- As_list[[nm]]
    deg <- Matrix::rowSums(As0)
    inv_d <- ifelse(deg > 1e-12, 1.0 / deg, 0.0)
    Ps <- Matrix::Diagonal(x = inv_d) %*% As0
    a_vals <- numeric(2L)
    for (idx in seq_len(2L)) {
      pr <- if (idx == 1L) p1 else p2
      Yp <- as.matrix(Ps %*% pr$Ys)
      E1 <- pr$Ft - Yp
      diff_e <- pr$E0 - E1
      a_vals[idx] <- min(
        max(sum(diff_e * pr$E0) / (sum(diff_e * diff_e) + 1e-12), 0.0),
        1.0
      )
    }
    a_cv <- 0.5 * (a_vals[1L] + a_vals[2L])
    omega_hat <- min(0.65, (2.0 * a_cv) / (1.0 + a_cv))
    out[[nm]] <- list(
      a_cv = as.numeric(a_cv),
      r2_self = as.numeric(r2_self),
      omega = as.numeric(omega_hat),
      lam = as.numeric(lam_hat)
    )
  }
  out
}

estimate_spatial_weight_from_graph <- function(X_unit, As0, seed = 11L) {
  estimate_spatial_weight_multiscale(X_unit, list("0" = As0), seed = seed)[[
    "0"
  ]]
}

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
#' @param k_spat Spatial k-NN neighborhood size or `"auto"`. Default is `"auto"`.
#' @param seed Random seed. Default is `11L`.
#' @param local_bandwidth Whether to use local self-tuning Gaussian bandwidths.
#' Default is `TRUE`.
#' @param cores Number of CPU threads. Default is `8L`.
#'
#' @return A list with numeric scalars `a_cv`, `r2_self`, `omega`, `lam`, and
#' integer `k_spat`.
#'
#' @export
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(80 * 30), nrow = 80, ncol = 30)
#' coords <- matrix(rnorm(80 * 2), nrow = 80, ncol = 2)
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
  cpp_set_num_threads(thisutils::detect_cores(max_threads = cores))
  cm <- as.matrix(coords)
  storage.mode(cm) <- "double"
  n <- nrow(object)
  g <- ncol(object)
  if (nrow(cm) != n) {
    thisutils::log_message(
      "{.arg coords} must have the same number of rows as {.arg object}",
      message_type = "error"
    )
  }
  unit_op <- make_unit_matrix_op(object)
  C_gram <- if (n >= 2L * g && g <= 2200L) {
    unit_op$gram()
  } else {
    NULL
  }
  is_auto_ks <- is.character(k_spat) &&
    length(k_spat) == 1L &&
    tolower(trimws(k_spat)) == "auto"
  max_k <- min(if (is_auto_ks) 15L else as.integer(k_spat), max(1L, n - 1L))
  nn <- find_knn_fast(cm, k = max_k, seed = as.integer(seed))
  grid_ratio <- if (ncol(nn$dists) >= 6L) {
    stats::median(nn$dists[, 6L] / pmax(nn$dists[, 1L], 1e-12))
  } else {
    0.0
  }
  As_list <- list()
  if (is_auto_ks) {
    k6 <- min(6L, ncol(nn$idx))
    As_list[[as.character(k6)]] <- build_sym_knn_from_nn(
      nn$dists[, seq_len(k6), drop = FALSE],
      nn$idx[, seq_len(k6), drop = FALSE],
      n = n,
      local_bandwidth = isTRUE(local_bandwidth)
    )
    if (grid_ratio >= 1.65 && ncol(nn$idx) >= 15L) {
      As_list[["15"]] <- build_sym_knn_from_nn(
        nn$dists[, seq_len(15L), drop = FALSE],
        nn$idx[, seq_len(15L), drop = FALSE],
        n = n,
        local_bandwidth = isTRUE(local_bandwidth)
      )
    }
  } else {
    ks_req <- min(as.integer(k_spat), ncol(nn$idx))
    As_list[[as.character(ks_req)]] <- build_sym_knn_from_nn(
      nn$dists[, seq_len(ks_req), drop = FALSE],
      nn$idx[, seq_len(ks_req), drop = FALSE],
      n = n,
      local_bandwidth = isTRUE(local_bandwidth)
    )
  }
  res_all <- estimate_spatial_weight_multiscale(
    unit_op,
    As_list,
    C_gram = C_gram,
    seed = as.integer(seed)
  )
  acvs <- vapply(res_all, function(x) x$a_cv, numeric(1L))
  best_nm <- names(res_all)[which.max(acvs)]
  out <- res_all[[best_nm]]
  out$k_spat <- as.integer(best_nm)
  out
}
