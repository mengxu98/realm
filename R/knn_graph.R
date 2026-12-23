exclude_self_knn <- function(idx_mat, dist_mat, k_eff) {
  n <- nrow(idx_mat)
  ids <- seq_len(n)
  if (all(idx_mat[, 1L] == ids)) {
    return(list(
      idx = idx_mat[, seq.int(2L, k_eff + 1L), drop = FALSE],
      dists = dist_mat[, seq.int(2L, k_eff + 1L), drop = FALSE]
    ))
  }
  out_i <- matrix(0L, nrow = n, ncol = k_eff)
  out_d <- matrix(0.0, nrow = n, ncol = k_eff)
  for (i in seq_len(n)) {
    keep <- idx_mat[i, ] != i
    sel_i <- idx_mat[i, keep]
    sel_d <- dist_mat[i, keep]
    m <- min(length(sel_i), k_eff)
    if (m > 0L) {
      out_i[i, seq_len(m)] <- sel_i[seq_len(m)]
      out_d[i, seq_len(m)] <- sel_d[seq_len(m)]
    }
    if (m < k_eff) {
      out_i[i, seq.int(m + 1L, k_eff)] <- if (m > 0L) sel_i[m] else i
      out_d[i, seq.int(m + 1L, k_eff)] <- if (m > 0L) sel_d[m] else 0.0
    }
  }
  list(idx = out_i, dists = out_d)
}

find_knn_fast <- function(features, k, seed = 11L) {
  X <- as.matrix(features)
  storage.mode(X) <- "double"
  n <- nrow(X)
  p <- ncol(X)
  k_eff <- min(as.integer(k), max(1L, n - 1L))
  if (p <= 3L) {
    q_k <- min(k_eff + 4L, n)
    nn <- RANN::nn2(data = X, query = X, k = q_k)
    return(exclude_self_knn(nn$nn.idx, nn$nn.dists, k_eff))
  }
  if (n <= 8192L) {
    return(cpp_exact_knn_omp(t(X), k_eff))
  }
  cpp_nndescent_knn_omp(t(X), k_eff, as.integer(seed), 5L)
}

build_sym_knn_from_nn <- function(d_nbr, idx_nbr, n, local_bandwidth = TRUE) {
  k_eff <- ncol(idx_nbr)
  rows <- rep(seq_len(n), times = k_eff)
  cols <- as.integer(idx_nbr)
  d_vec <- as.numeric(d_nbr)
  if (isTRUE(local_bandwidth)) {
    pos <- d_nbr[d_nbr > 0]
    g_med <- max(if (length(pos) > 0L) stats::median(pos) else 1.0, 1e-8)
    k_loc <- max(1L, min(k_eff, as.integer(floor(k_eff / 2L)) + 1L))
    sig_col <- d_nbr[, k_loc]
    sigma_i <- ifelse(sig_col > 1e-8, sig_col, g_med)
    denom <- pmax(sigma_i[rows] * sigma_i[cols], 1e-16)
    vals <- pmax(exp(-(d_vec * d_vec) / denom), 1e-8)
  } else {
    pos <- d_nbr[d_nbr > 0]
    sigma <- max(if (length(pos) > 0L) stats::median(pos) else 1.0, 1e-8)
    vals <- pmax(exp(-((d_vec / sigma)^2)), 1e-8)
  }
  keep <- rows != cols
  A <- Matrix::sparseMatrix(
    i = rows[keep],
    j = cols[keep],
    x = vals[keep],
    dims = c(n, n),
    repr = "C"
  )
  A <- Matrix::drop0(0.5 * (A + Matrix::t(A)))
  rs <- Matrix::rowSums(A)
  inv <- ifelse(rs > 1e-12, 1.0 / rs, 0.0)
  A <- Matrix::Diagonal(x = inv) %*% A
  A <- methods::as(0.5 * (A + Matrix::t(A)), "dgCMatrix")
  A@x <- pmax(A@x, 1e-8)
  A
}

build_sym_knn <- function(features, k, seed = 11L, local_bandwidth = TRUE) {
  n <- nrow(features)
  nn <- find_knn_fast(features, k = k, seed = seed)
  build_sym_knn_from_nn(
    nn$dists,
    nn$idx,
    n = n,
    local_bandwidth = local_bandwidth
  )
}

unsupervised_macro_init <- function(Z_t, resolution = 0.6, seed = 11L) {
  n <- ncol(Z_t)
  k <- min(15L, max(2L, n - 1L))
  nn <- if (n <= 8192L) {
    cpp_exact_knn_omp(Z_t, k)
  } else {
    cpp_nndescent_knn_omp(Z_t, k, as.integer(seed) + 17L, 3L)
  }
  Az <- build_sym_knn_from_nn(nn$dists, nn$idx, n = n, local_bandwidth = TRUE)
  lv <- cpp_fast_louvain_csr(
    n,
    Az@p,
    Az@i,
    as.numeric(Az@x),
    as.numeric(resolution),
    as.integer(seed)
  )
  labels <- as.integer(lv$labels)
  k_mac <- as.integer(lv$k_macro)
  if (k_mac < 2L) {
    thisutils::log_message(
      "Macro Louvain initialization returned <2 clusters; applying deterministic principal-axis median split",
      message_type = "warning"
    )
    Z_mat <- t(Z_t)
    Zc <- sweep(Z_mat, 2L, colMeans(Z_mat), "-")
    sv <- svd(Zc, nu = 1L, nv = 1L)
    proj <- as.numeric(Zc %*% sv$v[, 1L])
    labels <- as.integer(proj > stats::median(proj)) + 1L
    k_mac <- length(unique(labels))
    if (k_mac < 2L) {
      labels <- (seq_len(n) %% 2L) + 1L
      k_mac <- 2L
    }
  } else if (k_mac > 32L) {
    labels <- pmin(labels, 32L)
    k_mac <- 32L
  }
  P_t <- matrix(1e-4 / max(1L, k_mac), nrow = k_mac, ncol = n)
  P_t[cbind(labels, seq_len(n))] <- P_t[cbind(labels, seq_len(n))] + 1.0
  col_s <- colSums(P_t)
  sweep(P_t, 2L, col_s, "/")
}

fuse_views_per_cell <- function(Z_m, Z_s, w_cell, d = 20L, alpha = 0.08) {
  Zm_c <- sweep(Z_m, 2L, colMeans(Z_m), "-")
  Zm_c <- Zm_c / (sqrt(sum(Zm_c * Zm_c)) + 1e-12)
  Zs_c <- sweep(Z_s, 2L, colMeans(Z_s), "-")
  Zs_c <- Zs_c / (sqrt(sum(Zs_c * Zs_c)) + 1e-12)
  ws <- pmin(pmax(0.5 * as.numeric(w_cell), 0.0), 0.5)
  aug <- cbind(
    sweep(Zm_c, 1L, sqrt(1.0 - ws), "*"),
    sweep(Zs_c, 1L, sqrt(ws), "*")
  )
  G <- crossprod(aug)
  G <- 0.5 * (G + t(G))
  eg <- eigen(G, symmetric = TRUE)
  d_take <- min(as.integer(d), ncol(G))
  s <- sqrt(pmax(eg$values[seq_len(d_take)], 1e-12))
  V <- eg$vectors[, seq_len(d_take), drop = FALSE]
  Z_out <- sweep(aug %*% V, 2L, s^(-as.numeric(alpha)), "*")
  for (j in seq_len(ncol(Z_out))) {
    im <- which.max(abs(Z_out[, j]))
    if (Z_out[im, j] < 0.0) Z_out[, j] <- -Z_out[, j]
  }
  rms <- sqrt(mean(Z_out * Z_out)) + 1e-12
  Z_out / rms
}

fuse_views_fast <- function(views, weights, d = 20L, alpha = 0.08) {
  parts <- list()
  for (idx in seq_along(views)) {
    w <- as.numeric(weights[idx])
    if (w <= 1e-8) {
      next
    }
    Zv <- views[[idx]]
    Zc <- sweep(Zv, 2L, colMeans(Zv), "-")
    nm <- sqrt(sum(Zc * Zc)) + 1e-12
    parts[[length(parts) + 1L]] <- sqrt(w) * (Zc / nm)
  }
  aug <- do.call(cbind, parts)
  G <- crossprod(aug)
  G <- 0.5 * (G + t(G))
  eg <- eigen(G, symmetric = TRUE)
  d_take <- min(as.integer(d), ncol(G))
  s <- sqrt(pmax(eg$values[seq_len(d_take)], 1e-12))
  V <- eg$vectors[, seq_len(d_take), drop = FALSE]
  Z_out <- sweep(aug %*% V, 2L, s^(-as.numeric(alpha)), "*")
  for (j in seq_len(ncol(Z_out))) {
    im <- which.max(abs(Z_out[, j]))
    if (Z_out[im, j] < 0.0) Z_out[, j] <- -Z_out[, j]
  }
  rms <- sqrt(mean(Z_out * Z_out)) + 1e-12
  Z_out / rms
}

polar_orthonormal <- function(M) {
  sv <- svd(M)
  sv$u %*% t(sv$v)
}

subspace_basis <- function(Z_t, d_eff) {
  centered_t <- sweep(Z_t, 1L, rowMeans(Z_t), "-")
  gram <- tcrossprod(centered_t)
  cond_val <- tryCatch(kappa(gram, exact = TRUE), error = function(e) Inf)
  if (is.finite(cond_val) && cond_val < 1e7) {
    rot <- tryCatch(
      {
        R_chol <- chol(gram)
        t(backsolve(R_chol, diag(d_eff)))
      },
      error = function(e) NULL
    )
    if (!is.null(rot)) {
      return(list(centered_t = centered_t, rot = rot))
    }
  }
  list(centered_t = t(qr.Q(qr(t(centered_t)))), rot = diag(d_eff))
}

schatten_tangent_and_val <- function(Z_t, p_sch, kappa_rel, s_ref) {
  if (kappa_rel <= 0.0) {
    return(list(tangent_t = NULL, val = 0.0))
  }
  Zc_t <- sweep(Z_t, 1L, rowMeans(Z_t), "-")
  G <- tcrossprod(Zc_t)
  G <- 0.5 * (G + t(G))
  eg <- eigen(G, symmetric = TRUE)
  s <- sqrt(pmax(eg$values, 1e-18))
  kappa_eff <- as.numeric(kappa_rel) *
    (as.numeric(s_ref)^(2.0 - as.numeric(p_sch)))
  val <- -kappa_eff * sum(s^as.numeric(p_sch))
  s_max <- max(s)
  s_floor <- 0.03 * s_max
  mult <- ifelse(
    s > s_floor,
    s^(as.numeric(p_sch) - 2.0),
    (max(s_floor, 1e-12)^(as.numeric(p_sch) - 2.0)) * (s / max(s_floor, 1e-12))
  )
  V <- eg$vectors
  M <- sweep(V, 2L, mult, "*") %*% t(V)
  tangent_t <- (0.5 * kappa_eff * as.numeric(p_sch)) * (M %*% Zc_t)
  list(tangent_t = tangent_t, val = as.numeric(val))
}

bern_kl_sum <- function(w, w0) {
  wc <- pmin(pmax(as.numeric(w), 1e-12), 1.0 - 1e-12)
  w0c <- min(max(as.numeric(w0), 1e-12), 1.0 - 1e-12)
  sum(wc * log(wc / w0c) + (1.0 - wc) * log((1.0 - wc) / (1.0 - w0c)))
}

fit_macro_subspaces <- function(
  Z_t,
  P_prev_t,
  subspace_rank = 3L,
  adaptive_rank = TRUE,
  eb_shrink = 1.5
) {
  d <- nrow(Z_t)
  k <- nrow(P_prev_t)
  st <- cpp_macro_stats_omp(Z_t, P_prev_t)
  M_t <- st$M_t
  cov_flat <- st$cov_flat
  n_eff <- st$n_eff
  n_act <- st$n_active
  if (as.integer(subspace_rank) <= 0L) {
    return(list(
      M_t = M_t,
      V_flat = numeric(k * d),
      rho_flat = numeric(k),
      r_effs = integer(k),
      r_max = 1L
    ))
  }
  r_max <- min(as.integer(subspace_rank), max(1L, d - 1L))
  V_flat <- numeric(k * r_max * d)
  rho_flat <- numeric(k * r_max)
  r_effs <- integer(k)
  eb_c <- as.numeric(eb_shrink)
  for (c_idx in seq_len(k)) {
    c_start <- (c_idx - 1L) * d * d + 1L
    cov_m <- matrix(
      cov_flat[c_start:(c_start + d * d - 1L)],
      nrow = d,
      ncol = d
    )
    cov_m <- 0.5 * (cov_m + t(cov_m))
    eg <- eigen(cov_m, symmetric = TRUE)
    r_eff <- if (isTRUE(adaptive_rank)) {
      min(
        r_max,
        max(1L, as.integer(floor(n_eff[c_idx] / max(as.numeric(d), 1.0))))
      )
    } else {
      min(r_max, max(1L, as.integer(n_act[c_idx]) - 1L))
    }
    r_effs[c_idx] <- as.integer(r_eff)
    offset <- (c_idx - 1L) * r_max * d
    for (q in seq_len(r_eff)) {
      idx_start <- offset + (q - 1L) * d + 1L
      V_flat[idx_start:(idx_start + d - 1L)] <- eg$vectors[, q]
    }
    rho_off <- (c_idx - 1L) * r_max
    if (eb_c > 0.0 && d > r_eff) {
      top_v <- eg$values[seq_len(r_eff)]
      noise_v <- mean(pmax(eg$values[(r_eff + 1L):d], 0.0))
      rho_c <- pmin(pmax(1.0 - eb_c * noise_v / pmax(top_v, 1e-12), 0.0), 1.0)
      rho_flat[(rho_off + 1L):(rho_off + r_eff)] <- rho_c
    } else {
      rho_flat[(rho_off + 1L):(rho_off + r_eff)] <- 1.0
    }
  }
  list(
    M_t = M_t,
    V_flat = V_flat,
    rho_flat = rho_flat,
    r_effs = r_effs,
    r_max = r_max
  )
}

count_components <- function(n, indptr, indices, weights = NULL) {
  rows <- rep(seq_len(n), times = diff(indptr))
  cols <- indices + 1L
  keep <- rows < cols
  if (!is.null(weights)) {
    keep <- keep & (weights > 0.0)
  }
  g <- igraph::make_empty_graph(n = n, directed = FALSE)
  if (any(keep)) {
    g <- igraph::add_edges(g, as.vector(rbind(rows[keep], cols[keep])))
  }
  igraph::components(g)$no
}
