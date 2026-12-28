#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

extern "C" {
int realm_has_openmp();
int realm_get_max_threads();
void realm_set_num_threads(int32_t n_threads);
void realm_compute_rev_indices_csr(int64_t n, const int64_t *indptr, const int64_t *indices,
                                   int64_t *rev_idx_out);

int realm_block_pcg_csr(int64_t n, int64_t d, const int64_t *indptr, const int64_t *indices,
                        const double *data, double gamma, double lam, const double *B, double *X,
                        double tol, int32_t maxiter, double *out_max_rel_res,
                        int32_t *out_total_iters);

void realm_gibbs_update_csr(int64_t n, int64_t d, int64_t k_macro, const int64_t *indptr,
                            const int64_t *indices, const int64_t *rev_idx, const double *w0,
                            const double *Z_deg, const double *P_macro, double lam, double b_m,
                            double eta_m, double *w_out);

void realm_gibbs_update_csr_ext(int64_t n, int64_t d, int64_t k_macro, const int64_t *indptr,
                                const int64_t *indices, const int64_t *rev_idx, const double *w0,
                                const double *Z_deg, const double *P_macro, double lam, double b_m,
                                double eta_m, const double *edge_b_scale, const double *w_min,
                                const double *w_max, const double *node_temp, double *w_out);

void realm_blend_weights_csr(int64_t nnz, const double *w_cur, const double *w_cand, double alpha,
                             double *w_out);

void realm_fuse_union_weights(int64_t nnz_u, int64_t nnz_e, const int64_t *e_to_u, const double *we,
                              int64_t nnz_s, const int64_t *s_to_u, const double *ws, double omega,
                              double *wu_out);

double realm_edge_energy_csr(int64_t n, int64_t d, int64_t k_macro, const int64_t *u_indptr,
                             const int64_t *u_indices, const double *wu, const int64_t *e_indptr,
                             const int64_t *e_indices, const double *we, const double *we0,
                             const int64_t *s_indptr, const int64_t *s_indices, const double *ws,
                             const double *ws0, const double *Z, const double *P_macro,
                             double omega, double lam, double eta_e, double eta_s, double b_e,
                             double b_s);

double realm_edge_energy_csr_ext(int64_t n, int64_t d, int64_t k_macro, const int64_t *u_indptr,
                                 const int64_t *u_indices, const double *wu,
                                 const int64_t *e_indptr, const int64_t *e_indices,
                                 const double *we, const double *we0, const int64_t *s_indptr,
                                 const int64_t *s_indices, const double *ws, const double *ws0,
                                 const double *Z, const double *P_macro, double omega, double lam,
                                 double eta_e, double eta_s, double b_e, double b_s,
                                 const double *edge_b_scale_e, const double *edge_b_scale_s,
                                 const double *node_temp_s);

double realm_macro_smoothness_csr(int64_t n, int64_t k_macro, const int64_t *indptr,
                                  const int64_t *indices, const double *w, const double *P_macro);

double realm_macro_p_obj_from_d2(int64_t n, int64_t k_macro, const double *d2_mat, const double *P,
                                 const int64_t *e_indptr, const int64_t *e_indices,
                                 const double *we, const int64_t *s_indptr,
                                 const int64_t *s_indices, const double *ws, double omega,
                                 double gamma, double tau_p, double b_e, double b_s);

void realm_macro_stats_csr(int64_t n, int64_t d, int64_t k_macro, const double *Z,
                           const double *P_macro, double *M_out, double *cov_out, double *n_eff_out,
                           int32_t *n_active_out);

void realm_macro_eval_d2(int64_t n, int64_t d, int64_t k_macro, int64_t r_max, const double *Z,
                         const double *M, const double *V_all, const int32_t *r_effs,
                         double *d2_out, double *d2_gap_out);

void realm_macro_p_update_coupled(int64_t n, int64_t k_macro, const double *d2_mat,
                                  const double *P_init, const int64_t *e_indptr,
                                  const int64_t *e_indices, const double *we,
                                  const int64_t *s_indptr, const int64_t *s_indices,
                                  const double *ws, double omega, double gamma, double tau_p,
                                  double b_e, double b_s, int32_t n_inner_steps, double *P_out);

double realm_macro_target_and_energy(int64_t n, int64_t d, int64_t k_macro, int64_t r_max,
                                     const double *Z, const double *M, const double *V_all,
                                     const int32_t *r_effs, const double *P_macro,
                                     double *R_target);

void realm_nndescent_knn(int64_t n, int64_t d, const float *X, int32_t k, int32_t max_iters,
                         uint64_t seed, int64_t *out_idx, float *out_dist);

int realm_block_pcg_csr_f32(int64_t n, int64_t d, const int64_t *indptr, const int32_t *indices32,
                            const double *data_f64, double gamma, double lam, const double *B_f64,
                            double *X_f64, double tol, int32_t maxiter, double *out_max_rel_res,
                            int32_t *out_total_iters);

int32_t realm_fast_louvain_csr(int64_t n, const int64_t *indptr, const int64_t *indices,
                               const double *data, double resolution, uint64_t seed,
                               int64_t *labels_out);

void realm_nndescent_knn_v3(int64_t n, int64_t d, const float *X, int32_t k, int32_t max_iters,
                            uint64_t seed, int64_t *out_idx, float *out_dist);

void realm_macro_stats_csr_v3(int64_t n, int64_t d, int64_t k_macro, const double *Z,
                              const double *P_macro, double *M_out, double *cov_out,
                              double *n_eff_out, int32_t *n_active_out);

void realm_macro_eb_eval_d2(int64_t n, int64_t d, int64_t k_macro, int64_t r_max, const double *Z,
                            const double *M, const double *V_all, const double *rho_all,
                            const int32_t *r_effs, double *d2_out, double *gap_out);

double realm_macro_eb_target_and_energy(int64_t n, int64_t d, int64_t k_macro, int64_t r_max,
                                        const double *Z, const double *M, const double *V_all,
                                        const double *rho_all, const int32_t *r_effs,
                                        const double *P_macro, double *R_out);

void realm_fuse_union_per_cell(int64_t n, const int64_t *u_indptr, const int32_t *u_indices32,
                               const int64_t *u_to_e, const double *we, const int64_t *u_to_s,
                               const double *ws, const double *w_cell, double *wu_out);

void realm_row_dirichlet_energy(int64_t n, int64_t d, const int64_t *indptr, const int64_t *indices,
                                const double *w, const double *Zd, double lam, double *e_row_out);

void realm_per_cell_spatial_gate(int64_t n, int64_t d, const int64_t *e_indptr,
                                 const int64_t *e_indices, const double *we,
                                 const int64_t *s_indptr, const int64_t *s_indices,
                                 const double *ws, const double *Zd, double lam, double omega_eff,
                                 double eta_w, double *w_cell_out);

int realm_block_pcg_csr_f32_ws(int64_t n, int64_t d, const int64_t *indptr,
                               const int32_t *indices32, const double *data_f64, double gamma,
                               double lam, const double *B_f64, double *X_f64, double tol,
                               int32_t maxiter, double *out_max_rel_res, int32_t *out_total_iters,
                               float *ws_inv_sqrt_deg, float *ws_w_norm, float *ws_Xf, float *ws_Rf,
                               float *ws_Pf, float *ws_Qf);
}

struct RealmGraphCache {
    int64_t n;
    bool has_spatial;
    std::vector<int64_t> u_ip, u_ix;
    std::vector<int32_t> u_ix32, s_ix32;
    std::vector<int64_t> e_ip, e_ix, e_rev, e_to_u, u_to_e;
    std::vector<int64_t> s_ip, s_ix, s_rev, s_to_u, u_to_s;
    std::vector<double> we0, ws0;
    std::vector<float> ws_inv_sqrt_deg, ws_w_norm, ws_Xf, ws_Rf, ws_Pf, ws_Qf;
};

static std::vector<int64_t> to_i64(const Rcpp::IntegerVector &v) {
    std::vector<int64_t> out(static_cast<size_t>(v.size()));
    for (R_xlen_t i = 0; i < v.size(); ++i) {
        out[static_cast<size_t>(i)] = static_cast<int64_t>(v[i]);
    }
    return out;
}

static std::vector<int64_t> build_rev_i64(int64_t n, const std::vector<int64_t> &ip,
                                          const std::vector<int64_t> &ix) {
    std::vector<int64_t> rev(ix.size(), 0);
    realm_compute_rev_indices_csr(n, ip.data(), ix.data(), rev.data());
    return rev;
}

static std::vector<int64_t> map_edges_i64(int64_t n, const std::vector<int64_t> &sub_ip,
                                          const std::vector<int64_t> &sub_ix,
                                          const std::vector<int64_t> &u_ip,
                                          const std::vector<int64_t> &u_ix) {
    std::vector<int64_t> mapping(sub_ix.size());
    for (int64_t i = 0; i < n; ++i) {
        const auto beg = u_ix.begin() + u_ip[i];
        const auto end = u_ix.begin() + u_ip[i + 1];
        for (int64_t k = sub_ip[i]; k < sub_ip[i + 1]; ++k) {
            auto it = std::lower_bound(beg, end, sub_ix[k]);
            mapping[static_cast<size_t>(k)] = static_cast<int64_t>(it - u_ix.begin());
        }
    }
    return mapping;
}

// [[Rcpp::export]]
Rcpp::List cpp_openmp_info() {
    return Rcpp::List::create(Rcpp::Named("has_openmp") = (realm_has_openmp() != 0),
                              Rcpp::Named("max_threads") = realm_get_max_threads());
}

// [[Rcpp::export]]
void cpp_set_num_threads(int n_threads) {
    if (n_threads > 0) {
        realm_set_num_threads(static_cast<int32_t>(n_threads));
    }
}

// [[Rcpp::export]]
Rcpp::List cpp_exact_knn_omp(const Rcpp::NumericMatrix &X_t, int k) {
    const int d = X_t.nrow();
    const int n = X_t.ncol();
    const int k_eff = std::min(k, std::max(1, n - 1));
    const double *xp = X_t.begin();
    std::vector<double> norms2(static_cast<size_t>(n), 0.0);
#pragma omp parallel for schedule(static) if (n >= 1000)
    for (int i = 0; i < n; ++i) {
        const double *xi = xp + static_cast<size_t>(i) * d;
        double s = 0.0;
        for (int c = 0; c < d; ++c) {
            s += xi[c] * xi[c];
        }
        norms2[static_cast<size_t>(i)] = s;
    }

    Rcpp::IntegerMatrix idx_out(n, k_eff);
    Rcpp::NumericMatrix dist_out(n, k_eff);
    int *idx_ptr = idx_out.begin();
    double *dist_ptr = dist_out.begin();

#pragma omp parallel for schedule(static) if (n >= 500)
    for (int i = 0; i < n; ++i) {
        const double *xi = xp + static_cast<size_t>(i) * d;
        const double ni = norms2[static_cast<size_t>(i)];
        std::vector<double> best_d2(static_cast<size_t>(k_eff),
                                    std::numeric_limits<double>::infinity());
        std::vector<int> best_j(static_cast<size_t>(k_eff), 0);
        int max_pos = 0;
        double max_val = std::numeric_limits<double>::infinity();

        for (int j = 0; j < n; ++j) {
            if (j == i) {
                continue;
            }
            const double *xj = xp + static_cast<size_t>(j) * d;
            double dot = 0.0;
            for (int c = 0; c < d; ++c) {
                dot += xi[c] * xj[c];
            }
            double d2 = ni + norms2[static_cast<size_t>(j)] - 2.0 * dot;
            if (d2 < 0.0) {
                d2 = 0.0;
            }
            if (d2 < max_val) {
                best_d2[static_cast<size_t>(max_pos)] = d2;
                best_j[static_cast<size_t>(max_pos)] = j + 1;
                max_pos = 0;
                max_val = best_d2[0];
                for (int t = 1; t < k_eff; ++t) {
                    if (best_d2[static_cast<size_t>(t)] > max_val) {
                        max_val = best_d2[static_cast<size_t>(t)];
                        max_pos = t;
                    }
                }
            }
        }
        std::vector<int> ord(static_cast<size_t>(k_eff));
        for (int t = 0; t < k_eff; ++t) {
            ord[static_cast<size_t>(t)] = t;
        }
        std::sort(ord.begin(), ord.end(), [&](int a, int b) {
            return best_d2[static_cast<size_t>(a)] < best_d2[static_cast<size_t>(b)];
        });
        for (int t = 0; t < k_eff; ++t) {
            const int src = ord[static_cast<size_t>(t)];
            idx_ptr[static_cast<size_t>(t) * n + i] = best_j[static_cast<size_t>(src)];
            dist_ptr[static_cast<size_t>(t) * n + i] = std::sqrt(best_d2[static_cast<size_t>(src)]);
        }
    }
    return Rcpp::List::create(Rcpp::Named("idx") = idx_out, Rcpp::Named("dists") = dist_out);
}

// [[Rcpp::export]]
Rcpp::List cpp_nndescent_knn_omp(const Rcpp::NumericMatrix &X_t, int k, int seed,
                                 int max_iters = 5) {
    const int64_t d = static_cast<int64_t>(X_t.nrow());
    const int64_t n = static_cast<int64_t>(X_t.ncol());
    const int32_t k_eff = static_cast<int32_t>(std::min<int64_t>(k, std::max<int64_t>(1, n - 1)));
    const double *xp = X_t.begin();
    std::vector<float> Xf(static_cast<size_t>(n) * static_cast<size_t>(d));
#pragma omp parallel for schedule(static) if (n >= 2000)
    for (int64_t i = 0; i < n * d; ++i) {
        Xf[static_cast<size_t>(i)] = static_cast<float>(xp[i]);
    }
    std::vector<int64_t> out_idx(static_cast<size_t>(n) * static_cast<size_t>(k_eff));
    std::vector<float> out_dist(static_cast<size_t>(n) * static_cast<size_t>(k_eff));
    realm_nndescent_knn_v3(n, d, Xf.data(), k_eff, static_cast<int32_t>(max_iters),
                           static_cast<uint64_t>(seed), out_idx.data(), out_dist.data());

    Rcpp::IntegerMatrix idx_out(static_cast<int>(n), static_cast<int>(k_eff));
    Rcpp::NumericMatrix dist_out(static_cast<int>(n), static_cast<int>(k_eff));
    int *ip = idx_out.begin();
    double *dp = dist_out.begin();
    for (int64_t i = 0; i < n; ++i) {
        for (int32_t t = 0; t < k_eff; ++t) {
            ip[static_cast<size_t>(t) * n + i] =
                static_cast<int>(out_idx[static_cast<size_t>(i) * k_eff + t] + 1);
            dp[static_cast<size_t>(t) * n + i] =
                static_cast<double>(out_dist[static_cast<size_t>(i) * k_eff + t]);
        }
    }
    return Rcpp::List::create(Rcpp::Named("idx") = idx_out, Rcpp::Named("dists") = dist_out);
}

// [[Rcpp::export]]
SEXP cpp_create_graph_cache(int n, const Rcpp::IntegerVector &e_indptr,
                            const Rcpp::IntegerVector &e_indices, const Rcpp::NumericVector &we0,
                            Rcpp::Nullable<Rcpp::IntegerVector> s_indptr_nullable,
                            Rcpp::Nullable<Rcpp::IntegerVector> s_indices_nullable,
                            Rcpp::Nullable<Rcpp::NumericVector> ws0_nullable,
                            const Rcpp::IntegerVector &u_indptr,
                            const Rcpp::IntegerVector &u_indices) {
    auto *g = new RealmGraphCache();
    g->n = static_cast<int64_t>(n);
    g->u_ip = to_i64(u_indptr);
    g->u_ix = to_i64(u_indices);
    g->u_ix32.resize(g->u_ix.size());
    for (size_t i = 0; i < g->u_ix.size(); ++i)
        g->u_ix32[i] = static_cast<int32_t>(g->u_ix[i]);
    g->e_ip = to_i64(e_indptr);
    g->e_ix = to_i64(e_indices);
    g->we0.assign(we0.begin(), we0.end());
    g->e_rev = build_rev_i64(g->n, g->e_ip, g->e_ix);
    g->e_to_u = map_edges_i64(g->n, g->e_ip, g->e_ix, g->u_ip, g->u_ix);
    g->u_to_e.assign(g->u_ix.size(), -1);
    for (size_t k = 0; k < g->e_to_u.size(); ++k) {
        g->u_to_e[static_cast<size_t>(g->e_to_u[k])] = static_cast<int64_t>(k);
    }

    if (s_indptr_nullable.isNotNull() && s_indices_nullable.isNotNull() &&
        ws0_nullable.isNotNull()) {
        g->has_spatial = true;
        g->s_ip = to_i64(Rcpp::IntegerVector(s_indptr_nullable));
        g->s_ix = to_i64(Rcpp::IntegerVector(s_indices_nullable));
        g->s_ix32.resize(g->s_ix.size());
        for (size_t i = 0; i < g->s_ix.size(); ++i)
            g->s_ix32[i] = static_cast<int32_t>(g->s_ix[i]);
        Rcpp::NumericVector ws0_v(ws0_nullable);
        g->ws0.assign(ws0_v.begin(), ws0_v.end());
        g->s_rev = build_rev_i64(g->n, g->s_ip, g->s_ix);
        g->s_to_u = map_edges_i64(g->n, g->s_ip, g->s_ix, g->u_ip, g->u_ix);
        g->u_to_s.assign(g->u_ix.size(), -1);
        for (size_t k = 0; k < g->s_to_u.size(); ++k) {
            g->u_to_s[static_cast<size_t>(g->s_to_u[k])] = static_cast<int64_t>(k);
        }
    } else {
        g->has_spatial = false;
    }
    return Rcpp::XPtr<RealmGraphCache>(g, true);
}

// [[Rcpp::export]]
Rcpp::NumericVector cpp_fuse_cached(SEXP cache_ptr, const Rcpp::NumericVector &we,
                                    Rcpp::Nullable<Rcpp::NumericVector> ws_nullable, double omega) {
    Rcpp::XPtr<RealmGraphCache> g(cache_ptr);
    const int64_t nnz_u = static_cast<int64_t>(g->u_ix.size());
    Rcpp::NumericVector wu(static_cast<R_xlen_t>(nnz_u));
    const double *ws_p = nullptr;
    int64_t nnz_s = 0;
    Rcpp::NumericVector ws_v;
    if (g->has_spatial && ws_nullable.isNotNull()) {
        ws_v = Rcpp::NumericVector(ws_nullable);
        ws_p = ws_v.begin();
        nnz_s = static_cast<int64_t>(ws_v.size());
    }
    realm_fuse_union_weights(nnz_u, static_cast<int64_t>(we.size()), g->e_to_u.data(), we.begin(),
                             nnz_s, g->has_spatial ? g->s_to_u.data() : nullptr, ws_p, omega,
                             wu.begin());
    return wu;
}

// [[Rcpp::export]]
Rcpp::List cpp_block_pcg_cached(SEXP cache_ptr, const Rcpp::NumericVector &wu, double gamma,
                                double lam, const Rcpp::NumericMatrix &B_t,
                                const Rcpp::NumericMatrix &X_init_t, double tol, int maxiter,
                                bool use_f32 = false, bool is_spatial = false) {
    Rcpp::XPtr<RealmGraphCache> g(cache_ptr);
    const int64_t d = static_cast<int64_t>(B_t.nrow());
    Rcpp::NumericMatrix X_t = Rcpp::clone(X_init_t);
    double max_res = 0.0;
    int32_t tot_it = 0;
    const auto &ip = is_spatial ? g->s_ip : g->u_ip;
    const auto &ix = is_spatial ? g->s_ix : g->u_ix;
    const auto &ix32 = is_spatial ? g->s_ix32 : g->u_ix32;
    int rc = 0;
    if (use_f32) {
        const size_t nd = static_cast<size_t>(g->n) * static_cast<size_t>(d);
        const size_t nnz_need =
            std::max<size_t>(g->u_ix.size(), std::max<size_t>(g->s_ix.size(), 1));
        if (g->ws_inv_sqrt_deg.size() < static_cast<size_t>(g->n))
            g->ws_inv_sqrt_deg.resize(static_cast<size_t>(g->n));
        if (g->ws_w_norm.size() < nnz_need)
            g->ws_w_norm.resize(nnz_need);
        if (g->ws_Xf.size() < nd) {
            g->ws_Xf.resize(nd);
            g->ws_Rf.resize(nd);
            g->ws_Pf.resize(nd);
            g->ws_Qf.resize(nd);
        }
        rc = realm_block_pcg_csr_f32_ws(
            g->n, d, ip.data(), ix32.data(), wu.begin(), gamma, lam, B_t.begin(), X_t.begin(), tol,
            static_cast<int32_t>(maxiter), &max_res, &tot_it, g->ws_inv_sqrt_deg.data(),
            g->ws_w_norm.data(), g->ws_Xf.data(), g->ws_Rf.data(), g->ws_Pf.data(),
            g->ws_Qf.data());
    } else {
        rc =
            realm_block_pcg_csr(g->n, d, ip.data(), ix.data(), wu.begin(), gamma, lam, B_t.begin(),
                                X_t.begin(), tol, static_cast<int32_t>(maxiter), &max_res, &tot_it);
    }
    if (rc < 0) {
        Rcpp::stop("realm_block_pcg_csr failed with error code %d", rc);
    }
    return Rcpp::List::create(Rcpp::Named("Z_t") = X_t, Rcpp::Named("max_rel_res") = max_res,
                              Rcpp::Named("total_iters") = tot_it,
                              Rcpp::Named("converged") = (rc == 0));
}

// [[Rcpp::export]]
Rcpp::List cpp_fast_louvain_csr(int n, const Rcpp::IntegerVector &indptr,
                                const Rcpp::IntegerVector &indices, const Rcpp::NumericVector &data,
                                double resolution, int seed) {
    std::vector<int64_t> ip = to_i64(indptr);
    std::vector<int64_t> ix = to_i64(indices);
    std::vector<int64_t> lbls(static_cast<size_t>(n), 0);
    int32_t k_mac =
        realm_fast_louvain_csr(static_cast<int64_t>(n), ip.data(), ix.data(), data.begin(),
                               resolution, static_cast<uint64_t>(seed), lbls.data());
    Rcpp::IntegerVector out(n);
    for (int i = 0; i < n; ++i)
        out[i] = static_cast<int>(lbls[static_cast<size_t>(i)] + 1);
    return Rcpp::List::create(Rcpp::Named("labels") = out,
                              Rcpp::Named("k_macro") = static_cast<int>(k_mac));
}

// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_deg_normalize_cached(SEXP cache_ptr, const Rcpp::NumericVector &wu,
                                             const Rcpp::NumericMatrix &Z_t) {
    Rcpp::XPtr<RealmGraphCache> g(cache_ptr);
    const int64_t n = g->n;
    const int64_t d = static_cast<int64_t>(Z_t.nrow());
    Rcpp::NumericMatrix Zd_t(static_cast<int>(d), static_cast<int>(n));
    const double *zp = Z_t.begin();
    double *outp = Zd_t.begin();
    const double *wup = wu.begin();
    const int64_t *ip = g->u_ip.data();

#pragma omp parallel for schedule(static) if (n >= 1000)
    for (int64_t i = 0; i < n; ++i) {
        double deg = 0.0;
        for (int64_t k = ip[i]; k < ip[i + 1]; ++k) {
            deg += wup[k];
        }
        const double inv = 1.0 / std::sqrt(std::max(deg, 1e-12));
        const double *zi = zp + i * d;
        double *oi = outp + i * d;
        for (int64_t c = 0; c < d; ++c) {
            oi[c] = zi[c] * inv;
        }
    }
    return Zd_t;
}

// [[Rcpp::export]]
double cpp_edge_median_energy_cached(SEXP cache_ptr, const Rcpp::NumericMatrix &Zd_t, double lam,
                                     bool is_spatial) {
    Rcpp::XPtr<RealmGraphCache> g(cache_ptr);
    const int64_t n = g->n;
    const int64_t d = static_cast<int64_t>(Zd_t.nrow());
    const auto &ip = is_spatial ? g->s_ip : g->e_ip;
    const auto &ix = is_spatial ? g->s_ix : g->e_ix;
    const int64_t nnz = static_cast<int64_t>(ix.size());
    std::vector<double> vals(static_cast<size_t>(nnz));
    const double *zp = Zd_t.begin();
    const double half_lam = 0.5 * lam;

#pragma omp parallel for schedule(static) if (n >= 1000)
    for (int64_t i = 0; i < n; ++i) {
        const double *zi = zp + i * d;
        for (int64_t k = ip[i]; k < ip[i + 1]; ++k) {
            const double *zj = zp + ix[k] * d;
            double d2 = 0.0;
            for (int64_t c = 0; c < d; ++c) {
                const double df = zi[c] - zj[c];
                d2 += df * df;
            }
            vals[static_cast<size_t>(k)] = half_lam * d2;
        }
    }
    if (vals.empty()) {
        return 1.0;
    }
    const size_t mid = vals.size() / 2;
    std::nth_element(vals.begin(), vals.begin() + mid, vals.end());
    if (vals.size() % 2 == 1) {
        return vals[mid];
    }
    const double v2 = vals[mid];
    const double v1 = *std::max_element(vals.begin(), vals.begin() + mid);
    return 0.5 * (v1 + v2);
}

// [[Rcpp::export]]
Rcpp::NumericVector
cpp_gibbs_cached(SEXP cache_ptr, bool is_spatial, const Rcpp::NumericMatrix &Z_deg_t,
                 Rcpp::Nullable<Rcpp::NumericMatrix> P_t_nullable, double lam, double b_m,
                 double eta_m,
                 Rcpp::Nullable<Rcpp::NumericVector> node_temp_nullable = R_NilValue) {
    Rcpp::XPtr<RealmGraphCache> g(cache_ptr);
    const int64_t d = static_cast<int64_t>(Z_deg_t.nrow());
    const auto &ip = is_spatial ? g->s_ip : g->e_ip;
    const auto &ix = is_spatial ? g->s_ix : g->e_ix;
    const auto &rv = is_spatial ? g->s_rev : g->e_rev;
    const auto &w0 = is_spatial ? g->ws0 : g->we0;
    Rcpp::NumericVector w_out(static_cast<R_xlen_t>(w0.size()));
    int64_t k_mac = 0;
    const double *p_ptr = nullptr;
    Rcpp::NumericMatrix P_t;
    if (P_t_nullable.isNotNull()) {
        P_t = Rcpp::NumericMatrix(P_t_nullable);
        k_mac = static_cast<int64_t>(P_t.nrow());
        p_ptr = P_t.begin();
    }
    if (node_temp_nullable.isNotNull()) {
        Rcpp::NumericVector nt_v(node_temp_nullable);
        realm_gibbs_update_csr_ext(g->n, d, k_mac, ip.data(), ix.data(), rv.data(), w0.data(),
                                   Z_deg_t.begin(), p_ptr, lam, b_m, eta_m, nullptr, nullptr,
                                   nullptr, nt_v.begin(), w_out.begin());
    } else {
        realm_gibbs_update_csr(g->n, d, k_mac, ip.data(), ix.data(), rv.data(), w0.data(),
                               Z_deg_t.begin(), p_ptr, lam, b_m, eta_m, w_out.begin());
    }
    return w_out;
}

// [[Rcpp::export]]
Rcpp::NumericVector cpp_blend_weights(const Rcpp::NumericVector &w_cur,
                                      const Rcpp::NumericVector &w_cand, double alpha) {
    Rcpp::NumericVector w_out(w_cur.size());
    realm_blend_weights_csr(static_cast<int64_t>(w_cur.size()), w_cur.begin(), w_cand.begin(),
                            alpha, w_out.begin());
    return w_out;
}

// [[Rcpp::export]]
double
cpp_edge_energy_cached(SEXP cache_ptr, const Rcpp::NumericVector &wu, const Rcpp::NumericVector &we,
                       Rcpp::Nullable<Rcpp::NumericVector> ws_nullable,
                       const Rcpp::NumericMatrix &Z_t,
                       Rcpp::Nullable<Rcpp::NumericMatrix> P_t_nullable, double omega, double lam,
                       double eta_e, double eta_s, double b_e, double b_s,
                       Rcpp::Nullable<Rcpp::NumericVector> node_temp_s_nullable = R_NilValue) {
    Rcpp::XPtr<RealmGraphCache> g(cache_ptr);
    const int64_t d = static_cast<int64_t>(Z_t.nrow());
    const int64_t *s_ip_ptr = nullptr;
    const int64_t *s_ix_ptr = nullptr;
    const double *ws_ptr = nullptr;
    const double *ws0_ptr = nullptr;
    Rcpp::NumericVector ws_v;
    if (g->has_spatial && ws_nullable.isNotNull()) {
        ws_v = Rcpp::NumericVector(ws_nullable);
        s_ip_ptr = g->s_ip.data();
        s_ix_ptr = g->s_ix.data();
        ws_ptr = ws_v.begin();
        ws0_ptr = g->ws0.data();
    }
    int64_t k_mac = 0;
    const double *p_ptr = nullptr;
    Rcpp::NumericMatrix P_t;
    if (P_t_nullable.isNotNull()) {
        P_t = Rcpp::NumericMatrix(P_t_nullable);
        k_mac = static_cast<int64_t>(P_t.nrow());
        p_ptr = P_t.begin();
    }
    if (node_temp_s_nullable.isNotNull()) {
        Rcpp::NumericVector nt_v(node_temp_s_nullable);
        return realm_edge_energy_csr_ext(
            g->n, d, k_mac, g->u_ip.data(), g->u_ix.data(), wu.begin(), g->e_ip.data(),
            g->e_ix.data(), we.begin(), g->we0.data(), s_ip_ptr, s_ix_ptr, ws_ptr, ws0_ptr,
            Z_t.begin(), p_ptr, omega, lam, eta_e, eta_s, b_e, b_s, nullptr, nullptr, nt_v.begin());
    }
    return realm_edge_energy_csr(g->n, d, k_mac, g->u_ip.data(), g->u_ix.data(), wu.begin(),
                                 g->e_ip.data(), g->e_ix.data(), we.begin(), g->we0.data(),
                                 s_ip_ptr, s_ix_ptr, ws_ptr, ws0_ptr, Z_t.begin(), p_ptr, omega,
                                 lam, eta_e, eta_s, b_e, b_s);
}

// [[Rcpp::export]]
double cpp_macro_smoothness_cached(SEXP cache_ptr, bool is_spatial, const Rcpp::NumericVector &w,
                                   const Rcpp::NumericMatrix &P_t) {
    Rcpp::XPtr<RealmGraphCache> g(cache_ptr);
    const auto &ip = is_spatial ? g->s_ip : g->e_ip;
    const auto &ix = is_spatial ? g->s_ix : g->e_ix;
    return realm_macro_smoothness_csr(g->n, static_cast<int64_t>(P_t.nrow()), ip.data(), ix.data(),
                                      w.begin(), P_t.begin());
}

// [[Rcpp::export]]
double cpp_macro_p_obj_from_d2_cached(SEXP cache_ptr, const Rcpp::NumericMatrix &d2_t,
                                      const Rcpp::NumericMatrix &P_t, const Rcpp::NumericVector &we,
                                      Rcpp::Nullable<Rcpp::NumericVector> ws_nullable, double omega,
                                      double gamma, double tau_p, double b_e, double b_s) {
    Rcpp::XPtr<RealmGraphCache> g(cache_ptr);
    const int64_t k_mac = static_cast<int64_t>(d2_t.nrow());
    const int64_t *s_ip_ptr = nullptr;
    const int64_t *s_ix_ptr = nullptr;
    const double *ws_ptr = nullptr;
    Rcpp::NumericVector ws_v;
    if (g->has_spatial && ws_nullable.isNotNull()) {
        ws_v = Rcpp::NumericVector(ws_nullable);
        s_ip_ptr = g->s_ip.data();
        s_ix_ptr = g->s_ix.data();
        ws_ptr = ws_v.begin();
    }
    return realm_macro_p_obj_from_d2(g->n, k_mac, d2_t.begin(), P_t.begin(), g->e_ip.data(),
                                     g->e_ix.data(), we.begin(), s_ip_ptr, s_ix_ptr, ws_ptr, omega,
                                     gamma, tau_p, b_e, b_s);
}

// [[Rcpp::export]]
Rcpp::List cpp_macro_stats_omp(const Rcpp::NumericMatrix &Z_t, const Rcpp::NumericMatrix &P_t) {
    const int64_t d = static_cast<int64_t>(Z_t.nrow());
    const int64_t n = static_cast<int64_t>(Z_t.ncol());
    const int64_t k = static_cast<int64_t>(P_t.nrow());

    Rcpp::NumericMatrix M_t(static_cast<int>(d), static_cast<int>(k));
    Rcpp::NumericVector cov_flat(static_cast<R_xlen_t>(k) * d * d);
    Rcpp::NumericVector n_eff(static_cast<int>(k));
    Rcpp::IntegerVector n_active(static_cast<int>(k));
    std::vector<int32_t> n_act_i32(static_cast<size_t>(k), 0);

    realm_macro_stats_csr_v3(n, d, k, Z_t.begin(), P_t.begin(), M_t.begin(), cov_flat.begin(),
                             n_eff.begin(), n_act_i32.data());
    for (int64_t c = 0; c < k; ++c) {
        n_active[static_cast<R_xlen_t>(c)] = static_cast<int>(n_act_i32[static_cast<size_t>(c)]);
    }
    return Rcpp::List::create(Rcpp::Named("M_t") = M_t, Rcpp::Named("cov_flat") = cov_flat,
                              Rcpp::Named("n_eff") = n_eff, Rcpp::Named("n_active") = n_active);
}

// [[Rcpp::export]]
Rcpp::List cpp_macro_eval_d2(const Rcpp::NumericMatrix &Z_t, const Rcpp::NumericMatrix &M_t,
                             const Rcpp::NumericVector &V_flat, const Rcpp::IntegerVector &r_effs,
                             int r_max, bool need_gap) {
    const int64_t d = static_cast<int64_t>(Z_t.nrow());
    const int64_t n = static_cast<int64_t>(Z_t.ncol());
    const int64_t k_mac = static_cast<int64_t>(M_t.ncol());
    std::vector<int32_t> re(static_cast<size_t>(r_effs.size()));
    for (R_xlen_t i = 0; i < r_effs.size(); ++i) {
        re[static_cast<size_t>(i)] = static_cast<int32_t>(r_effs[i]);
    }
    Rcpp::NumericMatrix d2_t(static_cast<int>(k_mac), static_cast<int>(n));
    Rcpp::NumericVector d2_gap(need_gap ? static_cast<int>(n) : 0);
    double *gap_ptr = need_gap ? d2_gap.begin() : nullptr;

    realm_macro_eval_d2(n, d, k_mac, static_cast<int64_t>(r_max), Z_t.begin(), M_t.begin(),
                        V_flat.begin(), re.data(), d2_t.begin(), gap_ptr);
    return Rcpp::List::create(Rcpp::Named("d2_t") = d2_t, Rcpp::Named("d2_gap") = d2_gap);
}

// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_macro_p_update_coupled_cached(
    SEXP cache_ptr, const Rcpp::NumericMatrix &d2_t, const Rcpp::NumericMatrix &P_init_t,
    const Rcpp::NumericVector &we, Rcpp::Nullable<Rcpp::NumericVector> ws_nullable, double omega,
    double gamma, double tau_p, double b_e, double b_s, int n_inner_steps) {
    Rcpp::XPtr<RealmGraphCache> g(cache_ptr);
    const int64_t k_mac = static_cast<int64_t>(d2_t.nrow());
    const int64_t *s_ip_ptr = nullptr;
    const int64_t *s_ix_ptr = nullptr;
    const double *ws_ptr = nullptr;
    Rcpp::NumericVector ws_v;
    if (g->has_spatial && ws_nullable.isNotNull()) {
        ws_v = Rcpp::NumericVector(ws_nullable);
        s_ip_ptr = g->s_ip.data();
        s_ix_ptr = g->s_ix.data();
        ws_ptr = ws_v.begin();
    }
    Rcpp::NumericMatrix P_out_t(static_cast<int>(k_mac), static_cast<int>(g->n));
    realm_macro_p_update_coupled(g->n, k_mac, d2_t.begin(), P_init_t.begin(), g->e_ip.data(),
                                 g->e_ix.data(), we.begin(), s_ip_ptr, s_ix_ptr, ws_ptr, omega,
                                 gamma, tau_p, b_e, b_s, static_cast<int32_t>(n_inner_steps),
                                 P_out_t.begin());
    return P_out_t;
}

// [[Rcpp::export]]
Rcpp::List cpp_macro_target_and_energy(const Rcpp::NumericMatrix &Z_t,
                                       const Rcpp::NumericMatrix &M_t,
                                       const Rcpp::NumericVector &V_flat,
                                       const Rcpp::IntegerVector &r_effs, int r_max,
                                       const Rcpp::NumericMatrix &P_t, bool compute_target) {
    const int64_t d = static_cast<int64_t>(Z_t.nrow());
    const int64_t n = static_cast<int64_t>(Z_t.ncol());
    const int64_t k_mac = static_cast<int64_t>(M_t.ncol());
    std::vector<int32_t> re(static_cast<size_t>(r_effs.size()));
    for (R_xlen_t i = 0; i < r_effs.size(); ++i) {
        re[static_cast<size_t>(i)] = static_cast<int32_t>(r_effs[i]);
    }
    Rcpp::NumericMatrix R_target_t(compute_target ? static_cast<int>(d) : 0,
                                   compute_target ? static_cast<int>(n) : 0);
    double *r_ptr = compute_target ? R_target_t.begin() : nullptr;
    const double res_sum =
        realm_macro_target_and_energy(n, d, k_mac, static_cast<int64_t>(r_max), Z_t.begin(),
                                      M_t.begin(), V_flat.begin(), re.data(), P_t.begin(), r_ptr);
    return Rcpp::List::create(Rcpp::Named("R_t") = R_target_t,
                              Rcpp::Named("residual_sum") = res_sum);
}

// [[Rcpp::export]]
Rcpp::List cpp_macro_eb_eval_d2(const Rcpp::NumericMatrix &Z_t, const Rcpp::NumericMatrix &M_t,
                                const Rcpp::NumericVector &V_flat,
                                const Rcpp::NumericVector &rho_flat,
                                const Rcpp::IntegerVector &r_effs, int r_max, bool need_gap) {
    const int64_t d = static_cast<int64_t>(Z_t.nrow());
    const int64_t n = static_cast<int64_t>(Z_t.ncol());
    const int64_t k_mac = static_cast<int64_t>(M_t.ncol());
    std::vector<int32_t> re(static_cast<size_t>(r_effs.size()));
    for (R_xlen_t i = 0; i < r_effs.size(); ++i)
        re[static_cast<size_t>(i)] = static_cast<int32_t>(r_effs[i]);
    Rcpp::NumericMatrix d2_t(static_cast<int>(k_mac), static_cast<int>(n));
    Rcpp::NumericVector d2_gap(need_gap ? static_cast<int>(n) : 0);
    double *gap_ptr = need_gap ? d2_gap.begin() : nullptr;
    realm_macro_eb_eval_d2(n, d, k_mac, static_cast<int64_t>(r_max), Z_t.begin(), M_t.begin(),
                           V_flat.begin(), rho_flat.begin(), re.data(), d2_t.begin(), gap_ptr);
    return Rcpp::List::create(Rcpp::Named("d2_t") = d2_t, Rcpp::Named("d2_gap") = d2_gap);
}

// [[Rcpp::export]]
Rcpp::List cpp_macro_eb_target_and_energy(const Rcpp::NumericMatrix &Z_t,
                                          const Rcpp::NumericMatrix &M_t,
                                          const Rcpp::NumericVector &V_flat,
                                          const Rcpp::NumericVector &rho_flat,
                                          const Rcpp::IntegerVector &r_effs, int r_max,
                                          const Rcpp::NumericMatrix &P_t, bool compute_target) {
    const int64_t d = static_cast<int64_t>(Z_t.nrow());
    const int64_t n = static_cast<int64_t>(Z_t.ncol());
    const int64_t k_mac = static_cast<int64_t>(M_t.ncol());
    std::vector<int32_t> re(static_cast<size_t>(r_effs.size()));
    for (R_xlen_t i = 0; i < r_effs.size(); ++i)
        re[static_cast<size_t>(i)] = static_cast<int32_t>(r_effs[i]);
    Rcpp::NumericMatrix R_target_t(compute_target ? static_cast<int>(d) : 0,
                                   compute_target ? static_cast<int>(n) : 0);
    double *r_ptr = compute_target ? R_target_t.begin() : nullptr;
    const double res_sum = realm_macro_eb_target_and_energy(
        n, d, k_mac, static_cast<int64_t>(r_max), Z_t.begin(), M_t.begin(), V_flat.begin(),
        rho_flat.begin(), re.data(), P_t.begin(), r_ptr);
    return Rcpp::List::create(Rcpp::Named("R_t") = R_target_t,
                              Rcpp::Named("residual_sum") = res_sum);
}

// [[Rcpp::export]]
Rcpp::NumericVector cpp_fuse_per_cell_cached(SEXP cache_ptr, const Rcpp::NumericVector &we,
                                             Rcpp::Nullable<Rcpp::NumericVector> ws_nullable,
                                             const Rcpp::NumericVector &w_cell) {
    Rcpp::XPtr<RealmGraphCache> g(cache_ptr);
    const int64_t nnz_u = static_cast<int64_t>(g->u_ix.size());
    Rcpp::NumericVector wu(static_cast<R_xlen_t>(nnz_u));
    const double *ws_p = nullptr;
    const int64_t *u2s_p = nullptr;
    Rcpp::NumericVector ws_v;
    if (g->has_spatial && ws_nullable.isNotNull()) {
        ws_v = Rcpp::NumericVector(ws_nullable);
        ws_p = ws_v.begin();
        u2s_p = g->u_to_s.data();
    }
    realm_fuse_union_per_cell(g->n, g->u_ip.data(), g->u_ix32.data(), g->u_to_e.data(), we.begin(),
                              u2s_p, ws_p, w_cell.begin(), wu.begin());
    return wu;
}

// [[Rcpp::export]]
Rcpp::NumericVector cpp_row_dirichlet_energy_cached(SEXP cache_ptr, bool is_spatial,
                                                    const Rcpp::NumericVector &w,
                                                    const Rcpp::NumericMatrix &Zd_t, double lam) {
    Rcpp::XPtr<RealmGraphCache> g(cache_ptr);
    const int64_t d = static_cast<int64_t>(Zd_t.nrow());
    const auto &ip = is_spatial ? g->s_ip : g->e_ip;
    const auto &ix = is_spatial ? g->s_ix : g->e_ix;
    Rcpp::NumericVector e_row(static_cast<R_xlen_t>(g->n));
    realm_row_dirichlet_energy(g->n, d, ip.data(), ix.data(), w.begin(), Zd_t.begin(), lam,
                               e_row.begin());
    return e_row;
}

// [[Rcpp::export]]
Rcpp::NumericVector cpp_per_cell_spatial_gate_cached(SEXP cache_ptr, const Rcpp::NumericVector &we,
                                                     const Rcpp::NumericVector &ws,
                                                     const Rcpp::NumericMatrix &Zd_t, double lam,
                                                     double omega_eff, double eta_w) {
    Rcpp::XPtr<RealmGraphCache> g(cache_ptr);
    const int64_t d = static_cast<int64_t>(Zd_t.nrow());
    Rcpp::NumericVector w_cell(static_cast<R_xlen_t>(g->n));
    realm_per_cell_spatial_gate(g->n, d, g->e_ip.data(), g->e_ix.data(), we.begin(), g->s_ip.data(),
                                g->s_ix.data(), ws.begin(), Zd_t.begin(), lam, omega_eff, eta_w,
                                w_cell.begin());
    return w_cell;
}
