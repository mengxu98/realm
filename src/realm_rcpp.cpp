#include <Rcpp.h>
#include <cstdint>

extern "C" {
int realm_has_openmp();
int realm_get_max_threads();
void realm_set_num_threads(int32_t n_threads);
}

// [[Rcpp::export]]
Rcpp::List openmp_info() {
    return Rcpp::List::create(Rcpp::Named("has_openmp") = (realm_has_openmp() != 0),
                              Rcpp::Named("max_threads") = realm_get_max_threads());
}

// [[Rcpp::export]]
void set_thread_limit(int n_threads) {
    if (n_threads > 0) {
        realm_set_num_threads(static_cast<int32_t>(n_threads));
    }
}
