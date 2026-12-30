#include <Rcpp.h>
#include <memory>
#include "realm_api.h"

RcppExport SEXP fit_input(SEXP mode_s, SEXP matrix_s, SEXP dim_s, SEXP rows_s, SEXP cols_s,
                                 SEXP xy_s, SEXP options_s) {
    BEGIN_RCPP
    int mode = Rcpp::as<int>(mode_s);
    Rcpp::NumericVector data(matrix_s), options(options_s);
    Rcpp::IntegerVector dim(dim_s), rows(rows_s), cols(cols_s);
    Rcpp::NumericMatrix xy(xy_s);
    Rcpp::CharacterVector names = options.names();
    int n = dim[0], g = dim[1];
    if (rows.size()) {
        if (rows.size() != n + 1 || rows[0] != 0 || rows[n] != data.size() ||
            cols.size() != data.size())
            Rcpp::stop("Invalid sparse dimensions");
        for (int i = 0; i < n; ++i)
            if (rows[i + 1] < rows[i])
                Rcpp::stop("Invalid row offsets");
        for (int j : cols)
            if (j < 0 || j >= g)
                Rcpp::stop("Invalid sparse column");
    } else if (data.size() != static_cast<R_xlen_t>(n) * g)
        Rcpp::stop("Invalid matrix dimensions");
    if (xy.nrow() && xy.ncol() != n)
        Rcpp::stop("Invalid spatial coordinates");
    std::vector<const char *> keys;
    for (R_xlen_t i = 0; i < options.size(); ++i)
        keys.push_back(CHAR(STRING_ELT(names, i)));
    char error[512] = {};
    std::unique_ptr<void, decltype(&realm_fit_free)> handle(
        realm_fit_run(mode, n, g, data.begin(), 1, rows.size() ? rows.begin() : nullptr,
                      cols.begin(), xy.nrow(), xy.begin(), keys.size(), keys.data(),
                      options.begin(), error, sizeof(error)),
        realm_fit_free);
    if (!handle)
        Rcpp::stop("%s", error);
    Rcpp::List out(9);
    for (int i = 0; i < 6; ++i) {
        int r, c;
        const double *x = realm_fit_array(handle.get(), i, &r, &c);
        if (!x || !r || !c)
            continue;
        Rcpp::NumericMatrix a(r, c);
        for (int j = 0; j < c; ++j)
            for (int k = 0; k < r; ++k)
                a(k, j) = x[static_cast<size_t>(k) * c + j];
        out[i] = a;
    }
    for (int i = 0; i < 3; ++i) {
        const int64_t *ip, *ix;
        const double *v = realm_fit_graph(handle.get(), i, &ip, &ix);
        if (!v)
            continue;
        if (ip[n] > INT_MAX)
            Rcpp::stop("Graph exceeds the Matrix index limit");
        out[i + 6] = Rcpp::List::create(Rcpp::Named("p") = Rcpp::IntegerVector(ip, ip + n + 1),
                                        Rcpp::Named("i") = Rcpp::IntegerVector(ix, ix + ip[n]),
                                        Rcpp::Named("x") = Rcpp::NumericVector(v, v + ip[n]));
    }
    return out;
    END_RCPP
}
