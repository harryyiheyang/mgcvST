#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif
#include <Rcpp.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#include <algorithm>
#include <cmath>
#include <vector>
#ifndef FCONE
#define FCONE
#endif

// Correlation of the module eigengenes, and of every feature with the eigengene
// of its own module (kME), from the similarity of the features.
//
// The eigengene of a module is the first principal component of its
// standardized features, E_k = X_k v_k / sqrt(l_k), where l_k and v_k are the
// largest eigenvalue and its eigenvector of R_kk = X_k' X_k. It is oriented
// along the average feature: cor(E_k, X_k 1) has the sign of 1' v_k. Hence
//   cor(E_k, E_m) = v_k' R_km v_m / sqrt(l_k l_m),
//   cor(x_i, E_k) = R_i. v_k / sqrt(l_k),
// which need R alone. `R` holds the similarity (n x n, symmetric, unit
// diagonal), `label` the module 1..K of every feature and 0 for none. R is an
// estimate and need not be positive semidefinite, so an entry can leave
// [-1, 1]; it is limited to that interval.
// [[Rcpp::export]]
Rcpp::List mgcvst_module_eigengenes_cpp(const Rcpp::NumericMatrix& R,
                                        const Rcpp::IntegerVector& label, int modules) {
  const int n = R.nrow();
  if (R.ncol() != n || label.size() != n) {
    Rcpp::stop("R must be square with one label per feature.");
  }
  if (modules < 1) Rcpp::stop("modules must be positive.");
  std::vector<std::vector<int>> member(modules);
  for (int i = 0; i < n; ++i) {
    if (label[i] == NA_INTEGER || label[i] < 0 || label[i] > modules) {
      Rcpp::stop("label must lie in 0..modules.");
    }
    if (label[i] > 0) member[label[i] - 1].push_back(i);
  }
  const double* r = R.begin();
  const R_xlen_t ld = n;
  std::vector<double> W(static_cast<size_t>(ld) * modules, 0.0);
  for (int k = 0; k < modules; ++k) {
    const std::vector<int>& g = member[k];
    const int m = static_cast<int>(g.size());
    if (m < 1) Rcpp::stop("Every module must hold a feature.");
    std::vector<double> S(static_cast<size_t>(m) * m), v(m), value(m);
    for (int b = 0; b < m; ++b) {
      const double* column = r + ld * g[b];
      for (int a = 0; a < m; ++a) S[static_cast<size_t>(b) * m + a] = column[g[a]];
    }
    int found = 0, info = 0, lwork = -1, liwork = -1, isize = 0;
    int support[2];
    double none = 0.0, tolerance = 0.0, size = 0.0;
    F77_CALL(dsyevr)("V", "I", "L", &m, S.data(), &m, &none, &none, &m, &m, &tolerance,
                     &found, value.data(), v.data(), &m, support, &size, &lwork, &isize,
                     &liwork, &info FCONE FCONE FCONE);
    if (info != 0) Rcpp::stop("The eigenvalue solver failed.");
    lwork = static_cast<int>(size);
    liwork = isize;
    std::vector<double> work(lwork);
    std::vector<int> iwork(liwork);
    F77_CALL(dsyevr)("V", "I", "L", &m, S.data(), &m, &none, &none, &m, &m, &tolerance,
                     &found, value.data(), v.data(), &m, support, work.data(), &lwork,
                     iwork.data(), &liwork, &info FCONE FCONE FCONE);
    if (info != 0 || found != 1 || !(value[0] > 0)) {
      Rcpp::stop("The eigenvalue solver failed.");
    }
    double sum = 0.0;
    for (int a = 0; a < m; ++a) sum += v[a];
    const double scale = (sum < 0 ? -1.0 : 1.0) / std::sqrt(value[0]);
    for (int a = 0; a < m; ++a) W[static_cast<size_t>(ld) * k + g[a]] = scale * v[a];
    Rcpp::checkUserInterrupt();
  }
  std::vector<double> RW(static_cast<size_t>(ld) * modules);
  const double one = 1.0, zero = 0.0;
  F77_CALL(dsymm)("L", "L", &n, &modules, &one, r, &n, W.data(), &n, &zero, RW.data(),
                  &n FCONE FCONE);
  Rcpp::NumericMatrix C(modules, modules);
  F77_CALL(dgemm)("T", "N", &modules, &modules, &n, &one, W.data(), &n, RW.data(), &n,
                  &zero, C.begin(), &modules FCONE FCONE);
  for (int k = 0; k < modules; ++k) {
    C(k, k) = 1.0;
    for (int m = 0; m < k; ++m) {
      const double z = std::max(-1.0, std::min(1.0, 0.5 * (C(k, m) + C(m, k))));
      C(k, m) = C(m, k) = z;
    }
  }
  Rcpp::NumericVector kme(n, NA_REAL);
  for (int k = 0; k < modules; ++k) {
    for (int i : member[k]) {
      kme[i] = std::max(-1.0, std::min(1.0, RW[static_cast<size_t>(ld) * k + i]));
    }
  }
  return Rcpp::List::create(Rcpp::Named("correlation") = C, Rcpp::Named("kME") = kme);
}
