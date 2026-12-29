// Run-time choice of the SIMD kernels in la_kernel.cpp (the dense products and
// symmetric eigenvalue problems of the pair tests, and the sparse Cholesky
// factorization of the spatial fits; compiled for generic, AVX2+FMA and AVX-512
// by src/Makevars). la() returns the best table the CPU
// supports, chosen once per process; the environment variable
// SPDEST_SIMD=avx512|avx2|generic caps the choice. The generic copy is compiled
// with the package's ordinary flags. This is the package's only SIMD dispatch.
#ifndef SPDEST_LA_DISPATCH_H
#define SPDEST_LA_DISPATCH_H

#include <cstdlib>
#include <string>

namespace mgcvst {

// A supernodal sparse Cholesky factor (sparse_chol.h builds it). Supernode s
// holds columns first[s] .. first[s + 1] - 1; its rows are
// rows[rowptr[s]] .. rows[rowptr[s + 1] - 1] (its own columns first) and its
// dense column-major panel starts at panel[s]. Rows from .. to - 1 of s are
// columns of a supernode to its right: the update they give goes to the rows
// place[] of that panel. order[i]: position of variable i in the factor.
struct CholTarget { int supernode, from, to; long place; };
struct CholView {
  int size, supernodes, below;  // below: most rows under the diagonal block
  const int* first;
  const long* rowptr;
  const int* rows;
  const long* panel;
  const int* target_ptr;
  const CholTarget* target;
  const int* place;
  const int* order;
};

struct LaFns {
  // Work space of one thread: q x q matrices for the trace moments when
  // `moments` is set, k x k matrices and the eigenvalue solver.
  void* (*work_new)(int q, int k, int moments);
  void (*work_free)(void* work);
  // Left matrix of the trace moments: Ln = sym(H) / scale (q x q), kept.
  void (*set_left)(void* work, const double* H, double scale);
  // v[s - 1] = tr((Ln Rn)^s), s = 1..4, Rn = sym(H) / scale.
  void (*moments)(void* work, const double* H, double scale, double* v);
  // tr(sym(Hl) sym(Hr)) of two q x q matrices: the variance of the pair score
  // in the units of Hl and Hr, in O(q^2).
  double (*trace1)(const double* Hl, const double* Hr, int q);
  // Singular values (descending, k) of Gl' Gr, Gl and Gr q x k: square roots of
  // the eigenvalues of the Gram matrix. 0 done, 1 non-finite product, 2 the
  // eigenvalue solver failed.
  int (*spectrum_tn)(void* work, const double* Gl, const double* Gr, int q, double* sv);
  // The same for n products Ri[t] Rj[t]', k x k each: sv is k x n, status one
  // value per product. The result of a product does not depend on the others.
  void (*spectra_nt)(void* work, int n, const double* const* Ri, const double* const* Rj,
                     double* sv, int* status);
  // Out (M x N) = A (M x K) B (K x N), column-major doubles, one serial call.
  void (*dgemm_nn)(const double* A, int M, int K, const double* B, int N, double* Out);
  // Out (M x N) = A' B, A K x M and B K x N, column-major floats, one serial call.
  void (*sgemm_tn)(const float* A, long K, int M, const float* B, int N, float* Out);
  // Score state of one feature, P = W - W X K X' W with W = (D + F F')^{-1},
  // D = diag(variance), F = sqrt(scale) T0 (n x q), X n x p: a = F' P error (q)
  // and, unless H is NULL, H = sym(F' P F) (q x q). K is Vp (p x p) when given
  // and the pseudo-inverse of X' W X otherwise. Everything is reduced to the
  // q x q system M = I + F' D^{-1} F, so the only O(n q^2) work is one
  // symmetric rank update. 0 done, 1 the Woodbury system is not positive
  // definite or not finite, 2 non-finite nuisance projection, 3 non-finite
  // result.
  int (*score_state)(const double* T0, int n, int q, const double* variance,
                     const double* error, double scale, const double* X, int p,
                     const double* Vp, double* a, double* H);
  // S = P' L L' P in place in the panels, and log|S|. 0 done, 1 not positive
  // definite.
  int (*chol_factor)(const CholView* f, double* value, double* logdet);
  // X (m x nrhs) = S^{-1} X.
  void (*chol_solve)(const CholView* f, const double* value, double* X, int nrhs);
  // Reduced curvature of one feature (la_chol.h).
  void (*curvature)(const CholView* f, const double* value, const int* Kp, const int* Ki,
                    const double* Kx, const double* Ct, int r, const double* h, double hden,
                    const double* U, int p, const double* Vp, double tau, double* out);
  // B = A' W X and the lower triangle of G = X' W X (la_chol.h).
  void (*weighted_cross)(const int* Ap, const int* Ai, const double* Ax, const double* Xt,
                         const double* w, int n, int m, int p, double* B, double* G);
  const char* isa;
};

}  // namespace mgcvst

extern const mgcvst::LaFns mgcvst_la_generic;
#if defined(SPDEST_LA_X86)
extern const mgcvst::LaFns mgcvst_la_avx2;
extern const mgcvst::LaFns mgcvst_la_avx512;
#endif

namespace mgcvst {

inline const LaFns& pick_la() {
  const char* env = std::getenv("SPDEST_SIMD");
  const std::string want = env ? env : "";
#if defined(SPDEST_LA_X86) && (defined(__GNUC__) || defined(__clang__))
  __builtin_cpu_init();
  const bool a512 = __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512dq") &&
                    __builtin_cpu_supports("avx512vl") && __builtin_cpu_supports("avx512bw") &&
                    __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
  const bool a2 = __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
  if (a512 && (want.empty() || want == "avx512")) return mgcvst_la_avx512;
  if (a2 && (want.empty() || want == "avx512" || want == "avx2")) return mgcvst_la_avx2;
#endif
  return mgcvst_la_generic;
}
inline const LaFns& la() { static const LaFns& t = pick_la(); return t; }

// Products handed to spectra_nt at a time: a multiple of the lanes of every
// instruction set.
constexpr int kSpectraBatch = 8;

// Work space of one thread, released with the thread's block.
struct LaWork {
  const LaFns& f;
  void* p;
  LaWork(const LaFns& fns, int q, int k, bool moments)
    : f(fns), p(fns.work_new(q, k, moments ? 1 : 0)) {}
  ~LaWork() { f.work_free(p); }
  LaWork(const LaWork&) = delete;
  LaWork& operator=(const LaWork&) = delete;
};

}  // namespace mgcvst
#endif
