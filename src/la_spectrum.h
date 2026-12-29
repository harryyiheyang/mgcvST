// Eigenvalues of the small symmetric matrices of the pair spectra, written on
// the packets of the instruction set: the reduction to tridiagonal form works
// on one matrix, the iteration on one matrix per vector lane. Included by
// la_kernel.cpp only, once per instruction set.
//
// The iteration takes most of the time of Eigen's solver and runs there on one
// number at a time.
using Pk = Eigen::internal::packet_traits<double>::type;
constexpr int kLane = Eigen::internal::unpacket_traits<Pk>::size;

inline Pk load(const double* x) { return Eigen::internal::ploadu<Pk>(x); }
inline void store(double* x, const Pk& p) { Eigen::internal::pstoreu(x, p); }
inline Pk set1(double x) { return Eigen::internal::pset1<Pk>(x); }
// c - a b
inline Pk fnma(const Pk& a, const Pk& b, const Pk& c) { return Eigen::internal::psub(c, Eigen::internal::pmul(a, b)); }

// Householder reduction of the lower triangle of A (k x k, leading dimension ld >= k + kLane, rows k.. zero) to
// tridiagonal form: diagonal d (k) and squared subdiagonal e2 (k - 1). A is overwritten. Each step forms the
// matrix-vector product of the next reflector in the same pass over the trailing matrix as the rank-two update of the
// last one. v, w: work vectors of length ld; y: of length 2 ld.
inline void tridiagonal(double* A, int k, int ld, double* d, double* e2, double* v, double* w, double* y) {
  using namespace Eigen::internal;
  double* u = y + ld;  // the reflector of this step
  double low[5][kLane + 4];  // low[b][g] = 1 for g >= b
  for (int b = 0; b < 5; ++b) for (int g = 0; g < kLane + 4; ++g) low[b][g] = g >= b;
  for (int i = 0; i < ld; ++i) v[i] = w[i] = y[i] = u[i] = 0;
  for (int j = 0; j + 1 < k; ++j) {
    double* a = A + (long)j * ld;
    // Column j with the pending update A -= v w' + w v'.
    {
      const Pk vj = set1(v[j]), wj = set1(w[j]);
      for (int i = j; i < k; i += kLane) {
        store(a + i, psub(load(a + i), pmadd(load(v + i), wj, pmul(load(w + i), vj))));
      }
    }
    d[j] = a[j];
    double tail = 0;
    {
      Pk s = set1(0);
      for (int i = j + 2; i < k; i += kLane) { const Pk x = load(a + i); s = pmadd(x, x, s); }
      tail = predux(s);
    }
    const double alpha = a[j + 1];
    e2[j] = alpha * alpha + tail;
    double tau = 0;
    for (int i = 0; i <= j; ++i) u[i] = 0;
    if (tail > 0) {
      const double beta = alpha >= 0 ? -std::sqrt(e2[j]) : std::sqrt(e2[j]);
      tau = (beta - alpha) / beta;
      const double inv = 1 / (alpha - beta);
      const Pk q = set1(inv);
      for (int i = j + 2; i < k; i += kLane) store(u + i, pmul(load(a + i), q));
      u[j + 1] = 1;
    } else {
      for (int i = j + 1; i < k; ++i) u[i] = 0;
    }
    // Trailing matrix: A -= v w' + w v', y = A u.
    const int m = j + 1;
    for (int i = m; i < k; i += kLane) store(y + i, set1(0));
    int c = m;
    for (; c + 4 <= k; c += 4) {
      double* p[4] = {A + (long)c * ld, A + (long)(c + 1) * ld, A + (long)(c + 2) * ld, A + (long)(c + 3) * ld};
      const Pk v0 = set1(v[c]), v1 = set1(v[c + 1]), v2 = set1(v[c + 2]), v3 = set1(v[c + 3]);
      const Pk w0 = set1(w[c]), w1 = set1(w[c + 1]), w2 = set1(w[c + 2]), w3 = set1(w[c + 3]);
      const Pk u0 = set1(u[c]), u1 = set1(u[c + 1]), u2 = set1(u[c + 2]), u3 = set1(u[c + 3]);
      Pk t[4] = {set1(0), set1(0), set1(0), set1(0)};
      Pk &t0 = t[0], &t1 = t[1], &t2 = t[2], &t3 = t[3];
      // Rows c .. c + 3 hold the diagonal block: only its lower triangle counts, through the masks `low` (with the
      // diagonal) and `below` (without).
      int i = c;
      for (int g = 0; i < c + 4; i += kLane, g += kLane) {
        const Pk vi = load(v + i), wi = load(w + i), ui = load(u + i);
        Pk yi = load(y + i);
        for (int b = 0; b < 4; ++b) {
          const Pk x = fnma(wi, set1(v[c + b]), fnma(vi, set1(w[c + b]), load(p[b] + i)));
          store(p[b] + i, x);
          t[b] = pmadd(pmul(x, load(low[b] + g)), ui, t[b]);
          yi = pmadd(pmul(x, load(low[b + 1] + g)), set1(u[c + b]), yi);
        }
        store(y + i, yi);
      }
      for (; i < k; i += kLane) {
        const Pk vi = load(v + i), wi = load(w + i), ui = load(u + i);
        const Pk a0 = fnma(wi, v0, fnma(vi, w0, load(p[0] + i)));
        const Pk a1 = fnma(wi, v1, fnma(vi, w1, load(p[1] + i)));
        const Pk a2 = fnma(wi, v2, fnma(vi, w2, load(p[2] + i)));
        const Pk a3 = fnma(wi, v3, fnma(vi, w3, load(p[3] + i)));
        store(p[0] + i, a0); store(p[1] + i, a1); store(p[2] + i, a2); store(p[3] + i, a3);
        t0 = pmadd(a0, ui, t0); t1 = pmadd(a1, ui, t1); t2 = pmadd(a2, ui, t2); t3 = pmadd(a3, ui, t3);
        store(y + i, pmadd(a3, u3, pmadd(a2, u2, pmadd(a1, u1, pmadd(a0, u0, load(y + i))))));
      }
      y[c] += predux(t0); y[c + 1] += predux(t1); y[c + 2] += predux(t2); y[c + 3] += predux(t3);
    }
    for (; c < k; ++c) {
      double* p = A + (long)c * ld;
      double t = 0;
      for (int i = c; i < k; ++i) {
        p[i] -= v[i] * w[c] + w[i] * v[c];
        t += p[i] * u[i];
        if (i > c) y[i] += p[i] * u[c];
      }
      y[c] += t;
    }
    // w = tau y - (tau^2 u'y / 2) u, v = u.
    double uy = 0;
    for (int i = m; i < k; ++i) uy += u[i] * y[i];
    const double h = 0.5 * tau * tau * uy;
    v[j] = w[j] = 0;
    {
      const Pk T = set1(tau), Hh = set1(h);
      for (int i = m; i < k; i += kLane) {
        const Pk ui = load(u + i);
        store(w + i, fnma(Hh, ui, pmul(T, load(y + i))));
        store(v + i, ui);
      }
    }
  }
  d[k - 1] = A[(long)(k - 1) * ld + k - 1] - 2 * v[k - 1] * w[k - 1];
}

// Eigenvalues of kLane symmetric tridiagonal matrices at once by the square-root-free QR iteration of Pal, Walker and
// Kahan. d (k x kLane, a row per position) holds the diagonals, e2 the squared subdiagonals; the eigenvalues are
// returned in d, not sorted. Every matrix keeps its own active end and shift, so its result does not depend on the
// other matrices. Returns false when an iteration limit is reached.
inline bool tridiagonal_eigenvalues(double* d, double* e2, int k) {
  using namespace Eigen::internal;
  constexpr double eps = 0.5 * 2.220446049250313e-16;
  double tol[kLane], sigma[kLane], last[kLane];
  int hi[kLane];
  for (int l = 0; l < kLane; ++l) {
    double top = 0;
    for (int i = 0; i < k; ++i) {
      const double a = std::fabs(d[i * kLane + l]) + (i + 1 < k ? std::sqrt(e2[i * kLane + l]) : 0.0);
      if (!(a <= top)) top = a;
    }
    if (!(top < 1e150)) return false;
    tol[l] = eps * top * eps * top;
    hi[l] = k - 1;
  }
  const Pk zero = set1(0), one = set1(1), least = set1(2.2250738585072014e-308);
  for (long sweep = 0; sweep < 30L * k; ++sweep) {
    int H = 0;
    for (int l = 0; l < kLane; ++l) {
      int h = hi[l];
      while (h > 0 && !(e2[(h - 1) * kLane + l] > tol[l])) { e2[(h - 1) * kLane + l] = 0; --h; }
      hi[l] = h;
      if (h > H) H = h;
      last[l] = h;
      sigma[l] = 0;
      if (h > 0) {
        const double p = d[h * kLane + l], r = std::sqrt(e2[(h - 1) * kLane + l]);
        const double g = (d[(h - 1) * kLane + l] - p) / (2 * r), s = std::sqrt(g * g + 1);
        sigma[l] = p - r / (g + (g >= 0 ? s : -s));
      }
    }
    if (H == 0) return true;
    const Pk sg = load(sigma), end = load(last);
    Pk c = one, s = zero, gamma = psub(load(d), sg), p = pmul(gamma, gamma);
    for (int i = 0; i < H; ++i) {
      const Pk on = pcmp_lt(set1(i), end);
      const Pk bb = load(e2 + i * kLane), alpha = load(d + (i + 1) * kLane);
      const Pk r = padd(p, bb), ir = pdiv(one, pmax(r, least));
      if (i) { double* x = e2 + (i - 1) * kLane; store(x, pselect(on, pmul(s, r), load(x))); }
      const Pk split = pcmp_eq(bb, zero);
      const Pk cn = pselect(split, one, pmul(p, ir)), sn = pmul(bb, ir);
      const Pk gn = psub(pmul(cn, psub(alpha, sg)), pmul(sn, gamma));
      store(d + i * kLane, pselect(on, padd(gamma, psub(alpha, gn)), load(d + i * kLane)));
      const Pk pn = pselect(pcmp_eq(cn, zero), pmul(c, bb), pdiv(pmul(gn, gn), pselect(pcmp_eq(cn, zero), one, cn)));
      c = pselect(on, cn, c); s = pselect(on, sn, s); gamma = pselect(on, gn, gamma); p = pselect(on, pn, p);
    }
    double se[kLane], ge[kLane];
    store(se, pmul(s, p));
    store(ge, padd(sg, gamma));
    for (int l = 0; l < kLane; ++l) {
      if (!hi[l]) continue;
      e2[(hi[l] - 1) * kLane + l] = se[l];
      d[hi[l] * kLane + l] = ge[l];
      if (!std::isfinite(ge[l])) return false;
    }
  }
  return false;
}

// Work space of `spectra`: kLane tridiagonal matrices and one full matrix.
struct SpectrumWork {
  int k, ld;
  MatD A, V, D, E;
  explicit SpectrumWork(int k_)
    : k(k_), ld((k_ + kLane - 1) / kLane * kLane + kLane), A(ld, k_), V(ld, 4), D(kLane, k_), E(kLane, k_) {}
};

// Square roots of the eigenvalues (descending) of n <= kLane positive
// semidefinite matrices G(t), t < n, whose lower triangle `gram(t, A)` writes
// into the first k rows of A. sv: k x n. False: the solver failed.
template <class Gram>
inline bool spectra(SpectrumWork& w, int n, const Gram& gram, double* sv) {
  const int k = w.k;
  VecD d(k), e2(k);
  w.D.setZero();
  w.E.setZero();
  for (int t = 0; t < n; ++t) {
    w.A.setZero();
    gram(t, w.A);
    tridiagonal(w.A.data(), k, w.ld, d.data(), e2.data(), &w.V(0, 0), &w.V(0, 1), &w.V(0, 2));
    w.D.row(t) = d.transpose();
    w.E.row(t).head(k - 1) = e2.head(k - 1).transpose();
  }
  if (!tridiagonal_eigenvalues(w.D.data(), w.E.data(), k)) return false;
  for (int t = 0; t < n; ++t) {
    double* s = sv + (long)t * k;
    for (int i = 0; i < k; ++i) {
      const double x = w.D(t, i);
      int j = i;
      for (; j > 0 && s[j - 1] < x; --j) s[j] = s[j - 1];
      s[j] = x;
    }
    for (int i = 0; i < k; ++i) s[i] = s[i] > 0 ? std::sqrt(s[i]) : 0.0;
  }
  return true;
}
