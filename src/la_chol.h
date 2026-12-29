// Numerical work of the supernodal sparse Cholesky factorization
// (sparse_chol.h) and of the reduced curvature that uses it. Included by
// la_kernel.cpp only, once per instruction set.

using MapD = Eigen::Map<MatD>;
using Stride = Eigen::OuterStride<>;
using Panel = Eigen::Map<MatD, 0, Stride>;
using PanelC = Eigen::Map<const MatD, 0, Stride>;

// L L' = S in place, supernode by supernode; each one subtracts its outer
// product from the panels to its right. 0 done, 1 not positive definite.
int chol_factor(const mgcvst::CholView* f, double* value, double* logdet) {
  double sum = 0;
  MatD work;
  for (int s = 0; s < f->supernodes; ++s) {
    const long nr = f->rowptr[s + 1] - f->rowptr[s], nc = f->first[s + 1] - f->first[s];
    double* panel = value + f->panel[s];
    Panel L(panel, nc, nc, Stride(nr));
    Eigen::Ref<MatD, 0, Stride> top(L);
    Eigen::LLT<Eigen::Ref<MatD, 0, Stride> > llt(top);
    if (llt.info() != Eigen::Success) return 1;
    for (long j = 0; j < nc; ++j) sum += std::log(L(j, j));
    if (nr == nc) continue;
    Panel B(panel + nc, nr - nc, nc, Stride(nr));
    L.transpose().triangularView<Eigen::Upper>().solveInPlace<Eigen::OnTheRight>(B);
    for (int k = f->target_ptr[s]; k < f->target_ptr[s + 1]; ++k) {
      const mgcvst::CholTarget& t = f->target[k];
      const long rows = nr - t.from, cols = t.to - t.from;
      if (work.rows() < rows || work.cols() < cols) {
        work.resize(work.rows() > rows ? work.rows() : rows, work.cols() > cols ? work.cols() : cols);
      }
      Panel W(work.data(), rows, cols, Stride(rows));
      W.noalias() = B.middleRows(t.from - nc, rows) * B.middleRows(t.from - nc, cols).transpose();
      const long ld = f->rowptr[t.supernode + 1] - f->rowptr[t.supernode];
      double* out = value + f->panel[t.supernode];
      const int* r = f->rows + f->rowptr[s] + t.from;
      const int* place = f->place + t.place;
      const int base = f->first[t.supernode];
      for (long c = 0; c < cols; ++c) {
        double* o = out + (r[c] - base) * ld;
        const double* w = work.data() + c * rows;
        for (long i = c; i < rows; ++i) o[place[i]] -= w[i];
      }
    }
  }
  *logdet = 2 * sum;
  return 0;
}

// X (m x nrhs, in the order of the factor) = L^{-1} X. T: work, below x nrhs.
void forward(const mgcvst::CholView* f, const double* value, double* X, int nrhs, MatD& T) {
  for (int s = 0; s < f->supernodes; ++s) {
    const long nr = f->rowptr[s + 1] - f->rowptr[s], nc = f->first[s + 1] - f->first[s];
    const double* panel = value + f->panel[s];
    PanelC L(panel, nc, nc, Stride(nr));
    Panel x(X + f->first[s], nc, nrhs, Stride(f->size));
    L.triangularView<Eigen::Lower>().solveInPlace(x);
    if (nr == nc) continue;
    PanelC B(panel + nc, nr - nc, nc, Stride(nr));
    Panel t(T.data(), nr - nc, nrhs, Stride(nr - nc));
    t.noalias() = B * x;
    const int* r = f->rows + f->rowptr[s] + nc;
    for (int c = 0; c < nrhs; ++c) {
      double* o = X + (long)c * f->size;
      const double* w = T.data() + c * (nr - nc);
      for (long i = 0; i < nr - nc; ++i) o[r[i]] -= w[i];
    }
  }
}

void backward(const mgcvst::CholView* f, const double* value, double* X, int nrhs, MatD& T) {
  for (int s = f->supernodes - 1; s >= 0; --s) {
    const long nr = f->rowptr[s + 1] - f->rowptr[s], nc = f->first[s + 1] - f->first[s];
    const double* panel = value + f->panel[s];
    PanelC L(panel, nc, nc, Stride(nr));
    Panel x(X + f->first[s], nc, nrhs, Stride(f->size));
    if (nr > nc) {
      const int* r = f->rows + f->rowptr[s] + nc;
      for (int c = 0; c < nrhs; ++c) {
        const double* o = X + (long)c * f->size;
        double* w = T.data() + c * (nr - nc);
        for (long i = 0; i < nr - nc; ++i) w[i] = o[r[i]];
      }
      PanelC B(panel + nc, nr - nc, nc, Stride(nr));
      Panel t(T.data(), nr - nc, nrhs, Stride(nr - nc));
      x.noalias() -= B.transpose() * t;
    }
    L.transpose().triangularView<Eigen::Upper>().solveInPlace(x);
  }
}

// X (m x nrhs) = S^{-1} X.
void chol_solve(const mgcvst::CholView* f, const double* value, double* X, int nrhs) {
  const int m = f->size;
  MatD Y(m, nrhs), T(f->below, nrhs);
  for (int c = 0; c < nrhs; ++c) for (int i = 0; i < m; ++i) Y(f->order[i], c) = X[(long)c * m + i];
  forward(f, value, Y.data(), nrhs, T);
  backward(f, value, Y.data(), nrhs, T);
  for (int c = 0; c < nrhs; ++c) for (int i = 0; i < m; ++i) X[(long)c * m + i] = Y(f->order[i], c);
}

// Reduced curvature M = C' (K - K S K - U Vp U') C / tau (r x r, symmetric)
// with S = H^{-1} - h h' / hden, H = P' L L' P and h = H^{-1} g. With
// Z = L^{-1} P K C it is C' K C - Z' Z + (C' K h)(C' K h)' / hden - ..., one
// triangle by symmetric products. Ct = C' (r x m); K sparse, by column.
void curvature(const mgcvst::CholView* f, const double* value, const int* Kp, const int* Ki,
               const double* Kx, const double* Ct, int r, const double* h, double hden,
               const double* U, int p, const double* Vp, double tau, double* out) {
  const int m = f->size;
  MapCD C(Ct, r, m);
  MatD Y = MatD::Zero(r, m);  // (K C)'
  VecD Kh = VecD::Zero(m);
  for (int j = 0; j < m; ++j) {
    for (int k = Kp[j]; k < Kp[j + 1]; ++k) {
      Y.col(Ki[k]) += Kx[k] * C.col(j);
      Kh[Ki[k]] += Kx[k] * h[j];
    }
  }
  MapD M(out, r, r);
  M.setZero();
  M.triangularView<Eigen::Lower>() += Y * C.transpose();
  {
    const int block = 64;
    MatD Z(m, block), T(f->below, block);
    MatD All(m, r);
    for (int c0 = 0; c0 < r; c0 += block) {
      const int w = r - c0 < block ? r - c0 : block;
      for (int i = 0; i < m; ++i) {
        const int to = f->order[i];
        for (int c = 0; c < w; ++c) Z(to, c) = Y(c0 + c, i);
      }
      forward(f, value, Z.data(), w, T);
      All.middleCols(c0, w) = Z.leftCols(w);
    }
    M.selfadjointView<Eigen::Lower>().rankUpdate(All.transpose(), -1.0);
  }
  const VecD z = C * Kh;
  M.selfadjointView<Eigen::Lower>().rankUpdate(z, 1.0 / hden);
  if (p) {
    const MatD CU = C * MapCD(U, m, p);
    const MatD CUV = CU * MapCD(Vp, p, p);
    M.triangularView<Eigen::Lower>() -= CUV * CU.transpose();
  }
  for (int j = 0; j < r; ++j) {
    for (int i = j; i < r; ++i) M(j, i) = M(i, j) = M(i, j) / tau;
  }
}

// The dense part of the Newton system: B = A' W X (m x p) and G = X' W X
// (p x p, lower triangle), Xt = X' (p x n), At = A' sparse by column (a column
// per observation).
void weighted_cross(const int* Ap, const int* Ai, const double* Ax, const double* Xt,
                    const double* w, int n, int m, int p, double* B, double* G) {
  MapCD X(Xt, p, n);
  MatD Bt = MatD::Zero(p, m), WX(p, n);
  for (int i = 0; i < n; ++i) {
    WX.col(i) = w[i] * X.col(i);
    for (int k = Ap[i]; k < Ap[i + 1]; ++k) Bt.col(Ai[k]) += Ax[k] * WX.col(i);
  }
  MapD(B, m, p) = Bt.transpose();
  MapD g(G, p, p);
  g.setZero();
  g.triangularView<Eigen::Lower>() += WX * X.transpose();
}
