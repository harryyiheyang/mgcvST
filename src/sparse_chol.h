#ifndef SPDEST_SPARSE_CHOL_H
#define SPDEST_SPARSE_CHOL_H

// Supernodal sparse Cholesky factorization S = P' L L' P of the positive
// definite matrices A' W A + tau Q. The analysis (this file) is done once for
// a pattern; the numerical work runs in the dense kernels of la_kernel.cpp.
//
// Columns of L with the same rows below the diagonal form a supernode, stored
// as one dense column-major panel (its rows: the columns of the supernode,
// then the rows below). Neighbouring supernodes are merged when that adds few
// zeros.

#include <RcppEigen.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>
#include "la_dispatch.h"

namespace mgcvst {

class SparseCholSymbolic {
public:
  using SpMat = Eigen::SparseMatrix<double>;

  // `S` holds at least the lower triangle of the pattern. `order` is the
  // fill-reducing order, order[old] = new; empty: AMD of the pattern.
  explicit SparseCholSymbolic(const SpMat& S, std::vector<int> order = std::vector<int>())
    : m_(S.rows()) {
    if (order.empty()) {
      Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic, int> pinv;
      const SpMat full = S.selfadjointView<Eigen::Lower>();
      Eigen::AMDOrdering<int>()(full, pinv);
      order.resize(m_);
      for (int k = 0; k < m_; ++k) order[pinv.indices()[k]] = k;
    }
    // Lower pattern in this order, by column.
    std::vector<std::vector<int> > col(m_);
    auto fill = [&]() {
      for (auto& c : col) c.clear();
      for (int j = 0; j < S.outerSize(); ++j) {
        for (SpMat::InnerIterator it(S, j); it; ++it) {
          if (it.row() <= j) continue;
          const int a = order[it.row()], b = order[j];
          col[std::min(a, b)].push_back(std::max(a, b));
        }
      }
    };
    fill();
    // Elimination tree and its postorder, which makes supernodes contiguous.
    std::vector<int> parent = structure(col);
    std::vector<int> head(m_, -1), next(m_, -1), post(m_);
    for (int j = m_ - 1; j >= 0; --j) if (parent[j] >= 0) { next[j] = head[parent[j]]; head[parent[j]] = j; }
    int count = 0;
    std::vector<int> stack;
    for (int root = 0; root < m_; ++root) {
      if (parent[root] >= 0) continue;
      stack.push_back(root);
      while (!stack.empty()) {
        const int j = stack.back();
        if (head[j] >= 0) { stack.push_back(head[j]); head[j] = next[head[j]]; }
        else { post[j] = count++; stack.pop_back(); }
      }
    }
    for (int& o : order) o = post[o];
    fill();
    parent = structure(col);
    order_ = order;

    // Fundamental supernodes, then merges with the left neighbour.
    struct Node { int first, last; double nonzeros; };
    std::vector<Node> node;
    auto trapezoid = [&](int first, int last) {
      const double w = last - first + 1, below = col[last].size();
      return w * (w + 1) / 2 + w * below;
    };
    for (int j = 0; j < m_; ++j) {
      const double nz = 1.0 + col[j].size();
      if (!node.empty() && parent[j - 1] == j && col[j - 1].size() == col[j].size() + 1) {
        node.back().last = j;
        node.back().nonzeros += nz;
      } else {
        while (merge_left(node, parent, trapezoid)) {}
        node.push_back({j, j, nz});
      }
    }
    while (merge_left(node, parent, trapezoid)) {}

    first_.push_back(0);
    panel_.push_back(0);
    rowptr_.push_back(0);
    std::vector<int> owner(m_);
    for (size_t s = 0; s < node.size(); ++s) {
      for (int j = node[s].first; j <= node[s].last; ++j) { rows_.push_back(j); owner[j] = s; }
      rows_.insert(rows_.end(), col[node[s].last].begin(), col[node[s].last].end());
      first_.push_back(node[s].last + 1);
      rowptr_.push_back(rows_.size());
      const long nr = rowptr_[s + 1] - rowptr_[s], nc = first_[s + 1] - first_[s];
      panel_.push_back(panel_[s] + nr * nc);
      below_ = std::max<int>(below_, nr - nc);
    }
    // Where the update of a supernode lands in the panels to its right.
    target_ptr_.push_back(0);
    for (size_t s = 0; s < node.size(); ++s) {
      const int* r = rows_.data() + rowptr_[s];
      const int nr = rowptr_[s + 1] - rowptr_[s];
      for (int a = first_[s + 1] - first_[s]; a < nr;) {
        const int t = owner[r[a]];
        int b = a;
        while (b < nr && r[b] < first_[t + 1]) ++b;
        target_.push_back({t, a, b, (long)place_.size()});
        const int* q = rows_.data() + rowptr_[t];
        int at = 0;
        for (int i = a; i < nr; ++i) { while (q[at] != r[i]) ++at; place_.push_back(at); }
        a = b;
      }
      target_ptr_.push_back(target_.size());
    }
  }

  int size() const { return m_; }
  long values() const { return panel_.back(); }
  const std::vector<int>& order() const { return order_; }

  // Position in the panels of entry (i, j) of S, either triangle.
  long slot(int i, int j) const {
    const int a = std::max(order_[i], order_[j]), b = std::min(order_[i], order_[j]);
    const int s = std::upper_bound(first_.begin(), first_.end(), b) - first_.begin() - 1;
    const int* begin = rows_.data() + rowptr_[s];
    const int* end = rows_.data() + rowptr_[s + 1];
    const int* hit = std::lower_bound(begin, end, a);
    if (hit == end || *hit != a) throw std::runtime_error("The pattern of the sparse Cholesky factor is incomplete.");
    return panel_[s] + (long)(b - first_[s]) * (end - begin) + (hit - begin);
  }

  CholView view() const {
    return {m_, (int)first_.size() - 1, below_, first_.data(), rowptr_.data(), rows_.data(),
            panel_.data(), target_ptr_.data(), target_.data(), place_.data(), order_.data()};
  }

private:
  // Fill the columns with the structure of L (sorted) and return the tree.
  std::vector<int> structure(std::vector<std::vector<int> >& col) const {
    std::vector<int> parent(m_, -1), merged;
    for (int j = 0; j < m_; ++j) {
      std::sort(col[j].begin(), col[j].end());
      col[j].erase(std::unique(col[j].begin(), col[j].end()), col[j].end());
      if (col[j].empty()) continue;
      const int p = parent[j] = col[j][0];
      col[p].insert(col[p].end(), col[j].begin() + 1, col[j].end());
    }
    return parent;
  }

  // Merge the last two supernodes when the left one is a child of the right
  // one and the zeros in the merged panel stay few.
  template <class Nodes, class Size>
  static bool merge_left(Nodes& node, const std::vector<int>& parent, const Size& trapezoid) {
    if (node.size() < 2) return false;
    auto& a = node[node.size() - 2];
    const auto& b = node.back();
    const int p = parent[a.last];
    if (p < b.first || p > b.last) return false;
    const double nz = a.nonzeros + b.nonzeros, all = trapezoid(a.first, b.last);
    const int width = b.last - a.first + 1;
    const double allowed = width <= 8 ? 0.5 : width <= 32 ? 0.2 : 0.08;
    if (all - nz > allowed * all) return false;
    a.last = b.last;
    a.nonzeros = nz;
    node.pop_back();
    return true;
  }

  int m_, below_ = 0;
  std::vector<int> order_, first_, rows_, target_ptr_, place_;
  std::vector<long> rowptr_, panel_;
  std::vector<CholTarget> target_;
};

// The numerical factor of one matrix on a shared analysis.
class SparseChol {
public:
  explicit SparseChol(const SparseCholSymbolic& symbolic)
    : symbolic_(symbolic), la_(la()), value_(symbolic.values()) {}

  // The panels: set to zero, add the entries of S at slot(i, j), factor().
  std::vector<double>& values() { return value_; }
  const double* values() const { return value_.data(); }
  const SparseCholSymbolic& symbolic() const { return symbolic_; }

  bool factor() {
    const CholView v = symbolic_.view();
    return la_.chol_factor(&v, value_.data(), &logdet_) == 0 && std::isfinite(logdet_);
  }
  double logdet() const { return logdet_; }

  // S^{-1} B.
  Eigen::MatrixXd solve(const Eigen::Ref<const Eigen::MatrixXd>& B) const {
    Eigen::MatrixXd X = B;
    const CholView v = symbolic_.view();
    la_.chol_solve(&v, value_.data(), X.data(), X.cols());
    return X;
  }

private:
  const SparseCholSymbolic& symbolic_;
  const LaFns& la_;
  std::vector<double> value_;
  double logdet_ = 0;
};

}  // namespace mgcvst
#endif
