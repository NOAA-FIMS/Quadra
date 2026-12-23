#pragma once
// Storage prototype for the existing Takahashi recurrence; benchmark-only.
#include "core/laplace/sparse_huu_factorization.hpp"
class CompactSelectedProbe {
public:
  CompactSelectedProbe(
      const Eigen::SparseMatrix<double> &lower, const Eigen::VectorXd &D,
      const Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic, int> &P)
      : selected_(lower), permutation_(D.size()) {
    selected_.makeCompressed();
    bool missing = false;
    for (int i = 0; i < D.size(); ++i) {
      permutation_[i] = P.indices()[i];
      missing = missing || slot(i, i) < 0;
    }
    if (missing) {
      for (int i = 0; i < D.size(); ++i)
        selected_.coeffRef(i, i) = 0.;
      selected_.makeCompressed();
    }
    std::fill(selected_.valuePtr(), selected_.valuePtr() + selected_.nonZeros(),
              0.);
    std::size_t maximum = 0;
    for (int i = 0; i < D.size(); ++i) {
      std::size_t count = 0;
      for (Eigen::SparseMatrix<double>::InnerIterator e(lower, i); e; ++e)
        if (e.row() > i)
          ++count;
      maximum = std::max(maximum, count);
    }
    std::vector<std::pair<int, double>> children;
    children.reserve(maximum);
    for (int i = D.size() - 1; i >= 0; --i) {
      children.clear();
      for (Eigen::SparseMatrix<double>::InnerIterator e(lower, i); e; ++e)
        if (e.row() > i)
          children.emplace_back(e.row(), e.value());
      for (const auto &j : children) {
        double sum = 0.;
        for (const auto &k : children)
          sum += k.second * factor_value(k.first, j.first);
        set(i, j.first, -sum);
      }
      if (!(D[i] > 0.) || !std::isfinite(D[i]))
        throw std::runtime_error("invalid LDLT diagonal");
      double diagonal = 1. / D[i];
      for (const auto &child : children)
        diagonal -= child.second * factor_value(i, child.first);
      set(i, i, diagonal);
    }
  }
  double value(int row, int col) const {
    return factor_value(permutation_.at(row), permutation_.at(col));
  }

private:
  Eigen::Index slot(int row, int col) const {
    if (row < col)
      std::swap(row, col);
    const auto begin = selected_.outerIndexPtr()[col],
               end = selected_.outerIndexPtr()[col + 1];
    const auto *found = std::lower_bound(selected_.innerIndexPtr() + begin,
                                         selected_.innerIndexPtr() + end, row);
    return found == selected_.innerIndexPtr() + end || *found != row
               ? -1
               : found - selected_.innerIndexPtr();
  }
  double factor_value(int row, int col) const {
    const auto index = slot(row, col);
    if (index < 0)
      throw std::out_of_range("missing selected fill");
    return selected_.valuePtr()[index];
  }
  void set(int row, int col, double value) {
    const auto index = slot(row, col);
    if (index < 0)
      throw std::out_of_range("missing selected fill");
    selected_.valuePtr()[index] = value;
  }
  Eigen::SparseMatrix<double> selected_;
  std::vector<int> permutation_;
};
