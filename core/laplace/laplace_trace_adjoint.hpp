#pragma once

#include "sparse_huu_factorization.hpp"
#include <Eigen/Dense>
#include <stdexcept>
#include <vector>

namespace quadra {
namespace laplace {

// Shared implementation of the adjoint contraction already used by
// SparseExactLaplaceIterationWorkspace. The input is the partial gradient of
// 0.5 logdet(H_uu) with theta and u treated as independent coordinates.
template <class CrossDerivativeFn>
Eigen::VectorXd logdet_gradient_from_trace_contraction(
    const Eigen::VectorXd &partial_gradient, int theta_dim,
    const SparseHuuFactorization &factor,
    const std::vector<int> &active_directions,
    const CrossDerivativeFn &cross_derivative) {
  if (theta_dim <= 0 || partial_gradient.size() != theta_dim + factor.rows())
    throw std::invalid_argument("trace contraction gradient has wrong length");
  const Eigen::VectorXd random_trace = partial_gradient.tail(factor.rows());
  const Eigen::VectorXd solved_random_trace = factor.solve(random_trace);
  Eigen::VectorXd gradient = Eigen::VectorXd::Zero(theta_dim);
  for (int direction : active_directions) {
    if (direction < 0 || direction >= theta_dim)
      throw std::out_of_range("trace contraction direction out of range");
    const auto cross = cross_derivative(direction);
    if (cross.size() != factor.rows())
      throw std::invalid_argument(
          "cross derivative callback returned wrong length");
    // U=-H_uu^{-1} H_u,theta: U' r=-H_u,theta' H_uu^{-1} r.
    gradient[direction] =
        partial_gradient[direction] - cross.dot(solved_random_trace);
  }
  return gradient;
}

} // namespace laplace
} // namespace quadra
