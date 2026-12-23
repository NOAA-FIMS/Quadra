#define EIGEN_RUNTIME_NO_MALLOC
#include "../core/laplace/sparse_huu_factorization.hpp"
#include <iostream>
#include <stdexcept>

using quadra::laplace::dense_to_sparse;
using quadra::laplace::SparseHuuFactorization;

void check(SparseHuuFactorization &factor, const Eigen::MatrixXd &matrix,
           quadra::laplace::SparseHuuSolveWorkspace &workspace,
           quadra::laplace::SparseInverseColumnAccessor &streamed) {
  const Eigen::VectorXd rhs = Eigen::VectorXd::LinSpaced(matrix.rows(), 1., 2.);
  const Eigen::VectorXd expected = matrix.ldlt().solve(rhs);
  if (!factor.solve(rhs).isApprox(expected, 1e-11) ||
      std::abs(factor.logdet() - std::log(matrix.determinant())) > 1e-11)
    throw std::runtime_error(
        "reused solve/logdet differs from dense reference");
  const Eigen::MatrixXd inverse = matrix.inverse();
  for (int col = matrix.cols() - 1; col >= 0; --col)
    for (int row = 0; row < matrix.rows(); ++row)
      if (std::abs(streamed.value(row, col) - inverse(row, col)) > 1e-11)
        throw std::runtime_error(
            "streamed inverse entry differs from dense inverse");
  const auto solves = streamed.column_solve_count();
  (void)streamed.value(0, 0);
  if (streamed.column_solve_count() != solves)
    throw std::runtime_error("inverse column cache missed a repeated column");
  Eigen::internal::set_is_malloc_allowed(false);
  const double guarded = streamed.value(0, static_cast<int>(matrix.cols() - 1));
  Eigen::internal::set_is_malloc_allowed(true);
  if (std::abs(guarded - inverse(0, matrix.cols() - 1)) > 1e-11 ||
      streamed.reserved_bytes() > 3U * matrix.rows() * sizeof(double))
    throw std::runtime_error(
        "streamed inverse column failed allocation/payload guard");
  const auto selected = factor.selected_inverse();
  for (int i = 0; i < matrix.rows(); ++i)
    if (std::abs(selected.value(i, i) - inverse(i, i)) > 1e-11)
      throw std::runtime_error("stale selected inverse after refactorization");
  const auto identity =
      dense_to_sparse(Eigen::MatrixXd::Identity(matrix.rows(), matrix.cols()));
  if (std::abs(factor.trace_inverse_times(identity) - inverse.trace()) > 1e-11)
    throw std::runtime_error("stale structured selected inverse");
  Eigen::VectorXd output(matrix.rows());
  factor.solve_into(rhs, output, workspace);
  if (!output.isApprox(expected, 1e-11))
    throw std::runtime_error("workspace solve differs from dense solve");
  const auto bytes = workspace.reserved_bytes();
  Eigen::internal::set_is_malloc_allowed(false);
  factor.solve_into(rhs, output, workspace);
  // RHS may alias output: the factor-order workspace captures it first.
  output = rhs;
  factor.solve_into(output, output, workspace);
  Eigen::internal::set_is_malloc_allowed(true);
  if (!output.isApprox(expected, 1e-11) || workspace.reserved_bytes() != bytes)
    throw std::runtime_error(
        "workspace solve failed aliasing or capacity reuse");
  Eigen::MatrixXd columns(matrix.rows(), 2);
  columns.col(0) = rhs;
  columns.col(1) = rhs * 2.;
  factor.solve_into(columns.col(1), output, workspace);
  if (!output.isApprox(2. * expected, 1e-11))
    throw std::runtime_error("column expression solve failed");
  bool rejected = false;
  Eigen::VectorXd short_vector(matrix.rows() - 1);
  try {
    factor.solve_into(short_vector, output, workspace);
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  if (!rejected)
    throw std::runtime_error("workspace solve accepted wrong RHS dimensions");
  rejected = false;
  try {
    factor.solve_into(rhs, short_vector, workspace);
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  if (!rejected)
    throw std::runtime_error(
        "workspace solve accepted wrong output dimensions");
}
int main() {
  quadra::laplace::SparseHuuSolveWorkspace solve_workspace;
  Eigen::MatrixXd matrix = Eigen::MatrixXd::Identity(5, 5) * 4.;
  for (int i = 1; i < 5; ++i)
    matrix(i, i - 1) = matrix(i - 1, i) = -0.4;
  SparseHuuFactorization factor(dense_to_sparse(matrix));
  quadra::laplace::SparseInverseColumnAccessor streamed(factor);
  check(factor, matrix, solve_workspace, streamed);
  matrix *= 1.7;
  factor.refactorize(dense_to_sparse(matrix));
  check(factor, matrix, solve_workspace, streamed);
  if (factor.symbolic_analysis_count() != 1 ||
      factor.numeric_factorization_count() != 2)
    throw std::runtime_error("stable pattern did not reuse symbolic analysis");
  // Transition out of tridiagonal structure, then back; invalidate fast
  // inverses.
  matrix(0, 4) = matrix(4, 0) = 0.2;
  factor.refactorize(dense_to_sparse(matrix));
  check(factor, matrix, solve_workspace, streamed);
  if (factor.has_tridiagonal_selected_inverse() ||
      factor.symbolic_analysis_count() != 2)
    throw std::runtime_error("changed pattern retained stale structured state");
  matrix(0, 4) = matrix(4, 0) = 0.;
  factor.refactorize(dense_to_sparse(matrix));
  check(factor, matrix, solve_workspace, streamed);
  if (!factor.has_tridiagonal_selected_inverse() ||
      factor.symbolic_analysis_count() != 3)
    throw std::runtime_error("return to tridiagonal structure failed");
  // Same nnz, different edge locations must trigger new symbolic analysis.
  matrix(0, 4) = matrix(4, 0) = 0.2;
  matrix(0, 1) = matrix(1, 0) = 0.;
  factor.refactorize(dense_to_sparse(matrix));
  check(factor, matrix, solve_workspace, streamed);
  if (factor.symbolic_analysis_count() != 4)
    throw std::runtime_error("same-nnz pattern change was missed");
  // Uncompressed input and dimension changes are supported.
  Eigen::SparseMatrix<double> uncompressed = dense_to_sparse(matrix);
  uncompressed.uncompress();
  factor.refactorize(uncompressed);
  check(factor, matrix, solve_workspace, streamed);
  if (factor.symbolic_analysis_count() != 4)
    throw std::runtime_error("uncompressed input missed identical pattern");
  matrix = Eigen::MatrixXd::Identity(3, 3) * 2.;
  factor.refactorize(dense_to_sparse(matrix));
  check(factor, matrix, solve_workspace, streamed);
  bool rejected = false;
  try {
    factor.refactorize(Eigen::SparseMatrix<double>(3, 3));
  } catch (const std::runtime_error &) {
    rejected = true;
  }
  if (!rejected)
    throw std::runtime_error("singular factorization accepted");
  rejected = false;
  try {
    factor.solve(Eigen::VectorXd::Ones(3).eval());
  } catch (const std::runtime_error &) {
    rejected = true;
  }
  if (!rejected)
    throw std::runtime_error("solve used failed numeric factors");
  rejected = false;
  try {
    (void)streamed.value(0, 0);
  } catch (const std::runtime_error &) {
    rejected = true;
  }
  if (!rejected)
    throw std::runtime_error("streamed inverse reused a failed numeric factor");
  rejected = false;
  quadra::laplace::SparseHuuSolveWorkspace workspace;
  Eigen::VectorXd output(3), rhs = Eigen::VectorXd::Ones(3);
  try {
    factor.solve_into(rhs, output, workspace);
  } catch (const std::runtime_error &) {
    rejected = true;
  }
  if (!rejected)
    throw std::runtime_error("workspace solve used failed numeric factors");
  factor.refactorize(dense_to_sparse(matrix));
  check(factor, matrix, solve_workspace, streamed);
  std::cout << "PASS: sparse symbolic reuse, invalidation and recovery\n";
}
