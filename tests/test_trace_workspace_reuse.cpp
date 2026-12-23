#define EIGEN_RUNTIME_NO_MALLOC
#include "../core/laplace/sparse_huu_factorization.hpp"
#include "../include/quadra/stats/laplace.hpp"
#include "../julia/benchmarks/native_trace_fixture.hpp"
#include <iostream>
DECLARE_ADGRAPH();
struct HeavyFillModel {
  Eigen::MatrixXd matrix;
  HeavyFillModel() : matrix(Eigen::MatrixXd::Identity(50, 50) * 4.) {
    for (int i = 0; i < 50; ++i)
      for (int j = 0; j < i; ++j)
        if (((std::uint32_t(i + 1) * 2654435761U) ^
             (std::uint32_t(j + 7) * 2246822519U)) %
                5U ==
            0)
          matrix(i, j) = matrix(j, i) = .04;
  }
  template <class C> void initialize(C &) {}
  template <class T, class C> T evaluate(const std::vector<T> &p, C &) const {
    T value = T(.5) * p[0] * p[0];
    for (int i = 0; i < 50; ++i) {
      value += T(.5) * (T(4.) + exp(p[0])) * p[i + 1] * p[i + 1];
      for (int j = 0; j < i; ++j)
        if (matrix(i, j) != 0.)
          value += T(matrix(i, j)) * p[i + 1] * p[j + 1];
    }
    return value;
  }
};
struct ConstantCurvatureModel : HeavyFillModel {
  ConstantCurvatureModel() {
    matrix = Eigen::MatrixXd::Identity(50, 50) * 4.;
    for (int i = 3; i < 50; ++i)
      matrix(i, i - 3) = matrix(i - 3, i) = .1;
  }
  template <class T, class C> T evaluate(const std::vector<T> &p, C &) const {
    T value = T(50.) * p[0] * p[0];
    for (int i = 0; i < 50; ++i) {
      value += T(2.) * p[i + 1] * p[i + 1] + p[0] * p[i + 1];
      for (int j = 0; j < i; ++j)
        if (matrix(i, j) != 0.)
          value += T(matrix(i, j)) * p[i + 1] * p[j + 1];
    }
    return value;
  }
};
int main() {
  using quadra::laplace::ReverseHessianTraceWorkspace;
  NativeTraceFixture small(17, 3), large(73, 12);
  ReverseHessianTraceWorkspace workspace;
  small.check(small.reuse(workspace));
  const auto bytes = workspace.reserved_bytes();
  const auto *records = workspace.records.data();
  const auto *bars = workspace.primal_bar.data();
  for (double phase : {.1, .3, .7}) {
    small.update(phase);
    Eigen::internal::set_is_malloc_allowed(false);
    const auto &reused = small.reuse(workspace);
    Eigen::internal::set_is_malloc_allowed(true);
    small.check(reused);
    const auto owned = small.fresh();
    small.check(owned);
    if (!reused.input_gradient.isApprox(owned.input_gradient, 1e-12) ||
        workspace.reserved_bytes() != bytes ||
        workspace.records.data() != records ||
        workspace.primal_bar.data() != bars)
      throw std::runtime_error(
          "stable contraction did not reuse scratch storage");
  }
  bool limited = false;
  try {
    small.reuse(workspace, 1);
  } catch (const std::length_error &) {
    limited = true;
  }
  if (!limited)
    throw std::runtime_error("retained workspace bypassed operation cap");
  small.check(
      small.reuse(workspace)); // recover after a partially recorded sweep
  large.check(large.reuse(workspace)); // grow and use a different graph
  if (workspace.reserved_bytes() <= bytes)
    throw std::runtime_error("workspace failed to grow");
  small.check(
      small.reuse(workspace)); // shrink dimensions without stale adjoints
  workspace.release();
  if (workspace.reserved_bytes() != 0)
    throw std::runtime_error("workspace release retained storage");
  small.check(small.reuse(workspace));
  // Selected-inverse sparse traces and an entry outside the factor fill.
  Eigen::MatrixXd matrix = Eigen::MatrixXd::Identity(8, 8) * 4.;
  for (int i = 1; i < 8; ++i)
    matrix(i, i - 1) = matrix(i - 1, i) = -.3;
  matrix(0, 7) = matrix(7, 0) = .2;
  quadra::laplace::SparseHuuFactorization factor(
      quadra::laplace::dense_to_sparse(matrix));
  auto selected = factor.selected_inverse();
  const auto derivative = quadra::laplace::dense_to_sparse(matrix * .1);
  const double expected =
      (matrix.inverse() * Eigen::MatrixXd(derivative)).trace();
  if (!selected.supports(derivative) ||
      std::abs(selected.trace_inverse_times(derivative) - expected) > 1e-10)
    throw std::runtime_error(
        "selected sparse trace differs from dense reference");
  Eigen::MatrixXd tri = Eigen::MatrixXd::Identity(8, 8) * 4.;
  for (int i = 1; i < 8; ++i)
    tri(i, i - 1) = tri(i - 1, i) = -.8;
  quadra::laplace::SparseHuuFactorization tridiagonal(
      quadra::laplace::dense_to_sparse(tri));
  auto tri_inverse = tridiagonal.selected_inverse();
  Eigen::MatrixXd outside = Eigen::MatrixXd::Identity(8, 8);
  outside(0, 2) = outside(2, 0) = .5;
  const auto outside_sparse = quadra::laplace::dense_to_sparse(outside);
  const double outside_expected = (tri.inverse() * outside).trace();
  if (tri_inverse.supports(outside_sparse) ||
      std::abs(tridiagonal.trace_inverse_times_streaming(outside_sparse) -
               outside_expected) > 1e-10)
    throw std::runtime_error(
        "outside-fill streaming trace differs from dense reference");
  std::vector<Eigen::SparseMatrix<double>> derivatives(3);
  derivatives[0] = outside_sparse;
  derivatives[2] = derivative; // inactive direction is intentionally empty
  const auto batch =
      tridiagonal.traces_inverse_times_streaming(derivatives, {0, 2});
  if (std::abs(batch[0] - outside_expected) > 1e-10 || batch[1] != 0. ||
      std::abs(batch[2] -
               (tri.inverse() * Eigen::MatrixXd(derivative)).trace()) > 1e-10)
    throw std::runtime_error(
        "batched streaming changed active-direction traces");
  HeavyFillModel heavy;
  const Eigen::MatrixXd H =
      heavy.matrix + std::exp(.2) * Eigen::MatrixXd::Identity(50, 50);
  quadra::laplace::SparseHuuFactorization heavy_factor(
      quadra::laplace::dense_to_sparse(H));
  if (heavy_factor.selected_inverse_estimated_bytes() <=
      50U * 50U * sizeof(double))
    throw std::runtime_error(
        "heavy-fill fixture did not exercise streaming budget");
  quadra::ParameterPartition partition;
  partition.fixed_indices_m = {0};
  for (int i = 0; i < 50; ++i)
    partition.random_indices_m.push_back(i + 1);
  quadra::laplace::ExactLaplaceGradientEngineOptions options;
  options.hdot_workers = 1;
  options.discover_active_directions = false;
  quadra::stats::ExactLaplaceEvaluator<HeavyFillModel> evaluator(
      heavy, {.2}, std::vector<double>(50), partition, {}, options);
  const auto score = evaluator.evaluate({.2});
  if (!score.success ||
      std::abs(score.gradient[0] -
               (.2 + .5 * std::exp(.2) * H.inverse().trace())) > 1e-9)
    throw std::runtime_error(
        "heavy-fill streaming gradient differs from dense reference");
  ConstantCurvatureModel constant;
  quadra::stats::ExactLaplaceEvaluator<ConstantCurvatureModel> zero_trace(
      constant, {.2}, std::vector<double>(50), partition, {}, options);
  const auto zero_score = zero_trace.evaluate({.2});
  const double zero_expected = .2 * (100. - constant.matrix.inverse().sum());
  if (!zero_score.success ||
      std::abs(zero_score.gradient[0] - zero_expected) > 1e-9)
    throw std::runtime_error("zero Hdot shortcut changed the fixed-mean score");
  std::cout << "PASS: trace workspace reuse, cap recovery, graph changes, "
               "release, and sparse traces\n";
}
