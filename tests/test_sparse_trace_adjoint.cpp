#include "../include/quadra/stats/laplace.hpp"
#include "../julia/benchmarks/nonlinear_models.hpp"
#include <iostream>
DECLARE_ADGRAPH();
struct SparseAdjointModel : QuadraJuliaModel {
  using QuadraJuliaModel::QuadraJuliaModel;
  template <class C> void initialize(C &) {}
  template <class T, class C> T evaluate(const std::vector<T> &p, C &) const {
    T value = QuadraJuliaModel::evaluate(p);
    // Change operation topology, retaining the same random Hessian pattern.
    if (quadra::value_of(p[0]) > .15)
      value += T(.02) * exp(p[0] + p[k + 1]);
    return value;
  }
};
void check(bool higher_fill) {
  // Preserve the established positional aggregate prefix of native options.
  const quadra::laplace::ExactLaplaceGradientEngineOptions legacy{
      0., 0., false, 1, true, -1};
  if (legacy.sparse_trace_memory_cap_bytes != 64U * 1024U * 1024U)
    throw std::runtime_error("native option aggregate prefix changed");
  constexpr int n = 64, k = 4;
  std::vector<double> data{1., n, k, higher_fill ? 1. : double(n - 10)};
  for (int i = 1; i <= n; ++i)
    data.push_back(2 + (5 * i) % 17);
  if (higher_fill)
    for (int lag : {3, 17, 43})
      data.push_back(lag);
  SparseAdjointModel model(data);
  quadra::ParameterPartition partition;
  for (int j = 0; j <= k; ++j)
    partition.fixed_indices_m.push_back(j);
  for (int i = 0; i < n; ++i)
    partition.random_indices_m.push_back(k + 1 + i);
  std::vector<double> fixed(k + 1, .02), random(n, 0.);
  fixed[0] = .1;
  fixed[k] = std::log(.7);
  quadra::LaplaceObjectiveOptions objective;
  objective.newton_m.gradient_tolerance_m = 1e-10;
  quadra::laplace::ExactLaplaceGradientEngineOptions fast_options;
  fast_options.discover_active_directions = false;
  fast_options.hdot_workers = 1;
  auto directional_options = fast_options;
  directional_options.sparse_trace_memory_cap_bytes = 0;
  auto bounded_options = fast_options;
  bounded_options.sparse_trace_memory_cap_bytes = 1;
  auto parallel_options = fast_options;
  parallel_options.hdot_workers = 2;
  using Evaluator = quadra::stats::ExactLaplaceEvaluator<SparseAdjointModel>;
  Evaluator fast(model, fixed, random, partition, objective, fast_options);
  Evaluator directional(model, fixed, random, partition, objective,
                        directional_options);
  Evaluator bounded(model, fixed, random, partition, objective,
                    bounded_options);
  Evaluator parallel(model, fixed, random, partition, objective,
                     parallel_options);
  for (double intercept : {.1, .2, -.1, .23, .1}) {
    fixed[0] = intercept;
    fixed[1] += .003;
    const auto expected = directional.evaluate(fixed);
    const auto actual = fast.evaluate(fixed);
    const auto fallback = bounded.evaluate(fixed);
    const auto threaded = parallel.evaluate(fixed);
    if (!expected.success || !actual.success || !fallback.success ||
        !threaded.success)
      throw std::runtime_error("sparse adjoint evaluation failed");
    for (int j = 0; j <= k; ++j) {
      if (std::abs(actual.gradient[j] - expected.gradient[j]) > 1e-8 ||
          std::abs(fallback.gradient[j] - expected.gradient[j]) > 1e-8 ||
          std::abs(threaded.gradient[j] - expected.gradient[j]) > 1e-8)
        throw std::runtime_error(
            "adjoint/capped/threaded score differs from directional score");
      auto plus = fixed, minus = fixed;
      const double h = 1e-5;
      plus[j] += h;
      minus[j] -= h;
      const auto p = directional.evaluate_objective(
          plus, expected.objective.u_hat_m, false);
      const auto m = directional.evaluate_objective(
          minus, expected.objective.u_hat_m, false);
      const double fd =
          (p.laplace_objective_m - m.laplace_objective_m) / (2 * h);
      if (!p.converged_m || !m.converged_m || !p.logdet_ok_m ||
          !m.logdet_ok_m || !std::isfinite(fd) ||
          !std::isfinite(actual.gradient[j]) ||
          std::abs(fd - actual.gradient[j]) > 2e-5)
        throw std::runtime_error(
            "sparse adjoint differs from marginal-value differences");
    }
  }
  if (!fast.trace_workspace_bytes() || directional.trace_workspace_bytes())
    throw std::runtime_error("sparse direct route was not exercised");
  if (!fast.hdot_tape_rebuild_count())
    throw std::runtime_error("sparse direct topology did not rebuild");
  // An extreme mode trial must not poison the persistent contraction state.
  auto bad = fixed;
  bad[0] = 1000.;
  try {
    (void)fast.evaluate(bad);
  } catch (const std::exception &) {
  }
  const auto recovered = fast.evaluate(fixed, random);
  const auto reference = directional.evaluate(fixed, random);
  if (!recovered.success || !reference.success)
    throw std::runtime_error("sparse adjoint recovery failed");
  for (int j = 0; j <= k; ++j)
    if (std::abs(recovered.gradient[j] - reference.gradient[j]) > 1e-8)
      throw std::runtime_error("sparse adjoint recovery changed score");
  std::cout << "PASS: sparse adjoint reuse, directional/cap/thread fallback, "
               "topology and recovery\n";
}

int main() {
  check(false);
  check(true);
}
