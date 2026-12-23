// Paired marginal-value trial benchmark; no gradient or fit speed claims.
#include "core/autodiff.hpp"
#include "include/quadra/stats/laplace.hpp"
#include "julia/examples/suite/random_intercept.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>

DECLARE_ADGRAPH();
struct Model {
  QuadraJuliaModel objective;
  template <class Context> void initialize(Context &) {}
  template <class T, class Context>
  T evaluate(const std::vector<T> &p, Context &) const {
    return objective.template evaluate<T>(p);
  }
};
int main() {
  using Clock = std::chrono::steady_clock;
  std::cout << "groups,full_trial_ms,value_only_trial_ms,speedup,full_mixed_"
               "sweeps,value_only_mixed_sweeps\n";
  for (int n : {100, 1000}) {
    std::vector<double> data{static_cast<double>(n)};
    for (int c = 1; c <= n; ++c)
      for (int j = 1; j <= 3; ++j)
        data.push_back(1.2 + 0.3 * std::sin(0.13 * c) + 0.1 * std::cos(j));
    Model model{QuadraJuliaModel(data)};
    quadra::ParameterPartition partition;
    partition.fixed_indices_m = {0, 1, 2};
    for (int i = 0; i < n; ++i)
      partition.random_indices_m.push_back(3 + i);
    quadra::LaplaceObjectiveOptions options;
    options.newton_m.gradient_tolerance_m = 1e-8;
    quadra::stats::LaplaceEvaluator<Model> full(model, std::vector<double>(n),
                                                partition, options);
    quadra::stats::LaplaceEvaluator<Model> lean(model, std::vector<double>(n),
                                                partition, options);
    std::vector<double> theta{1., std::log(0.3), std::log(0.5)};
    // Keep native discovery diagnostics out of the CSV stream.
    auto *saved_output = std::cout.rdbuf(std::cerr.rdbuf());
    full.evaluate(theta, true);
    lean.evaluate(theta, false); // setup excluded
    std::cout.rdbuf(saved_output);
    const auto full_before = full.mixed_evaluation_count();
    const auto lean_before = lean.mixed_evaluation_count();
    std::vector<double> full_times, lean_times;
    for (int k = 0; k < 51; ++k) {
      auto p = theta;
      for (int j = 0; j < 3; ++j)
        p[j] += 0.001 * std::sin(k + 1) * (1. + 0.1 * j);
      quadra::LaplaceObjectiveResult a, b;
      auto run_full = [&] {
        const auto start = Clock::now();
        a = full.evaluate(p, true);
        full_times.push_back(
            std::chrono::duration<double, std::milli>(Clock::now() - start)
                .count());
      };
      auto run_lean = [&] {
        const auto start = Clock::now();
        b = lean.evaluate(p, false);
        lean_times.push_back(
            std::chrono::duration<double, std::milli>(Clock::now() - start)
                .count());
      };
      if (k % 2) {
        run_full();
        run_lean();
      } else {
        run_lean();
        run_full();
      }
      if (!a.converged_m || !b.converged_m ||
          std::abs(a.laplace_objective_m - b.laplace_objective_m) > 1e-9 ||
          a.u_hat_m != b.u_hat_m || b.mixed_hessian_m.size() != 0)
        throw std::runtime_error("lean/full trial disagreement");
    }
    std::sort(full_times.begin(), full_times.end());
    std::sort(lean_times.begin(), lean_times.end());
    if (lean.mixed_evaluation_count() != lean_before)
      throw std::runtime_error("value-only trials computed mixed derivatives");
    std::cout << n << ',' << std::setprecision(9) << full_times[25] << ','
              << lean_times[25] << ',' << full_times[25] / lean_times[25] << ','
              << full.mixed_evaluation_count() - full_before << ','
              << lean.mixed_evaluation_count() - lean_before << '\n';
  }
}
