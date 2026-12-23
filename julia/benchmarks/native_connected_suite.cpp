// Full native fits, comparing existing directional and integrated adjoint
// routes.
#include "include/quadra/stats/laplace.hpp"
#include "nonlinear_models.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <sstream>
DECLARE_ADGRAPH();
struct ConnectedModel : QuadraJuliaModel {
  using QuadraJuliaModel::QuadraJuliaModel;
  template <class C> void initialize(C &) {}
  template <class T, class C> T evaluate(const std::vector<T> &p, C &) const {
    return QuadraJuliaModel::evaluate(p);
  }
};
using Clock = std::chrono::steady_clock;
struct FitSample {
  double ms, setup_ms;
  std::size_t trace_bytes;
  quadra::stats::LaplaceOptimizerResult fit;
};
int main(int argc, char **argv) {
  const int n = argc > 1 ? std::stoi(argv[1]) : 200;
  const std::string kind = argc > 2 ? argv[2] : "connected";
  const int repeats = argc > 3 ? std::stoi(argv[3]) : 5;
  if (n < 48 || repeats < 1 || (kind != "connected" && kind != "fill"))
    throw std::invalid_argument(
        "n>=48, positive repeats and connected/fill required");
  constexpr int k = 12;
  std::vector<int> extras =
      kind == "connected"
          ? std::vector<int>{std::max(3, int(std::lround(std::sqrt(n))))}
          : std::vector<int>{3, 17, 43};
  std::vector<double> data{1., double(n), double(k), 1.};
  for (int i = 1; i <= n; ++i)
    data.push_back(2 + (5 * i) % 17);
  for (int lag : extras)
    data.push_back(lag);
  ConnectedModel model(data);
  std::vector<double> fixed(k + 1, 0.), random(n, 0.);
  fixed[0] = .1;
  fixed[k] = std::log(.7);
  quadra::ParameterPartition partition;
  for (int j = 0; j <= k; ++j)
    partition.fixed_indices_m.push_back(j);
  for (int i = 0; i < n; ++i)
    partition.random_indices_m.push_back(k + 1 + i);
  quadra::LaplaceObjectiveOptions objective;
  objective.newton_m.gradient_tolerance_m = 1e-10;
  quadra::laplace::ExactLaplaceGradientEngineOptions engine;
  engine.discover_active_directions = false;
  engine.hdot_workers = 1;
  quadra::stats::LaplaceOptimizerOptions optimizer;
  optimizer.gradient_tolerance = 1e-5;
  optimizer.max_iterations = 300;
  using Evaluator = quadra::stats::ExactLaplaceEvaluator<ConnectedModel>;
  auto run = [&](bool enabled) {
    auto options = engine;
    if (!enabled)
      options.sparse_trace_memory_cap_bytes = 0;
    const auto start = Clock::now();
    Evaluator evaluator(model, fixed, random, partition, objective, options);
    const double setup =
        std::chrono::duration<double, std::milli>(Clock::now() - start).count();
    auto fit = quadra::stats::optimize_laplace(evaluator, fixed, optimizer);
    const double ms =
        std::chrono::duration<double, std::milli>(Clock::now() - start).count();
    if (!fit.converged || !std::isfinite(fit.objective) ||
        fit.gradient_norm > 1e-5)
      throw std::runtime_error("connected native fit failed: " + fit.message);
    return FitSample{ms, setup, evaluator.trace_workspace_bytes(),
                     std::move(fit)};
  };
  (void)run(false);
  (void)run(true);
  std::vector<FitSample> before, after;
  double max_parameter_difference = 0., max_objective_difference = 0.;
  for (int r = 0; r < repeats; ++r) {
    FitSample a, b;
    if (r % 2) {
      b = run(true);
      a = run(false);
    } else {
      a = run(false);
      b = run(true);
    }
    double diff = 0.;
    for (int j = 0; j <= k; ++j)
      diff = std::max(diff, std::abs(a.fit.fixed[j] - b.fit.fixed[j]));
    const double value_diff = std::abs(a.fit.objective - b.fit.objective);
    if (diff > 1e-4 || value_diff > 1e-6)
      throw std::runtime_error("connected native fit routes disagree");
    max_parameter_difference = std::max(max_parameter_difference, diff);
    max_objective_difference = std::max(max_objective_difference, value_diff);
    before.push_back(std::move(a));
    after.push_back(std::move(b));
  }
  auto by_time = [](const auto &a, const auto &b) { return a.ms < b.ms; };
  std::sort(before.begin(), before.end(), by_time);
  std::sort(after.begin(), after.end(), by_time);
  Evaluator reference(model, fixed, random, partition, objective, engine);
  const auto initial = reference.evaluate_objective(fixed, random);
  quadra::laplace::SparseHuuFactorization factor(initial.hessian_random_m);
  const auto estimate = factor.selected_inverse_estimated_bytes();
  const auto budget = std::min(std::size_t(n) * std::size_t(n) * sizeof(double),
                               std::size_t(64U * 1024U * 1024U));
  std::cout << "model,nrandom,nfixed,extra_lags,route,full_fit_ms,setup_ms,"
               "iterations,gradient_norm,objective,parameters,trace_workspace_"
               "bytes,selected_estimate_bytes,selected_budget_bytes,selected_"
               "fits_budget,successful_repeats,max_parameter_difference,max_"
               "objective_difference,max_fd_error\n";
  for (int route = 0; route < 2; ++route) {
    const auto &sample = (route ? after : before)[repeats / 2];
    double fd_error = 0.;
    for (int j = 0; j <= k; ++j) {
      auto plus = sample.fit.fixed, minus = sample.fit.fixed;
      const double h = 1e-5 * std::max(1., std::abs(plus[j]));
      plus[j] += h;
      minus[j] -= h;
      const auto p =
          reference.evaluate_objective(plus, sample.fit.random_mode, false);
      const auto m =
          reference.evaluate_objective(minus, sample.fit.random_mode, false);
      const double fd =
          (p.laplace_objective_m - m.laplace_objective_m) / (2 * h);
      if (!p.converged_m || !m.converged_m || !p.logdet_ok_m ||
          !m.logdet_ok_m || !std::isfinite(fd))
        throw std::runtime_error("connected reference mode failed");
      fd_error = std::max(fd_error, std::abs(fd - sample.fit.gradient[j]));
    }
    if (fd_error > 2e-4)
      throw std::runtime_error(
          "connected fitted score disagrees with value differences");
    std::cout << std::setprecision(12) << kind << ',' << n << ',' << k + 1
              << ',';
    for (size_t j = 0; j < extras.size(); ++j) {
      if (j)
        std::cout << ';';
      std::cout << extras[j];
    }
    std::cout << ',' << (route ? "integrated" : "directional") << ','
              << sample.ms << ',' << sample.setup_ms << ','
              << sample.fit.iterations << ',' << sample.fit.gradient_norm << ','
              << sample.fit.objective << ',';
    for (size_t j = 0; j < sample.fit.fixed.size(); ++j) {
      if (j)
        std::cout << ';';
      std::cout << sample.fit.fixed[j];
    }
    std::cout << ',' << sample.trace_bytes << ',' << estimate << ',' << budget
              << ',' << (estimate <= budget) << ',' << repeats << ','
              << max_parameter_difference << ',' << max_objective_difference
              << ',' << fd_error << '\n';
  }
}
