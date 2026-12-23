// Compare existing native gradient paths at the same solved mode. No new
// solver.
#include "core/laplace/sparse_exact_laplace_iteration_workspace.hpp"
#include "include/quadra/stats/laplace.hpp"
#include "native_allocation_counter.hpp"
#include "nonlinear_models.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <sstream>
DECLARE_ADGRAPH();
struct AuditModel : QuadraJuliaModel {
  using QuadraJuliaModel::QuadraJuliaModel;
  template <class C> void initialize(C &) {}
  template <class T, class C> T evaluate(const std::vector<T> &p, C &) const {
    return QuadraJuliaModel::evaluate(p);
  }
};
struct AuditObjective {
  AuditModel *model;
  template <class T> T operator()(const std::vector<T> &p) const {
    return model->QuadraJuliaModel::evaluate(p);
  }
};
using Clock = std::chrono::steady_clock;
struct Sample {
  double ms;
  std::uint64_t calls, bytes;
};
template <class F> auto measure(F &&fn) {
  allocation_probe::reset();
  allocation_probe::enabled = true;
  const auto start = Clock::now();
  auto result = fn();
  const double ms =
      std::chrono::duration<double, std::milli>(Clock::now() - start).count();
  allocation_probe::enabled = false;
  return std::make_pair(std::move(result), Sample{ms, allocation_probe::calls,
                                                  allocation_probe::bytes});
}
Sample median(std::vector<Sample> values) {
  std::sort(values.begin(), values.end(),
            [](const auto &a, const auto &b) { return a.ms < b.ms; });
  return values[values.size() / 2];
}
int main(int argc, char **argv) {
  const int n = argc > 1 ? std::stoi(argv[1]) : 200;
  const int k = argc > 2 ? std::stoi(argv[2]) : 12;
  const int lag = argc > 3 ? std::stoi(argv[3]) : n - 10;
  const int repeats = argc > 4 ? std::stoi(argv[4]) : 31;
  if (n <= k || k < 1 || lag < 0 || lag >= n || repeats < 2)
    throw std::invalid_argument("invalid dimensions/repeats");
  std::vector<double> data{1., double(n), double(k), double(lag)};
  for (int i = 1; i <= n; ++i)
    data.push_back(2 + (5 * i) % 17);
  std::string extras = argc > 5 ? argv[5] : "";
  if (!extras.empty()) {
    std::istringstream input(extras);
    std::string token;
    while (std::getline(input, token, ','))
      data.push_back(std::stod(token));
    std::replace(extras.begin(), extras.end(), ',', ';');
  }
  const bool streamed = argc > 6 && std::string(argv[6]) == "streamed";
  AuditModel model(data);
  std::vector<double> initial(k + 1, .03), random(n, 0.);
  initial[0] = .1;
  initial[k] = std::log(.7);
  quadra::ParameterPartition partition;
  for (int j = 0; j <= k; ++j)
    partition.fixed_indices_m.push_back(j);
  for (int i = 0; i < n; ++i)
    partition.random_indices_m.push_back(k + 1 + i);
  quadra::laplace::ExactLaplaceGradientEngineOptions options;
  options.hdot_workers = 1;
  options.discover_active_directions = false;
  quadra::LaplaceObjectiveOptions objective_options;
  objective_options.newton_m.gradient_tolerance_m = 1e-11;
  quadra::stats::ExactLaplaceEvaluator<AuditModel> evaluator(
      model, initial, random, partition, objective_options, options);
  const auto discovery = evaluator.evaluate_objective(initial, random);
  quadra::laplace::RandomHessianPattern pattern;
  for (int col = 0; col < discovery.hessian_random_m.outerSize(); ++col)
    for (Eigen::SparseMatrix<double>::InnerIterator e(
             discovery.hessian_random_m, col);
         e; ++e)
      if (e.row() >= e.col())
        pattern.emplace_back(e.row(), e.col());
  std::vector<int> active(k + 1);
  std::iota(active.begin(), active.end(), 0);
  AuditObjective combined{&model};
  quadra::laplace::PersistentStreamingHdotProviderPool<AuditObjective> pool(
      combined, k + 1, n, pattern, active);
  std::vector<Sample> current_samples, existing_samples;
  double max_difference = 0., max_fd_error = 0.;
  std::size_t streamed_columns = 0;
  for (int r = -1; r < repeats; ++r) {
    auto fixed = initial;
    for (int j = 0; j <= k; ++j)
      fixed[j] += .002 * std::sin((r + 2.) * (j + 1.));
    const auto objective = evaluator.evaluate_objective(fixed, random);
    if (!objective.converged_m || !objective.logdet_ok_m)
      throw std::runtime_error("mode failed");
    const Eigen::VectorXd theta =
        Eigen::Map<const Eigen::VectorXd>(fixed.data(), k + 1);
    const Eigen::VectorXd mode =
        Eigen::Map<const Eigen::VectorXd>(objective.u_hat_m.data(), n);
    const Eigen::VectorXd envelope = Eigen::Map<const Eigen::VectorXd>(
        objective.gradient_fixed_joint_m.data(), k + 1);
    auto cross = [&objective](int j) -> Eigen::VectorXd {
      return objective.mixed_hessian_m.col(j);
    };
    Eigen::VectorXd current, existing;
    Sample a{}, b{};
    auto run_current = [&] {
      auto sample =
          measure([&] { return evaluator.evaluate_from_objective(objective); });
      if (!sample.first.success)
        throw std::runtime_error("current gradient failed");
      current = Eigen::Map<const Eigen::VectorXd>(sample.first.gradient.data(),
                                                  k + 1);
      a = sample.second;
    };
    auto run_existing = [&] {
      auto sample = measure([&]() -> Eigen::VectorXd {
        if (streamed) {
          quadra::laplace::SparseHuuFactorization factor(
              objective.hessian_random_m);
          Eigen::VectorXd rhs = Eigen::VectorXd::Zero(n), column(n);
          quadra::laplace::SparseHuuSolveWorkspace scratch;
          int cached = -1;
          std::size_t solves = 0;
          pool.ensure_workers(1);
          const auto &contraction =
              pool.provider(0).compute_trace_contraction_reused(
                  theta, mode, [&](int row, int col) {
                    if (col != cached) {
                      rhs[col] = 1.;
                      factor.solve_into(rhs, column, scratch);
                      rhs[col] = 0.;
                      cached = col;
                      ++solves;
                    }
                    return column[row];
                  });
          streamed_columns = solves;
          return envelope +
                 quadra::laplace::logdet_gradient_from_trace_contraction(
                     contraction.input_gradient, k + 1, factor, active, cross);
        }
        quadra::laplace::SparseExactLaplaceIterationWorkspace<AuditObjective,
                                                              decltype(cross)>
            workspace(combined, cross, k + 1, n, pattern, active, theta, mode,
                      objective.hessian_random_m, {}, &pool);
        return workspace.gradient(envelope);
      });
      existing = std::move(sample.first);
      b = sample.second;
    };
    if (r % 2) {
      run_current();
      run_existing();
    } else {
      run_existing();
      run_current();
    }
    const double difference = (current - existing).lpNorm<Eigen::Infinity>();
    max_difference = std::max(max_difference, difference);
    if (!current.allFinite() || !existing.allFinite() || difference > 1e-7)
      throw std::runtime_error("native gradient paths disagree");
    if (r == 0 || r == repeats - 1)
      for (int j = 0; j <= k; ++j) {
        auto plus = fixed, minus = fixed;
        const double step = 1e-5 * std::max(1., std::abs(fixed[j]));
        plus[j] += step;
        minus[j] -= step;
        const auto p =
            evaluator.evaluate_objective(plus, objective.u_hat_m, false);
        const auto m =
            evaluator.evaluate_objective(minus, objective.u_hat_m, false);
        if (!p.converged_m || !m.converged_m || !p.logdet_ok_m ||
            !m.logdet_ok_m)
          throw std::runtime_error("finite-difference mode failed");
        const double fd =
            (p.laplace_objective_m - m.laplace_objective_m) / (2. * step);
        max_fd_error = std::max(max_fd_error, std::abs(fd - existing[j]));
        if (std::abs(fd - existing[j]) > 2e-4)
          throw std::runtime_error("gradient differs from independently "
                                   "differenced marginal values");
      }
    if (r >= 0) {
      current_samples.push_back(a);
      existing_samples.push_back(b);
    }
  }
  const auto a = median(current_samples), b = median(existing_samples);
  std::cout
      << "nrandom,nfixed,lag,current_ms,existing_workspace_ms,current_cpp_new_"
         "calls,existing_cpp_new_calls,current_cpp_new_bytes,existing_cpp_new_"
         "bytes,max_gradient_difference,max_fd_error,pool_tape_builds,extra_"
         "lags,candidate,streamed_columns,streamed_payload_bytes\n"
      << std::setprecision(10) << n << ',' << k + 1 << ',' << lag << ',' << a.ms
      << ',' << b.ms << ',' << a.calls << ',' << b.calls << ',' << a.bytes
      << ',' << b.bytes << ',' << max_difference << ',' << max_fd_error << ','
      << pool.tape_build_count() << ',' << extras << ','
      << (streamed ? "streamed" : "selected") << ',' << streamed_columns << ','
      << (streamed ? 3U * std::size_t(n) * sizeof(double) : 0U) << '\n';
}
