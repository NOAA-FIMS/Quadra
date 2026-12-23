// Benchmark the existing selected-inverse recurrence with alternative storage.
#include "include/quadra/stats/laplace.hpp"
#include "native_allocation_counter.hpp"
#include "native_compact_selected_probe.hpp"
#include "nonlinear_models.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>
DECLARE_ADGRAPH();
struct StorageProbeModel : QuadraJuliaModel {
  using QuadraJuliaModel::QuadraJuliaModel;
  template <class C> void initialize(C &) {}
  template <class T, class C> T evaluate(const std::vector<T> &p, C &) const {
    return QuadraJuliaModel::evaluate(p);
  }
};
using Clock = std::chrono::steady_clock;
int main(int argc, char **argv) {
  const int n = argc > 1 ? std::stoi(argv[1]) : 200;
  const int repeats = argc > 2 ? std::stoi(argv[2]) : 11;
  if (n < 48 || repeats < 1)
    throw std::invalid_argument("n>=48 and positive repeats required");
  std::vector<double> data{1., double(n), 12., 1.};
  for (int i = 1; i <= n; ++i)
    data.push_back(2 + (5 * i) % 17);
  for (int lag : {3, 17, 43})
    data.push_back(lag);
  StorageProbeModel model(data);
  std::vector<double> fixed(13, 0.), random(n, 0.);
  fixed[0] = .1;
  fixed.back() = std::log(.7);
  quadra::ParameterPartition partition;
  for (int j = 0; j < 13; ++j)
    partition.fixed_indices_m.push_back(j);
  for (int i = 0; i < n; ++i)
    partition.random_indices_m.push_back(13 + i);
  quadra::laplace::ExactLaplaceGradientEngineOptions options;
  options.hdot_workers = 1;
  options.discover_active_directions = false;
  quadra::stats::ExactLaplaceEvaluator<StorageProbeModel> evaluator(
      model, fixed, random, partition, {}, options);
  const auto objective = evaluator.evaluate_objective(fixed, random);
  const auto H = objective.hessian_random_m;
  const Eigen::MatrixXd dense_inverse = Eigen::MatrixXd(H).inverse();
  Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> factor;
  factor.analyzePattern(H);
  std::vector<double> old_times, new_times;
  double maximum = 0.;
  std::uint64_t old_calls = 0, new_calls = 0, old_bytes = 0, new_bytes = 0;
  std::size_t entries = 0;
  for (int r = -2; r < repeats; ++r) {
    const double scale = 1. + .001 * std::sin(r + 2.);
    factor.factorize(H * scale);
    const Eigen::SparseMatrix<double> lower = factor.matrixL();
    const Eigen::VectorXd D = factor.vectorD();
    entries = lower.nonZeros();
    std::unique_ptr<quadra::laplace::TakahashiSelectedInverse> legacy;
    std::unique_ptr<CompactSelectedProbe> compact;
    double old_ms = 0., new_ms = 0.;
    auto old = [&] {
      allocation_probe::reset();
      allocation_probe::enabled = r == -2;
      const auto start = Clock::now();
      legacy = std::make_unique<quadra::laplace::TakahashiSelectedInverse>(
          lower, D, factor.permutationP());
      old_ms = std::chrono::duration<double, std::milli>(Clock::now() - start)
                   .count();
      allocation_probe::enabled = false;
      if (r == -2) {
        old_calls = allocation_probe::calls;
        old_bytes = allocation_probe::bytes;
      }
    };
    auto current = [&] {
      allocation_probe::reset();
      allocation_probe::enabled = r == -2;
      const auto start = Clock::now();
      compact = std::make_unique<CompactSelectedProbe>(lower, D,
                                                       factor.permutationP());
      new_ms = std::chrono::duration<double, std::milli>(Clock::now() - start)
                   .count();
      allocation_probe::enabled = false;
      if (r == -2) {
        new_calls = allocation_probe::calls;
        new_bytes = allocation_probe::bytes;
      }
    };
    if (r % 2) {
      old();
      current();
    } else {
      current();
      old();
    }
    for (int col = 0; col < n; ++col)
      for (int row = 0; row < n; ++row)
        if (legacy->contains(row, col)) {
          const double value = compact->value(row, col),
                       expected = legacy->value(row, col);
          maximum = std::max(maximum, std::abs(value - expected));
          if (std::abs(value - expected) > 1e-11 ||
              std::abs(value - dense_inverse(row, col) / scale) > 1e-10)
            throw std::runtime_error(
                "compact selected storage differs from inverse references");
        }
    if (r >= 0) {
      old_times.push_back(old_ms);
      new_times.push_back(new_ms);
    }
  }
  std::sort(old_times.begin(), old_times.end());
  std::sort(new_times.begin(), new_times.end());
  std::cout
      << "nrandom,fill_entries,hash_ms,compact_ms,hash_cpp_new_calls,compact_"
         "cpp_new_calls,hash_cpp_new_bytes,compact_cpp_new_bytes,compact_"
         "strategy_estimate_bytes,dense_budget_bytes,max_difference\n"
      << std::setprecision(10) << n << ',' << entries << ','
      << old_times[repeats / 2] << ',' << new_times[repeats / 2] << ','
      << old_calls << ',' << new_calls << ',' << old_bytes << ',' << new_bytes
      << ',' << 32U * entries + 32U * n + 256U << ','
      << std::size_t(n) * n * sizeof(double) << ',' << maximum << '\n';
}
