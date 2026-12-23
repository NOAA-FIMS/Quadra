// Native setup and changing-point marginal-gradient allocation/phase profile.
// Counts C++ operator new requests; direct malloc and Eigen are excluded.
#include "include/quadra/stats/laplace.hpp"
#include "native_allocation_counter.hpp"
#include "nonlinear_models.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <sstream>
DECLARE_ADGRAPH();
struct ProfileModel : QuadraJuliaModel {
  using QuadraJuliaModel::QuadraJuliaModel;
  template <class C> void initialize(C &) {}
  template <class T, class C> T evaluate(const std::vector<T> &p, C &) const {
    return QuadraJuliaModel::evaluate(p);
  }
};
using Clock = std::chrono::steady_clock;
int main(int argc, char **argv) {
  const int n = argc > 1 ? std::stoi(argv[1]) : 200;
  const int k = argc > 2 ? std::stoi(argv[2]) : 12;
  const int lag = argc > 3 ? std::stoi(argv[3]) : 0;
  const int repeats = argc > 4 ? std::stoi(argv[4]) : 11;
  if (n <= k || k < 1 || lag < 0 || lag >= n || repeats < 1)
    throw std::invalid_argument("invalid dimensions/repeats");
  std::vector<double> data{1., double(n), double(k), double(lag)};
  for (int i = 1; i <= n; ++i)
    data.push_back(2 + (5 * i) % 17);
  std::string extra_lags = argc > 5 ? argv[5] : "";
  if (!extra_lags.empty()) {
    std::istringstream input(extra_lags);
    std::string lag;
    while (std::getline(input, lag, ','))
      data.push_back(std::stod(lag));
    std::replace(extra_lags.begin(), extra_lags.end(), ',', ';');
  }
  ProfileModel model(data);
  std::vector<double> fixed(k + 1, .03), random(n, 0.);
  fixed[0] = .1;
  fixed[k] = std::log(.7);
  quadra::ParameterPartition partition;
  for (int j = 0; j <= k; ++j)
    partition.fixed_indices_m.push_back(j);
  for (int i = 0; i < n; ++i)
    partition.random_indices_m.push_back(k + 1 + i);
  quadra::laplace::ExactLaplaceGradientEngineOptions options;
  options.hdot_workers = 1;
  using Evaluator = quadra::stats::ExactLaplaceEvaluator<ProfileModel>;
  allocation_probe::reset();
  allocation_probe::enabled = true;
  const auto setup_start = Clock::now();
  auto evaluator =
      std::make_unique<Evaluator>(model, fixed, random, partition,
                                  quadra::LaplaceObjectiveOptions{}, options);
  const double setup_ms =
      std::chrono::duration<double, std::milli>(Clock::now() - setup_start)
          .count();
  allocation_probe::enabled = false;
  const auto setup_calls = allocation_probe::calls,
             setup_bytes = allocation_probe::bytes;
  if (!evaluator->evaluate(fixed).success)
    throw std::runtime_error("warm-up failed");
  struct Sample {
    double ms, sensitivity, hdot, trace;
    std::uint64_t calls, bytes;
  };
  std::vector<Sample> samples;
  for (int r = 0; r < repeats; ++r) {
    fixed[0] = .1 + .002 * std::sin(r + 1.);
    allocation_probe::reset();
    allocation_probe::enabled = true;
    const auto started = Clock::now();
    auto result = evaluator->evaluate(fixed);
    const double ms =
        std::chrono::duration<double, std::milli>(Clock::now() - started)
            .count();
    allocation_probe::enabled = false;
    if (!result.success)
      throw std::runtime_error("gradient evaluation failed");
    samples.push_back({ms, result.timings.mode_sensitivity_ms,
                       result.timings.hdot_ms, result.timings.trace_ms,
                       allocation_probe::calls, allocation_probe::bytes});
  }
  std::sort(samples.begin(), samples.end(),
            [](const auto &a, const auto &b) { return a.ms < b.ms; });
  const auto &s = samples[samples.size() / 2];
  std::cout << "nrandom,nfixed,lag,extra_lags,setup_ms,setup_cpp_new_calls,"
               "setup_cpp_new_bytes,evaluate_ms,sensitivity_ms,hdot_ms,trace_"
               "ms,evaluate_cpp_new_calls,evaluate_cpp_new_bytes\n"
            << std::setprecision(9) << n << ',' << k + 1 << ',' << lag << ','
            << extra_lags << ',' << setup_ms << ',' << setup_calls << ','
            << setup_bytes << ',' << s.ms << ',' << s.sensitivity << ','
            << s.hdot << ',' << s.trace << ',' << s.calls << ',' << s.bytes
            << '\n';
}
