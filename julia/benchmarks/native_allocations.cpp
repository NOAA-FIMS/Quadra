// Native-only microbenchmarks. operator new counts exclude malloc/Eigen.
// The warmed retained trace additionally runs with Eigen allocation forbidden.
#define EIGEN_RUNTIME_NO_MALLOC
#ifdef NDEBUG
#error Build this allocation benchmark without NDEBUG so Eigen's guard remains active.
#endif
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <new>
#include <string>
#if defined(__APPLE__) || defined(__linux__)
#include <sys/resource.h>
#endif
#ifdef _WIN32
#include <malloc.h>
#endif
#include "core/laplace/sparse_huu_factorization.hpp"
#include "native_allocation_counter.hpp"
#include "native_trace_fixture.hpp"
DECLARE_ADGRAPH();
using Clock = std::chrono::steady_clock;
double median(std::vector<double> samples) {
  std::sort(samples.begin(), samples.end());
  return samples[samples.size() / 2];
}
std::size_t peak_rss_bytes() {
#if defined(__APPLE__) || defined(__linux__)
  rusage usage{};
  if (getrusage(RUSAGE_SELF, &usage) != 0)
    return 0;
#ifdef __APPLE__
  return static_cast<std::size_t>(usage.ru_maxrss);
#else
  return static_cast<std::size_t>(usage.ru_maxrss) * 1024U;
#endif
#else
  return 0; // unsupported platform; not a zero-memory measurement
#endif
}
int main(int argc, char **argv) {
  const std::string mode = argc > 1 ? argv[1] : "trace";
  const int n = argc > 2 ? std::stoi(argv[2]) : 1000;
  const int k = argc > 3 ? std::stoi(argv[3]) : 12;
  const int repeats = argc > 4 ? std::stoi(argv[4]) : 31;
  if (n < 2 || k < 1 || repeats < 1)
    throw std::invalid_argument("positive dimensions/repeats required");
  if (mode == "trace") {
    NativeTraceFixture fixture(n, k);
    quadra::laplace::ReverseHessianTraceWorkspace workspace;
    fixture.check(fixture.reuse(workspace));
    fixture.check(fixture.fresh());
    std::vector<double> fresh_times, reused_times;
    for (int i = 0; i < repeats; ++i) {
      fixture.update(.001 * (i + 1));
      auto fresh = [&] {
        const auto start = Clock::now();
        auto result = fixture.fresh();
        fresh_times.push_back(
            std::chrono::duration<double, std::milli>(Clock::now() - start)
                .count());
        fixture.check(result);
      };
      auto reuse = [&] {
        const auto start = Clock::now();
        const auto &result = fixture.reuse(workspace);
        reused_times.push_back(
            std::chrono::duration<double, std::milli>(Clock::now() - start)
                .count());
        fixture.check(result);
      };
      if (i % 2) {
        fresh();
        reuse();
      } else {
        reuse();
        fresh();
      }
    }
    fixture.update(.12345);
    allocation_probe::reset();
    allocation_probe::enabled = true;
    auto owned = fixture.fresh();
    allocation_probe::enabled = false;
    const auto fresh_calls = allocation_probe::calls,
               fresh_bytes = allocation_probe::bytes;
    fixture.check(owned);
    fixture.update(.23456);
    allocation_probe::reset();
    allocation_probe::enabled = true;
    Eigen::internal::set_is_malloc_allowed(false);
    const auto &borrowed = fixture.reuse(workspace);
    Eigen::internal::set_is_malloc_allowed(true);
    allocation_probe::enabled = false;
    fixture.check(borrowed);
    if (allocation_probe::calls != 0)
      throw std::runtime_error(
          "warmed trace still allocates through operator new");
    std::cout
        << "mode,nrandom,nfixed,fresh_ms,reused_ms,cpp_new_calls_fresh,cpp_new_"
           "bytes_fresh,cpp_new_calls_reused,cpp_new_bytes_reused,workspace_"
           "reserved_bytes,eigen_no_malloc_verified,process_peak_rss_bytes\n"
        << mode << ',' << n << ',' << k << ',' << std::setprecision(9)
        << median(fresh_times) << ',' << median(reused_times) << ','
        << fresh_calls << ',' << fresh_bytes << ',' << allocation_probe::calls
        << ',' << allocation_probe::bytes << ',' << workspace.reserved_bytes()
        << ",true," << peak_rss_bytes() << '\n';
  } else if (mode == "sensitivity") {
    const int lag = std::min(70, n - 1);
    std::vector<Eigen::Triplet<double>> entries;
    for (int i = 0; i < n; ++i) {
      entries.emplace_back(i, i, 4.);
      if (i >= lag) {
        entries.emplace_back(i, i - lag, -.3);
        entries.emplace_back(i - lag, i, -.3);
      }
    }
    Eigen::SparseMatrix<double> H(n, n);
    H.setFromTriplets(entries.begin(), entries.end());
    quadra::laplace::SparseHuuFactorization factor(H);
    Eigen::MatrixXd mixed(n, k);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < k; ++j)
        mixed(i, j) = std::sin(.17 * (i + 1) * (j + 1));
    std::vector<Eigen::VectorXd> retained(k, Eigen::VectorXd(n));
    quadra::laplace::SparseHuuSolveWorkspace workspace;
    auto reuse = [&] {
      for (int j = 0; j < k; ++j) {
        factor.solve_into(mixed.col(j), retained[j], workspace);
        retained[j] = -retained[j];
      }
    };
    auto check = [&](const auto &directions) {
      for (int j = 0; j < k; ++j)
        if ((H * directions[j] + mixed.col(j)).norm() >
            1e-10 * std::max(1., mixed.col(j).norm()))
          throw std::runtime_error(
              "mode direction has a nonzero solve residual");
    };
    reuse();
    check(retained);
    std::vector<double> fresh_times, reused_times;
    for (int r = 0; r < repeats; ++r) {
      mixed.array() += .0001 * std::cos(r + 1.);
      auto fresh = [&] {
        const auto start = Clock::now();
        std::vector<Eigen::VectorXd> directions(k);
        for (int j = 0; j < k; ++j)
          directions[j] = (-factor.solve(Eigen::VectorXd(mixed.col(j)))).eval();
        fresh_times.push_back(
            std::chrono::duration<double, std::milli>(Clock::now() - start)
                .count());
        check(directions);
      };
      auto timed_reuse = [&] {
        const auto start = Clock::now();
        reuse();
        reused_times.push_back(
            std::chrono::duration<double, std::milli>(Clock::now() - start)
                .count());
        check(retained);
      };
      if (r % 2) {
        fresh();
        timed_reuse();
      } else {
        timed_reuse();
        fresh();
      }
    }
    allocation_probe::reset();
    allocation_probe::enabled = true;
    Eigen::internal::set_is_malloc_allowed(false);
    reuse();
    Eigen::internal::set_is_malloc_allowed(true);
    allocation_probe::enabled = false;
    check(retained);
    if (allocation_probe::calls)
      throw std::runtime_error("reused sensitivity loop calls operator new");
    std::cout
        << "mode,nrandom,nfixed,fresh_ms,reused_ms,cpp_new_calls_reused,eigen_"
           "no_malloc_verified,direction_bytes,solve_workspace_bytes\n"
        << mode << ',' << n << ',' << k << ',' << std::setprecision(9)
        << median(fresh_times) << ',' << median(reused_times) << ','
        << allocation_probe::calls << ",true,"
        << std::size_t(n) * std::size_t(k) * sizeof(double) << ','
        << workspace.reserved_bytes() << '\n';
  } else if (mode == "sparse_old" || mode == "sparse_selected") {
    // A permuted collection of AR chains: sparse LDLT, nontridiagonal ordering.
    const int lag = std::min(70, n - 1);
    std::vector<Eigen::Triplet<double>> entries;
    for (int i = 0; i < n; ++i) {
      entries.emplace_back(i, i, 4.);
      if (i >= lag) {
        entries.emplace_back(i, i - lag, -.3);
        entries.emplace_back(i - lag, i, -.3);
      }
    }
    Eigen::SparseMatrix<double> H(n, n);
    H.setFromTriplets(entries.begin(), entries.end());
    quadra::laplace::SparseHuuFactorization factor(H);
    std::vector<Eigen::SparseMatrix<double>> derivatives(k);
    for (auto &derivative : derivatives) {
      derivative.resize(n, n);
      derivative.setIdentity();
    }
    std::vector<double> inverse_diagonal(n);
    for (int root = 0; root < lag; ++root) {
      const int count = (n - 1 - root) / lag + 1;
      std::vector<double> diagonal(count), inverse(count);
      diagonal[0] = 4.;
      for (int j = 1; j < count; ++j)
        diagonal[j] = 4. - .09 / diagonal[j - 1];
      inverse[count - 1] = 1. / diagonal[count - 1];
      for (int j = count - 2; j >= 0; --j)
        inverse[j] = 1. / diagonal[j] +
                     .09 / (diagonal[j] * diagonal[j]) * inverse[j + 1];
      for (int j = 0; j < count; ++j)
        inverse_diagonal[root + j * lag] = inverse[j];
    }
    std::vector<double> times;
    double checksum = 0.;
    std::uint64_t calls = 0, bytes = 0;
    for (int i = -1; i < repeats; ++i) {
      for (int direction = 0; direction < k; ++direction)
        for (int j = 0; j < n; ++j)
          derivatives[direction].coeffRef(j, j) =
              1. + .001 * std::sin(i + j + .17 * direction);
      const auto start = Clock::now();
      double total = 0.;
      if (mode == "sparse_selected") {
        auto inverse = factor.selected_inverse();
        for (int j = 0; j < k; ++j)
          total += inverse.trace_inverse_times(derivatives[j]);
      } else
        for (int j = 0; j < k; ++j)
          total += factor.trace_inverse_times(derivatives[j]);
      const double elapsed =
          std::chrono::duration<double, std::milli>(Clock::now() - start)
              .count();
      double expected = 0.;
      for (int direction = 0; direction < k; ++direction)
        for (int j = 0; j < n; ++j)
          expected += inverse_diagonal[j] * derivatives[direction].coeff(j, j);
      if (!std::isfinite(total) ||
          std::abs(total - expected) > 1e-9 * (1 + std::abs(total)))
        throw std::runtime_error(
            "sparse trace differs from independent chain inverse");
      checksum = total;
      if (i >= 0)
        times.push_back(elapsed);
    }
    // Separate allocation sample so instrumentation does not bias timings.
    allocation_probe::reset();
    allocation_probe::enabled = true;
    double measured = 0.;
    if (mode == "sparse_selected") {
      auto inverse = factor.selected_inverse();
      for (int j = 0; j < k; ++j)
        measured += inverse.trace_inverse_times(derivatives[j]);
    } else
      for (int j = 0; j < k; ++j)
        measured += factor.trace_inverse_times(derivatives[j]);
    allocation_probe::enabled = false;
    calls = allocation_probe::calls;
    bytes = allocation_probe::bytes;
    if (std::abs(checksum - measured) > 1e-9 * (1 + std::abs(checksum)))
      throw std::runtime_error("profiled trace changed value");
    std::cout << "mode,nrandom,nfixed,trace_ms,cpp_new_calls,cpp_new_bytes,"
                 "dense_inverse_column_payload_bytes,process_peak_rss_bytes\n"
              << mode << ',' << n << ',' << k << ',' << std::setprecision(9)
              << median(times) << ',' << calls << ',' << bytes << ','
              << (mode == "sparse_old" &&
                          !factor.has_tridiagonal_selected_inverse()
                      ? std::size_t(n) * n * sizeof(double)
                      : 0)
              << ',' << peak_rss_bytes() << '\n';
  } else
    throw std::invalid_argument(
        "mode must be trace, sparse_old, or sparse_selected");
}
