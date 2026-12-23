// Paired numeric factorization benchmark; same matrices with fresh vs reused
// symbolic analysis. Compile/run instructions are in README.md.
#include "core/laplace/sparse_huu_factorization.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <vector>

using Clock = std::chrono::steady_clock;
using quadra::laplace::SparseHuuFactorization;
int main() {
  std::cout << "lag,nrandom,fresh_ms,reused_ms,speedup,symbolic_analyses,"
               "numeric_factorizations\n";
  for (int lag : {1, 70}) {
    const int n = 1000, repeats = 51;
    std::vector<Eigen::Triplet<double>> entries;
    for (int i = 0; i < n; ++i) {
      entries.emplace_back(i, i, 4.);
      if (i > 0) {
        entries.emplace_back(i, i - 1, -0.2);
        entries.emplace_back(i - 1, i, -0.2);
      }
      if (lag > 1 && i >= lag) {
        entries.emplace_back(i, i - lag, -0.2);
        entries.emplace_back(i - lag, i, -0.2);
      }
    }
    Eigen::SparseMatrix<double> matrix(n, n);
    matrix.setFromTriplets(entries.begin(), entries.end());
    SparseHuuFactorization reused(matrix);
    std::vector<double> fresh_times, reused_times;
    double fresh_logdet = 0., reused_logdet = 0.;
    auto fresh_call = [&] {
      const auto start = Clock::now();
      SparseHuuFactorization fresh(matrix);
      fresh_times.push_back(
          std::chrono::duration<double, std::milli>(Clock::now() - start)
              .count());
      fresh_logdet = fresh.logdet();
    };
    auto reused_call = [&] {
      const auto start = Clock::now();
      reused.refactorize(matrix);
      reused_times.push_back(
          std::chrono::duration<double, std::milli>(Clock::now() - start)
              .count());
      reused_logdet = reused.logdet();
    };
    for (int k = 0; k < repeats; ++k) {
      // Refresh numeric entries while preserving structure.
      for (int i = 0; i < n; ++i)
        matrix.coeffRef(i, i) = 4. + 0.01 * std::sin(k + i);
      // Alternate timing order; reference check is outside measured regions.
      if (k % 2) {
        reused_call();
        fresh_call();
      } else {
        fresh_call();
        reused_call();
      }
      if (std::abs(fresh_logdet - reused_logdet) > 1e-9)
        throw std::runtime_error("fresh/reused factor mismatch");
    }
    std::sort(fresh_times.begin(), fresh_times.end());
    std::sort(reused_times.begin(), reused_times.end());
    std::cout << lag << ',' << n << ',' << std::setprecision(9)
              << fresh_times[repeats / 2] << ',' << reused_times[repeats / 2]
              << ',' << fresh_times[repeats / 2] / reused_times[repeats / 2]
              << ',' << reused.symbolic_analysis_count() << ','
              << reused.numeric_factorization_count() << '\n';
  }
}
