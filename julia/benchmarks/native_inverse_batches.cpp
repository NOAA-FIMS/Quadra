// Probe existing vector and matrix solve APIs with bounded inverse-column RHS.
#include "include/quadra/stats/laplace.hpp"
#include "nonlinear_models.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>
DECLARE_ADGRAPH();
struct BatchProbeModel : QuadraJuliaModel {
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
  BatchProbeModel model(data);
  std::vector<double> fixed(13, 0.), random(n, 0.);
  fixed[0] = .1;
  fixed.back() = std::log(.7);
  quadra::ParameterPartition partition;
  for (int j = 0; j < 13; ++j)
    partition.fixed_indices_m.push_back(j);
  for (int i = 0; i < n; ++i)
    partition.random_indices_m.push_back(13 + i);
  quadra::laplace::ExactLaplaceGradientEngineOptions engine;
  engine.hdot_workers = 1;
  engine.discover_active_directions = false;
  quadra::stats::ExactLaplaceEvaluator<BatchProbeModel> evaluator(
      model, fixed, random, partition, {}, engine);
  const auto objective = evaluator.evaluate_objective(fixed, random);
  const auto &H = objective.hessian_random_m;
  quadra::laplace::SparseHuuFactorization factor(H);
  std::vector<double> reference;
  quadra::laplace::SparseInverseColumnAccessor inverse(factor);
  double reference_checksum = 0.;
  for (int col = 0; col < n; ++col)
    for (Eigen::SparseMatrix<double>::InnerIterator entry(H, col); entry;
         ++entry)
      if (entry.row() >= col) {
        const double x = inverse.value(entry.row(), col);
        reference.push_back(x);
        reference_checksum += x;
      }
  std::cout
      << "nrandom,batch_columns,milliseconds,inverse_buffer_payload_bytes,"
         "selected_estimate_bytes,dense_budget_bytes,checksum_difference\n";
  std::vector<int> widths{0, 1, 2, 4, 8, 16};
  if (argc > 3 && std::string(argv[3]) == "reverse")
    std::reverse(widths.begin(), widths.end());
  for (int width : widths) {
    Eigen::MatrixXd rhs = Eigen::MatrixXd::Zero(width ? n : 0, width);
    auto run = [&](bool validate) {
      double checksum = 0.;
      std::size_t index = 0;
      if (width == 0) {
        quadra::laplace::SparseInverseColumnAccessor streamed(factor);
        for (int col = 0; col < n; ++col)
          for (Eigen::SparseMatrix<double>::InnerIterator e(H, col); e; ++e)
            if (e.row() >= col) {
              const double value = streamed.value(e.row(), col);
              checksum += value;
              if (validate && std::abs(value - reference[index++]) > 1e-11)
                throw std::runtime_error("single-column reference changed");
            }
      } else
        for (int base = 0; base < n; base += width) {
          if (base)
            for (int j = 0; j < width && base - width + j < n; ++j)
              rhs(base - width + j, j) = 0.;
          for (int j = 0; j < width && base + j < n; ++j)
            rhs(base + j, j) = 1.;
          const Eigen::MatrixXd solved = factor.solve(rhs);
          if (validate && (H * solved - rhs).norm() > 1e-9)
            throw std::runtime_error(
                "bounded matrix solve residual is too large");
          for (int j = 0; j < width && base + j < n; ++j)
            for (Eigen::SparseMatrix<double>::InnerIterator e(H, base + j); e;
                 ++e)
              if (e.row() >= base + j) {
                const double value = solved(e.row(), j);
                checksum += value;
                if (validate && std::abs(value - reference[index++]) > 1e-11)
                  throw std::runtime_error(
                      "batched inverse entry differs from vector solve");
              }
        }
      if (width)
        rhs.setZero();
      return checksum;
    };
    (void)run(true);
    std::vector<double> samples;
    double difference = 0.;
    for (int r = 0; r < repeats; ++r) {
      const auto start = Clock::now();
      const double checksum = run(false);
      samples.push_back(
          std::chrono::duration<double, std::milli>(Clock::now() - start)
              .count());
      difference =
          std::max(difference, std::abs(checksum - reference_checksum));
    }
    if (difference > 1e-10 * std::max(1., std::abs(reference_checksum)))
      throw std::runtime_error("timed inverse checksum changed");
    std::sort(samples.begin(), samples.end());
    // Matrix solve owns its returned result; Eigen may allocate other scratch.
    const std::size_t payload =
        std::size_t(n) * sizeof(double) * (width ? 2U * width : 3U);
    std::cout << std::setprecision(10) << n << ',' << width << ','
              << samples[samples.size() / 2] << ',' << payload << ','
              << factor.selected_inverse_estimated_bytes() << ','
              << std::size_t(n) * std::size_t(n) * sizeof(double) << ','
              << difference << '\n';
  }
}
