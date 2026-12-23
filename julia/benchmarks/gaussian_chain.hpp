#pragma once
#include "../examples/suite/model_utils.hpp"
// Data [n, lag, observations...]. Parameters [log_process_sd, log_obs_sd,
// u...]. lag=1 is tridiagonal; lag=2 is banded; a large lag gives a sparse
// pattern.
struct QuadraJuliaModel {
  std::vector<double> data;
  size_t n, lag;
  explicit QuadraJuliaModel(const std::vector<double> &d) : data(d) {
    example::require(d.size() >= 3 && d[0] >= 1 && d[1] >= 1 && d[1] <= d[0] &&
                         std::floor(d[0]) == d[0] && std::floor(d[1]) == d[1] &&
                         d[0] == d.size() - 2,
                     "invalid Gaussian chain data");
    n = static_cast<size_t>(d[0]);
    lag = static_cast<size_t>(d[1]);
  }
  template <class T> T evaluate(const std::vector<T> &p) const {
    example::require(p.size() == n + 2, "invalid Gaussian chain parameters");
    T result = T(0);
    for (size_t i = 0; i < n; ++i) {
      const T residual =
          i < lag ? p[2 + i] : p[2 + i] - T(0.6) * p[2 + i - lag];
      result += example::normal_nll(residual, i < lag ? T(0) : p[0]);
      result += example::normal_nll(T(data[2 + i]) - p[2 + i], p[1]);
    }
    return result;
  }
};
