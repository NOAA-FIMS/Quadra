#pragma once
#include "model_utils.hpp"
// data = [x..., counts...]; parameters = [intercept, slope].
struct QuadraJuliaModel {
  std::vector<double> data;
  explicit QuadraJuliaModel(const std::vector<double> &d) : data(d) {
    example::require(d.size() >= 4 && d.size() % 2 == 0,
                     "invalid Poisson data layout");
    for (size_t i = d.size() / 2; i < d.size(); ++i)
      example::require(d[i] >= 0 && std::floor(d[i]) == d[i],
                       "Poisson counts must be nonnegative integers");
  }
  template <class T> T evaluate(const std::vector<T> &p) const {
    example::require(p.size() == 2,
                     "poisson_regression expects two parameters");
    const size_t n = data.size() / 2;
    T nll = T(0.0);
    for (size_t i = 0; i < n; ++i) {
      const T eta = p[0] + p[1] * T(data[i]);
      nll += exp(eta) - T(data[n + i]) * eta + T(std::lgamma(data[n + i] + 1));
    }
    return nll;
  }
};
