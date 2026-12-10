#pragma once
#include "model_utils.hpp"
// data = [x..., successes..., trials...]; parameters = [intercept, slope].
struct QuadraJuliaModel {
  std::vector<double> data;
  explicit QuadraJuliaModel(const std::vector<double> &d) : data(d) {
    example::require(d.size() >= 6 && d.size() % 3 == 0,
                     "invalid binomial data layout");
    const size_t n = d.size() / 3;
    for (size_t i = 0; i < n; ++i)
      example::require(d[n + i] >= 0 && d[2 * n + i] >= d[n + i] &&
                           std::floor(d[n + i]) == d[n + i] &&
                           std::floor(d[2 * n + i]) == d[2 * n + i],
                       "invalid binomial successes or trials");
  }
  template <class T> T evaluate(const std::vector<T> &p) const {
    example::require(p.size() == 2,
                     "logistic_regression expects two parameters");
    const size_t n = data.size() / 3;
    T nll = T(0.0);
    for (size_t i = 0; i < n; ++i) {
      const T eta = p[0] + p[1] * T(data[i]);
      const double y = data[n + i], trials = data[2 * n + i];
      nll += T(trials) * example::softplus(eta) - T(y) * eta -
             T(std::lgamma(trials + 1) - std::lgamma(y + 1) -
               std::lgamma(trials - y + 1));
    }
    return nll;
  }
};
