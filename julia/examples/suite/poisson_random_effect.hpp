#pragma once
#include "model_utils.hpp"
// data=counts; parameters=[log_rate, log_random_sd, shared_random_intercept].
struct QuadraJuliaModel {
  std::vector<double> y;
  explicit QuadraJuliaModel(const std::vector<double> &data) : y(data) {
    example::require(!y.empty(), "counts must not be empty");
    for (double yi : y)
      example::require(yi >= 0 && std::floor(yi) == yi,
                       "counts must be nonnegative integers");
  }
  template <class T> T evaluate(const std::vector<T> &p) const {
    example::require(p.size() == 3,
                     "poisson_random_effect expects three parameters");
    const T eta = p[0] + p[2];
    T nll = example::normal_nll(p[2], p[1]);
    for (double yi : y)
      nll += exp(eta) - T(yi) * eta + T(std::lgamma(yi + 1));
    return nll;
  }
};
