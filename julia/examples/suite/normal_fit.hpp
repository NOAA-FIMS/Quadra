#pragma once
#include "model_utils.hpp"
// data = observation vector; parameters = [mean, log_sd].
struct QuadraJuliaModel {
  std::vector<double> y;
  explicit QuadraJuliaModel(const std::vector<double> &data) : y(data) {
    example::require(y.size() >= 2,
                     "normal_fit needs at least two observations");
  }
  template <class T> T evaluate(const std::vector<T> &p) const {
    example::require(p.size() == 2, "normal_fit expects two parameters");
    T nll = T(0.0);
    for (double yi : y)
      nll += example::normal_nll(T(yi) - p[0], p[1]);
    return nll;
  }
};
