#pragma once
#include "model_utils.hpp"
// data = [x..., y...]; parameters = [intercept, slope, log_sd].
struct QuadraJuliaModel {
  std::vector<double> data;
  explicit QuadraJuliaModel(const std::vector<double> &d) : data(d) {
    example::require(d.size() >= 6 && d.size() % 2 == 0,
                     "linear_regression needs equally sized x and y vectors");
  }
  template <class T> T evaluate(const std::vector<T> &p) const {
    example::require(p.size() == 3,
                     "linear_regression expects three parameters");
    const size_t n = data.size() / 2;
    T nll = T(0.0);
    for (size_t i = 0; i < n; ++i)
      nll +=
          example::normal_nll(T(data[n + i]) - p[0] - p[1] * T(data[i]), p[2]);
    return nll;
  }
};
