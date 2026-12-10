#pragma once
#include "model_utils.hpp"
// data=observations; parameters=[drift, log_process_sd, log_observation_sd,
// states...]. Initial state ~ N(0,1); subsequent states follow a drifting
// Gaussian random walk.
struct QuadraJuliaModel {
  std::vector<double> y;
  explicit QuadraJuliaModel(const std::vector<double> &data) : y(data) {
    example::require(y.size() >= 2,
                     "local_level needs at least two observations");
  }
  template <class T> T evaluate(const std::vector<T> &p) const {
    example::require(p.size() == 3 + y.size(),
                     "incorrect local_level parameter count");
    T nll = example::normal_nll(p[3], T(0.0));
    for (size_t i = 0; i < y.size(); ++i) {
      if (i > 0)
        nll += example::normal_nll(p[3 + i] - p[2 + i] - p[0], p[1]);
      nll += example::normal_nll(T(y[i]) - p[3 + i], p[2]);
    }
    return nll;
  }
};
