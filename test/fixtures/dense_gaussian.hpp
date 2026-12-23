#pragma once
#include "../../julia/examples/suite/model_utils.hpp"
struct QuadraJuliaModel {
  std::vector<double> y;
  explicit QuadraJuliaModel(const std::vector<double> &d) : y(d) {}
  template <class T> T evaluate(const std::vector<T> &p) const {
    example::require(p.size() == y.size() + 2,
                     "invalid dense Gaussian parameters");
    const T tau = exp(p[0]);
    T total = T(0), result = T(0);
    for (size_t i = 0; i < y.size(); ++i) {
      total += p[2 + i];
      result += T(0.5) * p[2 + i] * p[2 + i] + T(0.5 * example::log_two_pi);
      result += example::normal_nll(T(y[i]) - p[2 + i], p[1]);
    }
    return result + T(0.5) * tau * total * total -
           T(0.5) * log(T(1) + T(y.size()) * tau);
  }
};
