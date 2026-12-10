#pragma once
#include <cmath>
#include <stdexcept>
#include <vector>

// Parameters: population mean and log standard deviation.
struct QuadraJuliaModel {
  template <class T> T evaluate(const std::vector<T> &p) const {
    if (p.size() != 2)
      throw std::invalid_argument("normal model expects two parameters");
    const T sigma = exp(p[1]);
    T nll = T(0.0);
    for (double y : {1.2, 0.8, 1.5, 1.1, 0.9}) {
      const T residual = (T(y) - p[0]) / sigma;
      nll += T(0.5) * residual * residual + p[1];
    }
    return nll;
  }
};
