#pragma once
#include <cmath>
#include <vector>
struct QuadraJuliaModel {
  template <class T> T evaluate(const std::vector<T> &p) const {
    const T weight = p[0] * p[0] * p[0] * p[0];
    T result = T(0.5) * (p[0] - T(1)) * (p[0] - T(1));
    result += T(0.5) * (p[1] * p[1] + p[2] * p[2]);
    if (quadra::value_of(p[0]) > 0)
      result += T(0.5) * weight * (p[1] - p[2]) * (p[1] - p[2]);
    else
      result += T(0.5) * weight * p[1] * p[1];
    return result;
  }
};
