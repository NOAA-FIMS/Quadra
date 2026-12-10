#pragma once
#include <cmath>
#include <stdexcept>
#include <vector>

namespace example {
constexpr double log_two_pi = 1.83787706640934548356;
inline void require(bool condition, const char *message) {
  if (!condition)
    throw std::invalid_argument(message);
}
template <class T> T normal_nll(const T &residual, const T &log_sd) {
  const T z = residual / exp(log_sd);
  return T(0.5) * z * z + log_sd + T(0.5 * log_two_pi);
}
// Avoid overflow in log(1+exp(x)); branch on the current primal value.
template <class T> T softplus(const T &x) {
  if (quadra::value_of(x) > 0.0)
    return x + log(T(1.0) + exp(-x));
  return log(T(1.0) + exp(x));
}
} // namespace example
