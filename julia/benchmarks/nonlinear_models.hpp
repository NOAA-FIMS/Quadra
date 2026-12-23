#pragma once
#include "../examples/suite/model_utils.hpp"
// data=[family (0 Poisson, 1 binomial/20, 2 nonlinear abundance), n, k, lag, n
// observations..., optional extra lags...]. fixed=[k regression coefficients,
// log_random_sd], random=[n latent effects]. lag=0 independent; otherwise
// innovations u[i]-.4u[i-lag]. Extra lags share a total innovation coefficient
// .2. The unit lower-triangular innovation transform retains determinant one,
// so the prior stays normalized.
struct QuadraJuliaModel {
  int family, n, k, lag;
  std::vector<int> extra_lags;
  std::vector<double> y;
  explicit QuadraJuliaModel(const std::vector<double> &data) {
    example::require(data.size() >= 5, "missing nonlinear model data");
    for (int i = 0; i < 4; ++i)
      example::require(data[i] == std::floor(data[i]), "noninteger dimensions");
    family = static_cast<int>(data[0]);
    n = static_cast<int>(data[1]);
    k = static_cast<int>(data[2]);
    lag = static_cast<int>(data[3]);
    example::require(family >= 0 && family <= 2 && n > k && k > 0 && lag >= 0 &&
                         lag < n && data.size() >= static_cast<size_t>(n + 4),
                     "invalid nonlinear model layout");
    y.assign(data.begin() + 4, data.begin() + 4 + n);
    for (size_t j = static_cast<size_t>(n + 4); j < data.size(); ++j) {
      example::require(data[j] == std::floor(data[j]) && data[j] > 0 &&
                           data[j] < n,
                       "invalid extra innovation lag");
      extra_lags.push_back(static_cast<int>(data[j]));
    }
    for (double value : y) {
      example::require(value >= 0, "negative observation");
      if (family != 2)
        example::require(value == std::floor(value), "noninteger count");
      if (family == 1)
        example::require(value <= 20, "binomial count exceeds trials");
    }
  }
  template <class T> T evaluate(const std::vector<T> &p) const {
    example::require(p.size() == static_cast<size_t>(k + 1 + n),
                     "incorrect nonlinear parameter count");
    T result = T(0);
    for (int i = 0; i < n; ++i) {
      const T u = p[k + 1 + i];
      T innovation = lag && i >= lag ? u - T(0.4) * p[k + 1 + i - lag] : u;
      for (int extra : extra_lags)
        if (i >= extra)
          innovation -=
              T(.2 / double(extra_lags.size())) * p[k + 1 + i - extra];
      result += example::normal_nll(innovation, p[k]);
      T eta = p[0] + u;
      for (int j = 1; j < k; ++j)
        eta += p[j] * T(std::sin(0.17 * (i + 1) * j) / std::sqrt(double(k)));
      if (family == 0)
        result += exp(eta) - T(y[i]) * eta + T(std::lgamma(y[i] + 1));
      else if (family == 1)
        result +=
            T(20) * example::softplus(eta) - T(y[i]) * eta -
            T(std::lgamma(21) - std::lgamma(y[i] + 1) - std::lgamma(21 - y[i]));
      else
        result += example::normal_nll(T(y[i]) - exp(eta), T(std::log(0.2)));
    }
    return result;
  }
};
