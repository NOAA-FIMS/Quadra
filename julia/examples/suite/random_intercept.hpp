#pragma once
#include "model_utils.hpp"
// Balanced groups: data=[number_of_groups, y in group order...].
// parameters=[mu, log_observation_sd, log_random_sd, u...].
struct QuadraJuliaModel {
  std::vector<double> data;
  size_t groups, per_group;
  explicit QuadraJuliaModel(const std::vector<double> &d) : data(d) {
    example::require(d.size() >= 3 && d[0] >= 1 && std::floor(d[0]) == d[0] &&
                         d[0] <= d.size() - 1,
                     "invalid group count");
    groups = static_cast<size_t>(d[0]);
    example::require((d.size() - 1) % groups == 0, "groups must be balanced");
    per_group = (d.size() - 1) / groups;
  }
  template <class T> T evaluate(const std::vector<T> &p) const {
    example::require(p.size() == 3 + groups,
                     "incorrect random_intercept parameter count");
    T nll = T(0.0);
    for (size_t g = 0; g < groups; ++g) {
      nll += example::normal_nll(p[3 + g], p[2]);
      for (size_t j = 0; j < per_group; ++j)
        nll += example::normal_nll(
            T(data[1 + g * per_group + j]) - p[0] - p[3 + g], p[1]);
    }
    return nll;
  }
};
