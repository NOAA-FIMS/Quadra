#pragma once
#include "model_utils.hpp"
// Data: [n_cohorts, n_ages, observation_log_sd, positive abundance by
// cohort...]. Parameters: [log_Z, log_mean_recruitment, log_recruitment_sd,
// epsilon...]. R_c = mean_recruitment * exp(epsilon_c - recruitment_sd^2/2).
struct QuadraJuliaModel {
  std::vector<double> data;
  size_t cohorts, ages;
  explicit QuadraJuliaModel(const std::vector<double> &d) : data(d) {
    example::require(
        d.size() >= 7 && d[0] >= 2 && d[1] >= 2 && std::floor(d[0]) == d[0] &&
            std::floor(d[1]) == d[1] && d[0] <= d.size() && d[1] <= d.size(),
        "recruitment_deviations needs at least two cohorts and ages");
    cohorts = static_cast<size_t>(d[0]);
    ages = static_cast<size_t>(d[1]);
    example::require(d.size() == 3 + cohorts * ages && d[2] > 0,
                     "invalid recruitment_deviations data layout or SD");
    for (size_t i = 3; i < d.size(); ++i)
      example::require(d[i] > 0, "observed abundance must be positive");
  }
  template <class T> T evaluate(const std::vector<T> &p) const {
    example::require(p.size() == 3 + cohorts,
                     "incorrect recruitment parameter count");
    const T Z = exp(p[0]);
    const T recruitment_sd = exp(p[2]);
    const T log_mean = p[1] - T(0.5) * recruitment_sd * recruitment_sd;
    const T observation_log_sd = T(std::log(data[2]));
    T nll = T(0.0);
    for (size_t c = 0; c < cohorts; ++c) {
      // The integration variable is epsilon, with a Gaussian density.
      nll += example::normal_nll(p[3 + c], p[2]);
      for (size_t a = 0; a < ages; ++a) {
        const double log_observed = std::log(data[3 + c * ages + a]);
        const T log_prediction = log_mean + p[3 + c] - Z * T(a);
        nll += example::normal_nll(T(log_observed) - log_prediction,
                                   observation_log_sd) +
               T(log_observed); // Lognormal observation Jacobian, not a prior
                                // on R.
      }
    }
    return nll;
  }
};
