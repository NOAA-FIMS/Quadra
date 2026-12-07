#pragma once
// Implements the statistical equations in the pinned public Deep 7/JABBA model.
// Upstream provenance and generated model identity are recorded in reference/.
#include "core/model/quadra_model.hpp"
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
struct Deep7 : quadra::QuadraModel<Deep7> {
  int n = 0;
  std::vector<double> c, catch_, cv, index, se2;
  explicit Deep7(const std::string &path) {
    std::ifstream in(path);
    std::string magic;
    in >> magic >> n;
    if (magic != "DEEP7_1" || n != 75)
      throw std::runtime_error("Unsupported Deep 7 schema");
    auto read = [&](std::vector<double> &v, int count) {
      v.resize(count);
      for (auto &a : v)
        if (!(in >> a) || !std::isfinite(a))
          throw std::runtime_error("Invalid native input");
    };
    read(c, 18);
    read(catch_, n);
    read(cv, n);
    read(index, 2 * n);
    read(se2, 2 * n);
    std::string trailing;
    if (in >> trailing)
      throw std::runtime_error("Trailing native input");
    for (double a : c)
      if (a <= 0)
        throw std::runtime_error("Invalid model constants");
    for (auto *v : {&catch_, &cv, &se2})
      for (double a : *v)
        if (a <= 0)
          throw std::runtime_error("Invalid positive data");
    for (double a : index)
      if (a <= 0 && a != -999)
        throw std::runtime_error("Invalid missing-index code");
    for (int j : {12, 14, 16})
      if (c[j] >= c[j + 1])
        throw std::runtime_error("Invalid model bounds");
  }
  std::vector<double> initial_vector() const {
    std::vector<double> z(8 + (n + 1) + n);
    z[0] = std::log(c[0]);
    z[1] = std::log(c[2]);
    z[2] = std::log(c[4]);
    z[3] = std::log(c[6]);
    z[4] = std::log(1 / (.08 * .08));
    z[5] = std::log(1 / (.12 * .12));
    for (int j = 0; j < 2; ++j) {
      double sum = 0, count = 0;
      for (int t = 0; t < n; ++t)
        if (index[2 * t + j] > 0) {
          sum += index[2 * t + j];
          ++count;
        }
      z[6 + j] = std::log(sum / count / (c[0] * c[4]));
    }
    for (int t = 0; t <= n; ++t)
      z[8 + t] = std::log(c[4]);
    for (int t = 0; t < n; ++t)
      z[9 + n + t] = std::log(catch_[t]);
    return z;
  }
  template <class T> T operator()(const std::vector<T> &z) const {
    using std::exp;
    using std::log;
    if (z.size() != size_t(9 + 2 * n))
      throw std::runtime_error("Coordinate count mismatch");
    const double normal = .91893853320467274178;
    auto nll_normal = [&](T residual, T sd) -> T {
      return normal + log(sd) + .5 * residual * residual / (sd * sd);
    };
    auto gamma_log = [&](T logx, double shape, double rate) -> T {
      return rate * exp(logx) - shape * logx + std::lgamma(shape) -
             shape * std::log(rate);
    };
    T result = 0;
    for (int j = 0; j < 4; ++j)
      result += nll_normal(T(z[j] - std::log(c[2 * j])), T(c[2 * j + 1]));
    result += gamma_log(z[4], c[8], c[9]) + gamma_log(z[5], .2, .1);
    T K = exp(z[0]), r = exp(z[1]), shape = exp(z[3]), tau2 = exp(-z[5]);
    T process_sd = exp(-.5 * z[4]);
    for (int j = 0; j < 2; ++j) {
      T q = exp(z[6 + j]);
      if (q < c[16] || q > c[17])
        return T(std::numeric_limits<double>::infinity());
      result += std::log(c[17] - c[16]) - z[6 + j];
    }
    std::vector<T> P(n + 1);
    for (int t = 0; t <= n; ++t)
      P[t] = exp(z[8 + t]);
    result += nll_normal(T(z[8] - z[2]), process_sd);
    for (int t = 0; t < n; ++t) {
      T estimated_catch = exp(z[9 + n + t]);
      result += nll_normal(T(z[9 + n + t] - std::log(catch_[t])), T(cv[t]));
      T mean = P[t] +
               r / (shape - 1) * P[t] * (1 - exp((shape - 1) * z[8 + t])) -
               estimated_catch / K;
      if (mean < .001)
        mean = T(.001);
      result += nll_normal(T(z[9 + t] - log(mean)), process_sd);
      T penalty = 0;
      if (P[t] < c[12])
        penalty = z[8 + t] - std::log(c[12]);
      else if (P[t] > c[13])
        penalty = z[8 + t] - std::log(c[13]);
      result += nll_normal(penalty, T(1 / std::sqrt(1000.)));
      result +=
          nll_normal(T(0), T(.1)); // inactive depletion-prior observations
      for (int j = 0; j < 2; ++j)
        if (index[2 * t + j] > 0) {
          T variance = se2[2 * t + j] + (j == 0 ? tau2 : T(0));
          T residual = std::log(index[2 * t + j]) - z[6 + j] - z[0] - z[8 + t];
          result += std::log(index[2 * t + j]) + normal + .5 * log(variance) +
                    .5 * residual * residual / variance;
        }
    }
    T penalty = 0;
    if (K < c[14])
      penalty = z[0] - std::log(c[14]);
    else if (K > c[15])
      penalty = z[0] - std::log(c[15]);
    result += nll_normal(penalty, T(1 / std::sqrt(1000.)));
    penalty = 0;
    if (process_sd > c[10])
      penalty = -.5 * z[4] - std::log(c[10]);
    result += nll_normal(penalty, T(1 / std::sqrt(1000.)));
    penalty = 0;
    if (exp(-.5 * z[5]) > c[11])
      penalty = -.5 * z[5] - std::log(c[11]);
    result += nll_normal(penalty, T(1 / std::sqrt(1000.)));
    return result;
  }
  template <class T>
  T evaluate_impl(const std::vector<T> &x, quadra::ModelReportContext &) const {
    return (*this)(x);
  }
};
