#pragma once
// Adapted from ISC SHARKWG bspm_F_est.stan (GPL-3.0); see
// reference/upstream/LICENSE.
#include "core/model/quadra_model.hpp"
#include <cmath>
#include <fstream>
#include <stdexcept>
struct Mako : quadra::QuadraModel<Mako> {
  int nt, ni;
  std::vector<double> prior, obs, se, catch_, lambda;
  double floor, add, sc, sf;
  explicit Mako(const std::string &path) {
    std::ifstream f(path);
    std::string magic;
    f >> magic >> nt >> ni;
    if (magic != "MAKO1" || nt != 29 || ni != 7)
      throw std::runtime_error("Unsupported mako input");
    auto read = [&](std::vector<double> &v, int n) {
      v.resize(n);
      for (auto &a : v) {
        if (!(f >> a) || !std::isfinite(a))
          throw std::runtime_error("Invalid input");
      }
    };
    read(prior, 10);
    f >> floor >> add >> sc >> sf;
    read(lambda, ni);
    read(catch_, nt);
    read(obs, nt * ni);
    read(se, nt * ni);
    std::string extra;
    if (f >> extra)
      throw std::runtime_error("Trailing input");
    if (!(floor > 0 && add > 0 && sc > 0 && sf > 0))
      throw std::runtime_error("Invalid scales");
    for (int j = 1; j < 10; j += 2)
      if (prior[j] <= 0)
        throw std::runtime_error("Invalid prior SD");
    for (double c : catch_)
      if (c <= 0)
        throw std::runtime_error("Invalid catch");
    for (int j = 0; j < ni; ++j)
      if (lambda[j] != 0 && lambda[j] != 1)
        throw std::runtime_error("Invalid lambda");
    for (int k = 0; k < nt * ni; ++k)
      if (obs[k] > 0 && se[k] <= 0)
        throw std::runtime_error("Invalid index SD");
  }
  std::vector<double> initial_vector() const {
    return std::vector<double>(7 + 2 * (nt - 1), 0.0);
  }
  template <class T> T operator()(const std::vector<T> &z) const {
    using std::exp;
    using std::log;
    using std::pow;
    if (z.size() != initial_vector().size())
      throw std::runtime_error("Invalid coordinate count");
    // Coordinates follow Stan declaration order. Positive raw parameters use
    // exp.
    T lk = z[0] * prior[1] + prior[0], r = exp(z[1] * prior[3] + prior[2]);
    T x0 = exp(z[2] * prior[5] + prior[4]),
      sp = exp(z[3] * prior[7] + prior[6]);
    T ao = exp(z[4]), shape = exp(z[5 + nt - 1] * prior[9] + prior[8]);
    T rawsf = exp(z[6 + nt - 1]), sigmaf = rawsf * sf,
      sigmao = floor + ao * add;
    T dm = exp(-log(shape) / (shape - 1)), h = 2 * dm, m = r * h / 4;
    T g = exp(shape * log(shape) / (shape - 1)) / (shape - 1);
    std::vector<T> x(nt), rem(nt - 1);
    x[0] = x0;
    T nll = 0;
    const double normal = .91893853320467274178;
    for (size_t k = 0; k < z.size(); ++k) {
      bool positive =
          k == 4 || k == size_t(6 + nt - 1) || k >= size_t(7 + nt - 1);
      T raw = positive ? exp(z[k]) : z[k];
      nll += .5 * raw * raw + normal;
      if (positive)
        nll -= z[k]; // Stan unconstrained density Jacobian.
    }
    for (int t = 0; t < nt - 1; ++t) {
      T production =
          x[t] <= dm
              ? T(x[t] + r * x[t] * (1 - x[t] / h))
              : T(x[t] + g * m * x[t] * (1 - exp((shape - 1) * log(x[t]))));
      T available = production * exp(z[5 + t] * sp - sp * sp / 2),
        F = exp(z[7 + nt - 1 + t]) * sigmaf;
      x[t + 1] = available * exp(-F);
      rem[t] = available * (1 - exp(-F)) * exp(lk);
      T residual = (log(catch_[t]) - log(rem[t]) + sc * sc / 2) / sc;
      nll += log(catch_[t]) + std::log(sc) + normal + .5 * residual * residual;
    }
    for (int j = 0; j < ni; ++j) {
      T sum1 = 0, sum2 = 0;
      int count = 0;
      for (int t = 0; t < nt; ++t)
        if (obs[t * ni + j] > 0 && x[t] > 0) {
          T s = se[t * ni + j] * sigmao;
          sum1 += log(obs[t * ni + j] / x[t]) / (s * s);
          sum2 += 1 / (s * s);
          ++count;
        }
      if (count > 2 && lambda[j] == 1) {
        T q = exp((.5 * count + sum1) / sum2);
        for (int t = 0; t < nt; ++t)
          if (obs[t * ni + j] > 0 && x[t] > 0) {
            T s = se[t * ni + j] * sigmao;
            T residual = (log(obs[t * ni + j]) - log(q * x[t]) + s * s / 2) / s;
            nll += std::log(obs[t * ni + j]) + log(s) + normal +
                   .5 * residual * residual;
          }
      }
    }
    return nll;
  }
  template <class T>
  T evaluate_impl(const std::vector<T> &x, quadra::ModelReportContext &) const {
    return (*this)(x);
  }
};
