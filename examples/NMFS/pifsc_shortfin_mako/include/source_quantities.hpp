#pragma once
// Post-estimation conventions adapted from ISC SHARKWG helpers (GPL-3.0).
#include "model.hpp"
#include <array>
struct SourceState {
  double K, r, sp, shape, dm, h, m, g;
  std::array<double, 29> x;
  std::array<double, 28> rem;
  SourceState(const Mako &d, const std::vector<double> &z) {
    K = std::exp(z[0] * d.prior[1] + d.prior[0]);
    r = std::exp(z[1] * d.prior[3] + d.prior[2]);
    sp = std::exp(z[3] * d.prior[7] + d.prior[6]);
    shape = std::exp(z[33] * d.prior[9] + d.prior[8]);
    dm = std::exp(-std::log(shape) / (shape - 1));
    h = 2 * dm;
    m = r * h / 4;
    g = std::exp(shape * std::log(shape) / (shape - 1)) / (shape - 1);
    x[0] = std::exp(z[2] * d.prior[5] + d.prior[4]);
    for (int t = 0; t < 28; ++t) {
      double a = grow(x[t]) * std::exp(z[5 + t] * sp - sp * sp / 2),
             F = std::exp(z[35 + t]) * std::exp(z[34]) * d.sf;
      x[t + 1] = a * std::exp(-F);
      rem[t] = a * (1 - std::exp(-F)) * K;
    }
  }
  double grow(double x) const {
    return x <= dm ? x + r * x * (1 - x / h)
                   : x + g * m * x * (1 - std::pow(x, shape - 1));
  }
  std::vector<double> reference() const {
    double u = m / dm, ut = rem[27] / (x[27] * K);
    if (ut > 1)
      ut = .9999;
    if (!(u > 0 && u < 1))
      throw std::runtime_error("Source Umsy outside (0,1)");
    return {m * K,
            dm,
            dm * K,
            u,
            -std::log1p(-u),
            x[28] * K,
            x[28] / dm,
            ut,
            -std::log1p(-ut) / (-std::log1p(-u))};
  }
};
