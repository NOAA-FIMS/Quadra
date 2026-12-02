#pragma once
#include "data.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace marlin {
template <class T> T logistic(const T &x) {
  using std::exp;
  if (x < 0) {
    const T e = exp(x);
    return e / (T(1) + e);
  }
  return T(1) / (T(1) + exp(-x));
}
template <class T> T cdf(const T &x) {
  using std::exp;
  const bool neg = x < 0;
  const T a = neg ? -x : x, t = T(1) / (T(1) + T(.2316419) * a);
  const T tail =
      T(.3989422804) * exp(-a * a / T(2)) * t *
      (T(.319381530) +
       t * (T(-.356563782) +
            t * (T(1.781477937) + t * (T(-1.821255978) + t * T(1.330274429)))));
  return neg ? tail : T(1) - tail;
}
template <class T> T length(const std::vector<T> &p, int age, double time) {
  using std::exp;
  const T e = exp(-T(10) * p[2]), linf = (p[1] - p[0] * e) / (T(1) - e);
  const T ordinary = linf + (p[0] - linf) * exp(-p[2] * T(age));
  T january = ordinary;
  if (age == 10) {
    january = T(0);
    double den = 0;
    for (int j = 0; j <= 10; ++j) {
      double w = std::exp(-.2 * j);
      january += T(w) * (ordinary + (linf - ordinary) * T(j / 10.));
      den += w;
    }
    january /= T(den);
  }
  return linf + (january - linf) * exp(-p[2] * T(time));
}
template <class T>
T sd_length(const std::vector<T> &p, int age, double time, const T &mean) {
  if (age + time >= 10)
    return p[4];
  return p[3] + (p[4] - p[3]) * (mean - p[0]) / (p[1] - p[0]);
}
template <class T>
std::vector<T> alk(const std::vector<T> &p, int age, double time) {
  const T mean = length(p, age, time), sd = sd_length(p, age, time, mean);
  std::vector<T> out(bins, T(0));
  T previous = T(0);
  for (int b = 0; b < bins - 1; ++b) {
    const T next = cdf((T(6 + b) - mean) / sd);
    out[b] = next - previous;
    previous = next;
  }
  out.back() = T(1) - previous;
  return out;
}
template <class T> T weight(const std::vector<T> &p, double l) {
  using std::exp;
  return p[5] * exp(p[6] * T(std::log(l)));
}
template <class T>
std::vector<std::vector<T>> curves(const Data &d, const std::vector<T> &p) {
  using std::exp;
  std::vector<std::vector<T>> out(fleets, std::vector<T>(bins, T(0)));
  for (int f = 0; f < fleets; ++f) {
    auto s = d.selection[f];
    if (s.pattern == 5) {
      if (s.mirror < 1 || s.mirror > f)
        throw std::runtime_error("mirror order");
      out[f] = out[s.mirror - 1];
      continue;
    }
    const int o = s.offset;
    for (int b = 15; b < bins; ++b) {
      const T l = T(5.5 + b);
      if (s.pattern == 1)
        out[f][b] = logistic(T(std::log(19)) * (l - p[o]) / p[o + 1]);
      else if (s.pattern == 24) {
        const T peak = p[o],
                peak2 = peak + T(1) +
                        (T(.99 * 335.5) - peak - T(1)) * logistic(p[o + 1]);
        const T a = l - peak, z = l - peak2;
        const T j1 = logistic(T(20) * a / (T(1) + (a < 0 ? -a : a))),
                j2 = logistic(T(20) * z / (T(1) + (z < 0 ? -z : z)));
        const T asc = exp(-a * a / exp(p[o + 2]));
        T desc = exp(-z * z / exp(p[o + 3]));
        if (p[o + 4] > -999)
          throw std::runtime_error("unsupported ascending endpoint");
        if (p[o + 5] > -999) {
          const T last = T(335.5) - peak2;
          desc = T(1) + (logistic(p[o + 5]) - T(1)) * (desc - T(1)) /
                            (exp(-last * last / exp(p[o + 3])) - T(1));
        }
        out[f][b] = asc * (T(1) - j1) + j1 * (T(1) - j2 + desc * j2);
      } else
        throw std::runtime_error("selectivity pattern");
    }
    for (int b = 0; b < 15; ++b)
      out[f][b] = T(std::pow((5.5 + b) / 20.5, 2)) * out[f][15];
  }
  return out;
}
template <class T> struct Biology {
  std::array<std::vector<T>, 8 * marlin::ages> keys;
  std::array<State<T>, 4> mortality, beginning_weight, mid_weight;
  std::array<std::array<State<T>, fleets>, 4> selected, selected_weight,
      selected_length;
  State<T> fecundity = zero<T>();
  std::vector<T> length_weights;
  std::vector<std::vector<T>> selectivity;
  Biology(const Data &d, const std::vector<T> &p) : selectivity(curves(d, p)) {
    using std::exp;
    for (int b = 0; b < bins; ++b)
      length_weights.push_back(weight(p, 5.5 + b));
    for (int s = 0; s < 4; ++s)
      for (int a = 0; a < marlin::ages; ++a) {
        mortality[s][a] =
            T(d.mortality[a] +
              s * .25 * (d.mortality[std::min(a + 1, 10)] - d.mortality[a]));
        for (int sub = 0; sub < 2; ++sub) {
          auto k = alk(p, a, s * .25 + sub * .125);
          keys[(s * 2 + sub) * marlin::ages + a] = k;
          T w = T(0);
          for (int b = 0; b < bins; ++b)
            w += k[b] * length_weights[b];
          if (sub == 0)
            beginning_weight[s][a] = w;
          else
            mid_weight[s][a] = w;
          if (s == 0 && sub == 0) {
            T fec = T(0);
            for (int b = 0; b < bins; ++b)
              fec += k[b] * logistic(-p[8] * (T(5.5 + b) - p[7])) * p[9] *
                     exp(p[10] * log(length_weights[b]));
            fecundity[a] = a >= 1 ? fec : T(0);
          }
          if (sub == 1)
            for (int f = 0; f < fleets; ++f) {
              T n = T(0), sw = T(0), sl = T(0);
              for (int b = 0; b < bins; ++b) {
                const T v = k[b] * selectivity[f][b];
                n += v;
                sw += v * length_weights[b];
                sl += v * T(5.5 + b);
              }
              selected[s][f][a] = n;
              selected_weight[s][f][a] = sw;
              selected_length[s][f][a] = sl;
            }
        }
      }
  }
  const std::vector<T> &key(int season, int sub, int age) const {
    return keys[(season * 2 + sub) * marlin::ages + age];
  }
};
} // namespace marlin
