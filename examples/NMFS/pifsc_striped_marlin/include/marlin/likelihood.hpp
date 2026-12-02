#pragma once
#include "population.hpp"
#include <numeric>
namespace marlin {
inline double variance(const Data &d, int kind, int fleet,
                       double fallback = 1) {
  for (const auto &row : d.variance)
    if (row[0] == kind && row[1] == fleet)
      return row[2];
  return fallback;
}
template <class T> void normalize(std::vector<T> &v) {
  T total = T(0);
  for (auto &x : v)
    total += x;
  if (!(total > 0))
    throw std::runtime_error("zero composition");
  for (auto &x : v)
    x /= total;
}
template <class T>
std::vector<T> sampled(const Population<T> &pop, int year, double month,
                       int f) {
  using std::exp;
  const int s = int((month - 1) / 3);
  const auto &row = pop.at(year, s);
  const auto &bio = pop.biology;
  const int sub =
      f == 15 ? int(std::floor(((month - 1) / 12 - s * .25) / .125 + 1e-10))
              : 1;
  std::vector<T> out(bins, T(0));
  for (int a = 0; a < marlin::ages; ++a) {
    const T available =
        row.beginning[a] * (f == 15
                                ? exp(-row.z[a] * T((month - 1) / 12 - s * .25))
                                : exposure(row.z[a]));
    const auto &key = bio.key(s, sub, a);
    for (int b = 0; b < bins; ++b)
      out[b] += available * key[b] * bio.selectivity[f][b];
  }
  T sum = T(0);
  for (auto &v : out)
    sum += v;
  if (sum < T(1e-8))
    for (auto &v : out)
      v += T(1e-9);
  return out;
}
template <class T>
T composition(std::vector<double> obs, std::vector<T> pred, double n,
              double tail, double add) {
  using std::log;
  normalize(obs);
  normalize(pred);
  int lo = 0, hi = int(obs.size()) - 1;
  const int positive =
      std::count_if(obs.begin(), obs.end(), [](double x) { return x > 0; });
  if (positive > 1) {
    while (lo < hi && obs[lo] <= tail) {
      obs[lo + 1] += obs[lo];
      obs[lo] = 0;
      ++lo;
    }
    while (hi >= lo && hi > 0 && obs[hi] <= tail) {
      obs[hi - 1] += obs[hi];
      obs[hi] = 0;
      --hi;
    }
  }
  for (int b = 0; b < lo; ++b)
    pred[lo] += pred[b];
  for (int b = hi + 1; b < int(obs.size()); ++b)
    pred[hi] += pred[b];
  double oden = 0;
  T pden = T(0);
  for (int b = lo; b <= hi; ++b) {
    obs[b] += add;
    pred[b] += T(add);
    oden += obs[b];
    pden += pred[b];
  }
  T out = T(0);
  for (int b = lo; b <= hi; ++b) {
    obs[b] /= oden;
    pred[b] /= pden;
    if (obs[b] > 0)
      out += T(n * obs[b]) * (T(std::log(obs[b])) - log(pred[b]));
  }
  return out;
}
template <class T> struct Likelihood {
  Population<T> population;
  std::map<std::string, T> components;
  std::vector<T> length_fits, age_fits, weight_fits, index_predictions,
      index_fits;
  T log_q = T(0), total = T(0);
  Likelihood(const Data &d, const std::vector<T> &p) : population(d, p) {
    using std::exp;
    using std::log;
    for (const std::string name :
         {"Catch", "Survey", "Length_comp", "Age_comp", "SizeFreq",
          "Recruitment", "Forecast_Recruitment", "Parm_softbounds"})
      components.emplace(name, T(0));
    for (const auto &c : d.catches)
      if (c[0] >= 1952 && c[3] > 0) {
        const auto &s = population.at(int(c[0]), int(c[1]) - 1);
        const T r = (T(std::log(1.1 * c[3])) -
                     log(s.catch_number[int(c[2]) - 1] + T(.1 * c[3]))) /
                    T(c[4]);
        components.at("Catch") += T(.5) * r * r;
      }
    std::vector<T> base;
    T sum = T(0), precision = T(0);
    for (const auto &row : d.indices) {
      auto v = sampled(population, int(std::abs(row[0])), row[1], 15);
      T abundance = T(0);
      for (auto &x : v)
        abundance += x;
      const T b = log(abundance);
      base.push_back(b);
      const T se = T(row[4]) + p[2508];
      if (row[0] > 0) {
        sum += (T(std::log(row[3])) - b) / (se * se);
        precision += T(1) / (se * se);
      }
    }
    log_q = sum / precision;
    for (size_t i = 0; i < d.indices.size(); ++i) {
      const auto &row = d.indices[i];
      const T se = T(row[4]) + p[2508],
              r = (T(std::log(row[3])) - base[i] - log_q) / se;
      const T v = T(.5) * r * r + log(se);
      index_predictions.push_back(exp(base[i] + log_q));
      index_fits.push_back(v);
      if (row[0] > 0)
        components.at("Survey") += v;
    }
    for (const auto &row : d.lengths) {
      if (row[0] < 0)
        continue;
      int f = int(row[2]) - 1;
      auto pop = sampled(population, int(row[0]), row[1], f);
      std::vector<T> pred(63, T(0));
      for (int b = 0; b < bins; ++b) {
        int target = std::max(0, std::min(62, int((5 + b - 20) / 5.)));
        pred[target] += pop[b];
      }
      const auto &ctl = d.length_controls[f];
      const T value = composition(
          std::vector<double>(row.begin() + 6, row.end()), pred,
          std::max(ctl[6], row[5] * variance(d, 4, f + 1)), ctl[0], ctl[1]);
      length_fits.push_back(value);
      components.at("Length_comp") += value;
    }
    // Ageing error maps true age a to observed integer-age bins with open
    // tails.
    std::vector<std::vector<T>> ageing(11, std::vector<T>(11, T(0)));
    for (int a = 0; a < 11; ++a) {
      T prev = T(0);
      for (int b = 0; b < 10; ++b) {
        T v = cdf(T((b + 1 - d.age_error[0][a]) / d.age_error[1][a]));
        ageing[a][b] = v - prev;
        prev = v;
      }
      ageing[a][10] = T(1) - prev;
    }
    for (const auto &row : d.ages) {
      if (row[0] < 0)
        continue;
      int year = int(row[0]), f = int(row[2]) - 1, s = int((row[1] - 1) / 3);
      const auto &season = population.at(year, s);
      std::vector<T> pred(11, T(0));
      int lo = int(row[6]) - 1, hi = int(row[7]) - 1;
      for (int a = 0; a < 11; ++a) {
        T selected = T(0);
        for (int b = lo; b <= hi; ++b)
          selected += population.biology.key(s, 1, a).at(b) *
                      population.biology.selectivity[f][b];
        T available = season.beginning[a] * exposure(season.z[a]) * selected;
        for (int b = 0; b < 11; ++b)
          pred[b] += available * ageing[a][b];
      }
      const auto &ctl = d.age_controls[f];
      const T value = composition(
          std::vector<double>(row.begin() + 9, row.end()), pred,
          std::max(ctl[6], row[8] * variance(d, 5, f + 1)), ctl[0], ctl[1]);
      age_fits.push_back(value);
      components.at("Age_comp") += value;
    }
    // Number frequencies in weight bins, splitting length bins by their kg
    // edges.
    std::vector<std::vector<T>> transition(bins, std::vector<T>(95, T(0)));
    for (int b = 0; b < bins; ++b) {
      const T low = weight(p, 5 + b), high = weight(p, 6 + b);
      int k = 0;
      while (k < 94 && low >= d.weight_bins[k + 1])
        ++k;
      if (k == 94 || high <= d.weight_bins[k + 1])
        transition[b][k] = T(1);
      else {
        const T frac = (high - T(d.weight_bins[k + 1])) / (high - low);
        transition[b][k] = T(1) - frac;
        transition[b][k + 1] = frac;
      }
    }
    for (const auto &row : d.weights) {
      if (row[1] < 0)
        continue;
      int f = int(row[3]) - 1;
      auto v = sampled(population, int(row[1]), row[2], f);
      std::vector<T> pred(95, T(0));
      for (int b = 0; b < bins; ++b)
        for (int k = 0; k < 95; ++k)
          if (transition[b][k] > 0)
            pred[k] += v[b] * transition[b][k];
      const T value =
          composition(std::vector<double>(row.begin() + 7, row.end()), pred,
                      row[6] * variance(d, 7, f + 1), -1, .001);
      weight_fits.push_back(value);
      components.at("SizeFreq") += value;
    }
    double bias_sum = 0;
    for (int y = 1942; y <= 2021; ++y)
      bias_sum += bias(d, y);
    components.at("Recruitment") = T(bias_sum) * log(p[15]);
    for (int i = 18; i <= 97; ++i)
      components.at("Recruitment") += p[i] * p[i] / (T(2) * p[15] * p[15]);
    components.at("Forecast_Recruitment") =
        (p[98] * p[98] + p[99] * p[99]) / (T(2) * p[15] * p[15]);
    for (int i = 2509; i < 2605; ++i)
      if (d.parameters[i].phase > 0) {
        const auto &sp = d.parameters[i];
        double width = sp.upper - sp.lower;
        const double mu = -.001 * (std::log(width * .5) + std::log(.5));
        components.at("Parm_softbounds") -=
            T(mu) + T(.001) * log(p[i] - T(sp.lower) + T(.0001)) +
            T(.001) * log(T(1) - (p[i] - T(sp.lower) - T(.0001)) / T(width));
      }
    for (const auto &kv : components)
      total += kv.second;
  }
};
} // namespace marlin
