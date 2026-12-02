#pragma once
#include "biology.hpp"
namespace marlin {
inline double bias(const Data &d, int year) {
  const auto &r = d.rec_options;
  if (year <= r[4] || year > r[6])
    return 0;
  if (year < r[5])
    return r[8] * (year - r[4]) / (r[5] - r[4]);
  return r[8];
}
template <class T> T exposure(const T &z) {
  using std::exp;
  return (T(1) - exp(-T(.25) * z)) / z;
}
template <class T> struct Season {
  State<T> beginning = zero<T>(), midpoint = zero<T>(), z = zero<T>();
  std::array<T, fishing> apical, catch_number;
  T ssb = T(0), biomass = T(0), recruitment = T(0);
  Season() {
    apical.fill(T(0));
    catch_number.fill(T(0));
  }
};
template <class T> struct Population {
  Biology<T> biology;
  std::vector<Season<T>> seasons;
  State<T> virgin = zero<T>();
  T virgin_ssb = T(0);
  Population(const Data &d, const std::vector<T> &p) : biology(d, p) {
    using std::exp;
    using std::log;
    const T r0 = exp(p[13]), h = p[14];
    virgin[0] = r0;
    for (int a = 1; a < marlin::ages; ++a) {
      T m = T(0);
      for (int s = 0; s < 4; ++s)
        m += T(.25) * biology.mortality[s][a - 1];
      virgin[a] = virgin[a - 1] * exp(-m);
    }
    T mplus = T(0);
    for (int s = 0; s < 4; ++s)
      mplus += T(.25) * biology.mortality[s][10];
    virgin[10] /= T(1) - exp(-mplus);
    for (int a = 0; a < marlin::ages; ++a)
      virgin_ssb += virgin[a] * biology.fecundity[a];
    State<T> n = virgin;
    for (int a = 1; a < marlin::ages; ++a)
      n[a] *= exp(p[28 - a]);
    std::map<std::pair<int, int>, std::array<double, fishing>> catches;
    for (const auto &c : d.catches)
      if (c[0] >= 1952)
        catches[{int(c[0]), int(c[1])}][int(c[2]) - 1] = c[3];
    for (int year = 1952; year <= 2022; ++year) {
      T ssb = T(0);
      for (int a = 0; a < marlin::ages; ++a)
        ssb += n[a] * biology.fecundity[a];
      // SS3 3.30.23.1 adds 0.1 to current spawning biomass in Spawn_Recr.
      const T adjusted_ssb = ssb + T(.1);
      const T expected =
          T(4) * h * r0 * adjusted_ssb /
          (virgin_ssb * (T(1) - h) + adjusted_ssb * (T(5) * h - T(1)));
      const T dev = p[28 + year - 1952];
      n[0] = expected * exp(dev - T(.5 * bias(d, year)) * p[15] * p[15]);
      for (int s = 0; s < 4; ++s) {
        Season<T> out;
        out.beginning = n;
        out.ssb = ssb;
        out.recruitment = s == 0 ? n[0] : T(0);
        const auto observed = catches[{year, s + 1}];
        auto select = [&](int f, int a) -> const T & {
          return biology.selected[s][f][a];
        };
        if (observed[14] > 0)
          out.apical[14] = p.at(d.f_parameters.at({year, s + 1, 15}));
        for (int f = 0; f < 14; ++f)
          if (observed[f] > 0) {
            T vulnerable = T(0);
            for (int a = 0; a < marlin::ages; ++a)
              vulnerable +=
                  n[a] * exp(-T(.125) * biology.mortality[s][a]) * select(f, a);
            const T rate = T(observed[f]) / (vulnerable + T(.1 * observed[f]));
            const T join = logistic(T(-30) * (rate - T(.95))),
                    bound = join * rate + (T(1) - join) * T(.95);
            out.apical[f] = -log(T(1) - bound) / T(.25);
          }
        for (int tune = 1; tune < 4; ++tune) {
          State<T> integral = zero<T>();
          for (int a = 0; a < marlin::ages; ++a) {
            out.z[a] = biology.mortality[s][a];
            for (int f = 0; f < fishing; ++f)
              out.z[a] += out.apical[f] * select(f, a);
            integral[a] = exposure(out.z[a]);
          }
          double target = 0;
          T predicted = T(0);
          for (int f = 0; f < 14; ++f)
            if (observed[f] > 0) {
              target += observed[f];
              for (int a = 0; a < marlin::ages; ++a)
                predicted += out.apical[f] * n[a] * select(f, a) * integral[a];
            }
          const T adjust = T(target) / (predicted + T(.0001));
          for (int a = 0; a < marlin::ages; ++a)
            integral[a] =
                exposure(biology.mortality[s][a] +
                         adjust * (out.z[a] - biology.mortality[s][a]));
          for (int f = 0; f < 14; ++f)
            if (observed[f] > 0) {
              T v = T(0);
              for (int a = 0; a < marlin::ages; ++a)
                v += n[a] * select(f, a) * integral[a];
              const T candidate = T(observed[f]) / (v + T(.0001)),
                      join = logistic(T(-30) * (candidate - T(19)));
              out.apical[f] = join * candidate + (T(1) - join) * T(20);
            }
        }
        for (int a = 0; a < marlin::ages; ++a) {
          out.z[a] = biology.mortality[s][a];
          for (int f = 0; f < fishing; ++f)
            out.z[a] += out.apical[f] * select(f, a);
          out.midpoint[a] = n[a] * exp(-T(.125) * out.z[a]);
          out.biomass += n[a] * biology.beginning_weight[s][a];
          for (int f = 0; f < fishing; ++f)
            out.catch_number[f] +=
                n[a] * out.apical[f] * select(f, a) * exposure(out.z[a]);
          n[a] *= exp(-T(.25) * out.z[a]);
        }
        seasons.push_back(std::move(out));
      }
      n[10] += n[9];
      for (int a = 9; a > 0; --a)
        n[a] = n[a - 1];
      n[0] = T(0);
    }
  }
  const Season<T> &at(int year, int season) const {
    return seasons.at((year - 1952) * 4 + season);
  }
};
} // namespace marlin
