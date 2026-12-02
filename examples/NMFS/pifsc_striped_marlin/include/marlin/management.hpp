#pragma once
#include "population.hpp"
namespace marlin {
using Pattern = std::array<std::array<double, fishing>, 4>;
struct Equilibrium {
  double scale, spr, ssb, recruitment, yield, annual_f;
};
class ReferencePoints {
  const Biology<double> &biology;
  Pattern pattern{};
  double r0, h, phi0;
  struct PerRecruit {
    double phi, yield;
  };
  PerRecruit per_recruit(const Pattern &rates) const {
    std::array<State<double>, 4> z;
    for (int s = 0; s < 4; ++s)
      for (int a = 0; a < 11; ++a) {
        z[s][a] = biology.mortality[s][a];
        for (int f = 0; f < fishing; ++f)
          z[s][a] += rates[s][f] * biology.selected[s][f][a];
      }
    State<double> n = zero<double>();
    n[0] = 1;
    for (int a = 1; a < 11; ++a) {
      double total = 0;
      for (int s = 0; s < 4; ++s)
        total += .25 * z[s][a - 1];
      n[a] = n[a - 1] * std::exp(-total);
    }
    double plus = 0;
    for (int s = 0; s < 4; ++s)
      plus += .25 * z[s][10];
    n[10] /= 1 - std::exp(-plus);
    double phi = 0, yield = 0;
    for (int a = 0; a < 11; ++a)
      phi += n[a] * biology.fecundity[a];
    for (int s = 0; s < 4; ++s)
      for (int a = 0; a < 11; ++a) {
        for (int f = 0; f < fishing; ++f)
          yield += n[a] * rates[s][f] * biology.selected_weight[s][f][a] *
                   exposure(z[s][a]);
        n[a] *= std::exp(-.25 * z[s][a]);
      }
    return {phi, yield};
  }

public:
  ReferencePoints(const Population<double> &pop, const std::vector<double> &p,
                  int first = 2012, int last = 2021)
      : biology(pop.biology), r0(std::exp(p[13])), h(p[14]) {
    if (first < 1952 || last > 2022 || first > last)
      throw std::runtime_error("reference mixture years");
    for (int y = first; y <= last; ++y)
      for (int s = 0; s < 4; ++s)
        for (int f = 0; f < fishing; ++f)
          pattern[s][f] += pop.at(y, s).apical[f] / (last - first + 1);
    Pattern zero{};
    phi0 = per_recruit(zero).phi;
  }
  Pattern rates(double scale) const {
    auto out = pattern;
    for (auto &season : out)
      for (auto &f : season)
        f *= scale;
    return out;
  }
  Equilibrium operator()(double scale) const {
    if (scale < 0 || !std::isfinite(scale))
      throw std::runtime_error("negative/nonfinite reference F");
    auto r = rates(scale);
    auto per = per_recruit(r);
    // SS3 Equil_Spawn_Recr uses the ordinary BH positive equilibrium; the
    // historical Spawn_Recr's +0.1 stabilizer is not part of this calculation.
    const double recruitment = std::max(
        0., (4 * h * r0 - (1 - h) * r0 * phi0 / per.phi) / (5 * h - 1));
    double fsum = 0;
    for (auto &s : r)
      for (double f : s)
        fsum += f * .25;
    return {scale,       per.phi / phi0,          per.phi * recruitment,
            recruitment, per.yield * recruitment, fsum};
  }
  Equilibrium target(double fraction, bool biomass) const {
    if (!(fraction > 0 && fraction < 1))
      throw std::runtime_error("reference target");
    double lo = 0, hi = 1, b0 = (*this)(0).ssb;
    auto q = [&](double scale) {
      auto x = (*this)(scale);
      return biomass ? x.ssb / b0 : x.spr;
    };
    while (q(hi) > fraction) {
      hi *= 2;
      if (hi > 1e5)
        throw std::runtime_error("unbracketed reference target");
    }
    for (int i = 0; i < 65; ++i) {
      double mid = (lo + hi) * .5;
      if (q(mid) > fraction)
        lo = mid;
      else
        hi = mid;
    }
    return (*this)((lo + hi) * .5);
  }
  Equilibrium msy() const {
    double lo = 0, hi = 1;
    while ((*this)(hi * 2).yield > (*this)(hi).yield) {
      hi *= 2;
      if (hi > 1e5)
        throw std::runtime_error("unbracketed MSY");
    }
    hi *= 2;
    auto slope = [&](double scale) {
      double h = 1e-3 * (1 + scale);
      if (scale < 2 * h)
        return ((*this)(scale + h).yield - (*this)(scale).yield) / h;
      return (-(*this)(scale + 2 * h).yield + 8 * (*this)(scale + h).yield -
              8 * (*this)(scale - h).yield + (*this)(scale - 2 * h).yield) /
             (12 * h);
    };
    for (int i = 0; i < 60; ++i) {
      double mid = (lo + hi) * .5;
      if (slope(mid) > 0)
        lo = mid;
      else
        hi = mid;
    }
    return (*this)((lo + hi) * .5);
  }
};
struct ProjectionRow {
  int year;
  double ssb, recruitment, biomass, yield, annual_f;
};
inline std::vector<ProjectionRow> project(const Population<double> &pop,
                                          const std::vector<double> &p,
                                          const Pattern &rates,
                                          int years = 10) {
  if (years < 1 || years > 100)
    throw std::runtime_error("projection horizon");
  const auto &last = pop.at(2022, 3);
  auto n = zero<double>();
  for (int a = 0; a < 11; ++a)
    n[a] = last.beginning[a] * std::exp(-.25 * last.z[a]);
  auto age = [&]() {
    n[10] += n[9];
    for (int a = 9; a > 0; --a)
      n[a] = n[a - 1];
    n[0] = 0;
  };
  age();
  std::vector<ProjectionRow> rows;
  const auto &bio = pop.biology;
  const double r0 = std::exp(p[13]), h = p[14];
  for (int y = 2023; y < 2023 + years; ++y) {
    double ssb = 0;
    for (int a = 0; a < 11; ++a)
      ssb += n[a] * bio.fecundity[a];
    double adjusted = ssb + .1;
    double rec = 4 * h * r0 * adjusted /
                 (pop.virgin_ssb * (1 - h) + (5 * h - 1) * adjusted);
    // Deterministic arithmetic-mean recruitment; no future deviations or
    // process variance correction. The first saved SS3 forecast deviation is
    // zero.
    n[0] = rec;
    double biomass = 0, yield = 0, annual = 0;
    for (int a = 0; a < 11; ++a)
      biomass += n[a] * bio.beginning_weight[0][a];
    for (int s = 0; s < 4; ++s) {
      for (int f = 0; f < fishing; ++f) {
        if (rates[s][f] < 0 || !std::isfinite(rates[s][f]))
          throw std::runtime_error("invalid projection rates");
        annual += .25 * rates[s][f];
      }
      for (int a = 0; a < 11; ++a) {
        double z = bio.mortality[s][a];
        for (int f = 0; f < fishing; ++f)
          z += rates[s][f] * bio.selected[s][f][a];
        for (int f = 0; f < fishing; ++f)
          yield +=
              n[a] * rates[s][f] * bio.selected_weight[s][f][a] * exposure(z);
        n[a] *= std::exp(-.25 * z);
      }
    }
    rows.push_back({y, ssb, rec, biomass, yield, annual});
    age();
  }
  return rows;
}
struct Management {
  Population<double> population;
  std::vector<std::pair<std::string, Equilibrium>> references;
  std::vector<std::pair<std::string, std::vector<ProjectionRow>>> scenarios;
  Management(const Data &d, const std::vector<double> &p) : population(d, p) {
    ReferencePoints ref(population, p);
    auto msy = ref.msy();
    references = {{"unfished", ref(0)},
                  {"Btgt30", ref.target(.3, true)},
                  {"SPR30", ref.target(.3, false)},
                  {"MSY", msy}};
    Pattern terminal{};
    for (int s = 0; s < 4; ++s)
      terminal[s] = population.at(2022, s).apical;
    for (double mult : {0., .5, 1., 1.5}) {
      auto rates = terminal;
      for (auto &s : rates)
        for (auto &f : s)
          f *= mult;
      std::string name = mult == 0    ? "no_fishing"
                         : mult == .5 ? "half_2022_F"
                         : mult == 1  ? "2022_F"
                                      : "1.5x_2022_F";
      scenarios.push_back({name, project(population, p, rates)});
    }
    scenarios.push_back({"F_MSY_2012_2021_mixture",
                         project(population, p, ref.rates(msy.scale))});
  }
  std::vector<std::pair<std::string, double>> quantities() const {
    std::vector<std::pair<std::string, double>> v = {
        {"SSB_2022", population.at(2022, 0).ssb}};
    for (const auto &item : references) {
      v.push_back({item.first + "_ssb", item.second.ssb});
      v.push_back({item.first + "_yield", item.second.yield});
      v.push_back({item.first + "_annual_f", item.second.annual_f});
    }
    for (const auto &scenario : scenarios)
      for (const auto &row : scenario.second) {
        auto key = scenario.first + "_" + std::to_string(row.year);
        v.push_back({key + "_ssb", row.ssb});
        v.push_back({key + "_yield", row.yield});
      }
    return v;
  }
};
} // namespace marlin
