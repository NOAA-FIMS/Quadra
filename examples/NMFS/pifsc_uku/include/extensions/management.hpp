#pragma once
#include "uku/model.hpp"
namespace uku {
using Pattern = std::array<double, fleets>;
struct Equilibrium {
  double scale, spr, ssb, recruitment, yield, annual_f;
};
class ReferencePoints {
  const Evaluation<double> &pop;
  Pattern pattern{};
  double r0, h, phi0;
  struct PerRecruit {
    double phi, yield, f;
  };
  PerRecruit per_recruit(const Pattern &r) const {
    State<double> n{}, z{};
    n[0] = 1;
    for (int a = 0; a < ages; ++a) {
      z[a] = pop.bio.m;
      for (int f = 0; f < fleets; ++f)
        z[a] += r[f] * pop.selected[f][a];
    }
    for (int a = 1; a < ages; ++a)
      n[a] = n[a - 1] * std::exp(-z[a - 1]);
    n[32] /= 1 - std::exp(-z[32]);
    double phi = 0, yield = 0, survive_m = 0, survive_z = 0;
    for (int a = 0; a < ages; ++a) {
      phi += n[a] * pop.bio.fecundity[a];
      for (int f = 0; f < fleets; ++f)
        yield += n[a] * r[f] * pop.selected_weight[f][a] *
                 (1 - std::exp(-z[a])) / z[a];
      if (a >= 5 && a <= 30) {
        survive_m += n[a] * std::exp(-pop.bio.m);
        survive_z += n[a] * std::exp(-z[a]);
      }
    }
    // SS3 F reporting option 4: log ratio of survivors with M versus M+F,
    // weighted by equilibrium numbers over ages 5–30 (not arithmetic mean F).
    return {phi, yield, std::log(survive_m / survive_z)};
  }

public:
  ReferencePoints(const Evaluation<double> &p, const std::vector<double> &x)
      : pop(p), r0(std::exp(x[14])), h(x[15]) {
    pattern = pop.years.at(2018 - 1948).apical;
    Pattern zero{};
    phi0 = per_recruit(zero).phi;
  }
  Pattern rates(double scale) const {
    auto r = pattern;
    for (auto &f : r)
      f *= scale;
    return r;
  }
  Equilibrium operator()(double scale) const {
    if (scale < 0 || !std::isfinite(scale))
      throw std::runtime_error("reference F scale");
    auto pr = per_recruit(rates(scale));
    double rec =
        std::max(0., (4 * h * r0 - (1 - h) * r0 * phi0 / pr.phi) / (5 * h - 1));
    return {scale, pr.phi / phi0, pr.phi * rec, rec, pr.yield * rec, pr.f};
  }
  Equilibrium target(double fraction, bool biomass) const {
    double lo = 0, hi = 1, b0 = (*this)(0).ssb;
    auto q = [&](double s) {
      auto e = (*this)(s);
      return biomass ? e.ssb / b0 : e.spr;
    };
    while (q(hi) > fraction) {
      hi *= 2;
      if (hi > 1e5)
        throw std::runtime_error("reference target bracket");
    }
    for (int i = 0; i < 65; ++i) {
      double mid = (lo + hi) / 2;
      if (q(mid) > fraction)
        lo = mid;
      else
        hi = mid;
    }
    return (*this)((lo + hi) / 2);
  }
  Equilibrium msy() const {
    double lo = 0, hi = 1;
    while ((*this)(hi * 2).yield > (*this)(hi).yield) {
      hi *= 2;
      if (hi > 1e5)
        throw std::runtime_error("MSY bracket");
    }
    hi *= 2;
    auto slope = [&](double s) {
      double step = 1e-3 * (1 + s);
      if (s < 2 * step)
        return ((*this)(s + step).yield - (*this)(s).yield) / step;
      return (-(*this)(s + 2 * step).yield + 8 * (*this)(s + step).yield -
              8 * (*this)(s - step).yield + (*this)(s - 2 * step).yield) /
             (12 * step);
    };
    for (int i = 0; i < 60; ++i) {
      double m = (lo + hi) / 2;
      if (slope(m) > 0)
        lo = m;
      else
        hi = m;
    }
    return (*this)((lo + hi) / 2);
  }
};
struct ProjectionRow {
  int year;
  double ssb, recruitment, biomass, yield, annual_f;
};
inline std::vector<ProjectionRow> project(const Evaluation<double> &pop,
                                          const std::vector<double> &p,
                                          const Pattern &r, int years = 10) {
  if (years < 1 || years > 500)
    throw std::runtime_error("projection horizon");
  for (double f : r)
    if (f < 0 || !std::isfinite(f))
      throw std::runtime_error("projection F");
  State<double> n{};
  auto &last = pop.years.back();
  for (int a = 0; a < ages; ++a)
    n[a] = last.n[a] * std::exp(-last.z[a]);
  auto age = [&]() {
    n[32] += n[31];
    for (int a = 31; a > 0; --a)
      n[a] = n[a - 1];
    n[0] = 0;
  };
  age();
  const double r0 = std::exp(p[14]), h = p[15];
  std::vector<ProjectionRow> rows;
  for (int t = 0; t < years; ++t) {
    double ssb = 0, bio = 0, catch_total = 0, survive_m = 0, survive_z = 0;
    for (int a = 0; a < ages; ++a)
      ssb += n[a] * pop.bio.fecundity[a];
    double adjusted = ssb + .1;
    double rec = 4 * h * r0 * adjusted /
                 (pop.virgin_ssb * (1 - h) + (5 * h - 1) * adjusted);
    n[0] = rec;
    for (int a = 0; a < ages; ++a) {
      double z = pop.bio.m;
      for (int f = 0; f < fleets; ++f)
        z += r[f] * pop.selected[f][a];
      if (a >= 1)
        bio += n[a] * pop.bio.weight_begin[a];
      for (int f = 0; f < fleets; ++f)
        catch_total +=
            n[a] * r[f] * pop.selected_weight[f][a] * (1 - std::exp(-z)) / z;
      if (a >= 5 && a <= 30) {
        survive_m += n[a] * std::exp(-pop.bio.m);
        survive_z += n[a] * std::exp(-z);
      }
      n[a] *= std::exp(-z);
    }
    rows.push_back({2024 + t, ssb, rec, bio, catch_total,
                    std::log(survive_m / survive_z)});
    age();
  }
  return rows;
}
struct Management {
  FixedBiology biology;
  Evaluation<double> population;
  std::vector<std::pair<std::string, Equilibrium>> references;
  std::vector<std::pair<std::string, std::vector<ProjectionRow>>> scenarios;
  Management(const Data &d, const std::vector<double> &p)
      : biology(d), population(d, biology, p) {
    ReferencePoints ref(population, p);
    auto msy = ref.msy();
    references = {{"unfished", ref(0)},
                  {"Btgt40", ref.target(.4, true)},
                  {"SPR30", ref.target(.3, false)},
                  {"MSY", msy}};
    auto terminal = population.years.back().apical;
    for (double scale : {0., .5, 1., 1.5}) {
      auto r = terminal;
      for (auto &f : r)
        f *= scale;
      std::string name = scale == 0    ? "no_fishing"
                         : scale == .5 ? "half_2023_F"
                         : scale == 1  ? "2023_F"
                                       : "1.5x_2023_F";
      scenarios.push_back({name, project(population, p, r)});
    }
    scenarios.push_back(
        {"F_MSY_2018_mixture", project(population, p, ref.rates(msy.scale))});
    scenarios.push_back({"2018_F", project(population, p, ref.rates(1))});
  }
  std::vector<std::pair<std::string, double>> quantities() const {
    std::vector<std::pair<std::string, double>> v = {
        {"SSB_2023", population.years.back().ssb}};
    for (auto &ref : references) {
      v.push_back({ref.first + "_ssb", ref.second.ssb});
      v.push_back({ref.first + "_yield", ref.second.yield});
      v.push_back({ref.first + "_annual_f", ref.second.annual_f});
    }
    for (auto &s : scenarios)
      for (auto &r : s.second) {
        auto key = s.first + "_" + std::to_string(r.year);
        v.push_back({key + "_ssb", r.ssb});
        v.push_back({key + "_yield", r.yield});
      }
    return v;
  }
};
} // namespace uku
