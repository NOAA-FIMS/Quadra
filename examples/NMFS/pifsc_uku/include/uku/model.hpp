#pragma once
#include "core/model/quadra_model.hpp"
#include "data.hpp"
#include "model/parameter.hpp"
#include <algorithm>
#include <numeric>
namespace uku {
template <class T> T logistic(const T &x) {
  using std::exp;
  if (x < 0) {
    T e = exp(x);
    return e / (T(1) + e);
  }
  return T(1) / (T(1) + exp(-x));
}
inline double cdf(double x) {
  bool neg = x < 0;
  double a = std::abs(x), t = 1 / (1 + .2316419 * a);
  double tail =
      .3989422804 * std::exp(-a * a / 2) * t *
      (.319381530 +
       t * (-.356563782 +
            t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))));
  return neg ? tail : 1 - tail;
}
inline double bias(int y) {
  if (y <= 1932.6 || y >= 2012.3)
    return 0;
  if (y < 1982)
    return .5241 * (y - 1932.6) / (1982 - 1932.6);
  if (y <= 1987.5)
    return .5241;
  return .5241 * (2012.3 - y) / (2012.3 - 1987.5);
}
struct FixedBiology {
  std::array<std::array<double, bins>, ages> beginning{}, midpoint{};
  State<double> length_begin{}, length_mid{}, weight_begin{}, weight_mid{},
      fecundity{};
  std::array<double, bins> weight{}, maturity{};
  std::array<std::array<double, 32>, bins> transition{};
  double m, sex_fraction;
  FixedBiology(const Data &d) {
    auto p = [&](int i) { return d.parameters[i].value; };
    m = p(0);
    sex_fraction = p(13);
    const double e = std::exp(-p(3) * 29), linf = (p(2) - p(1) * e) / (1 - e);
    auto mean = [&](int age, double time) {
      if (age + time < 3)
        return 1 + (p(1) - 1) * (age + time) / 3;
      double january = linf + (p(1) - linf) * std::exp(-p(3) * (age - 3));
      if (age == 32) {
        double total = 0, den = 0;
        for (int j = 0; j <= 32; ++j) {
          double w = std::exp(-.2 * j);
          total += w * (january + (linf - january) * j / 32.);
          den += w;
        }
        january = total / den;
      }
      return linf + (january - linf) * std::exp(-p(3) * time);
    };
    auto wt = [&](double length) { return p(6) * std::pow(length, p(7)); };
    for (int b = 0; b < bins; ++b) {
      weight[b] = wt(1.5 + b);
      maturity[b] = logistic(-p(9) * (1.5 + b - p(8)));
      const double lo = wt(1 + b), hi = wt(2 + b);
      if (hi < d.weight_bins[0])
        continue; // SS3 omits population bins wholly below the first observed
                  // weight bin.
      for (int k = 0; k < 32; ++k) {
        double left = k == 0 ? lo : std::max(lo, d.weight_bins[k]),
               right = k == 31 ? hi : std::min(hi, d.weight_bins[k + 1]);
        transition[b][k] = std::max(0., right - left) / (hi - lo);
      }
    }
    for (int a = 0; a < ages; ++a)
      for (int sub = 0; sub < 2; ++sub) {
        double l = mean(a, sub * .5), sd = p(4) * l, prev = 0;
        auto &key = sub ? midpoint[a] : beginning[a];
        for (int b = 0; b < bins - 1; ++b) {
          double next = cdf((2 + b - l) / sd);
          key[b] = next - prev;
          prev = next;
        }
        key[bins - 1] = 1 - prev;
        double w = 0, fec = 0;
        for (int b = 0; b < bins; ++b) {
          w += key[b] * weight[b];
          fec += key[b] * maturity[b] * weight[b] * (p(10) + p(11) * weight[b]);
        }
        if (sub) {
          length_mid[a] = l;
          weight_mid[a] = w;
        } else {
          length_begin[a] = l;
          weight_begin[a] = w;
          fecundity[a] = a >= 2 ? fec * sex_fraction : 0;
        }
      }
  }
};
template <class T> struct Year {
  State<T> n{}, z{};
  std::array<T, fleets> apical{}, catch_bio{}, vulnerable_bio{},
      vulnerable_num{};
  T ssb = T(0), biomass = T(0), recruitment = T(0);
};
template <class T> struct Evaluation {
  const Data &data;
  const FixedBiology &bio;
  std::array<std::array<T, bins>, fleets> selection;
  std::array<State<T>, fleets> selected{}, selected_weight{};
  std::array<std::array<T, 32>, ages> weight_at_age{};
  std::vector<Year<T>> years;
  State<T> virgin{}, initial{};
  std::map<std::string, T> components;
  std::vector<T> index_predictions, weight_predictions;
  T virgin_ssb = T(0), initial_ssb = T(0), equilibrium_catch = T(0),
    total = T(0);
  Evaluation(const Data &d, const FixedBiology &b, const std::vector<T> &p)
      : data(d), bio(b) {
    using std::exp;
    using std::log;
    for (int f = 0; f < fleets; ++f) {
      if (f == 1)
        selection[f] = selection[0];
      else if (f == 6)
        selection[f] = selection[3];
      else
        for (int k = 0; k < bins; ++k)
          selection[f][k] = logistic(
              T(std::log(19)) * (T(k + 1.5) - p[482 + f * 2]) / p[483 + f * 2]);
      for (int a = 0; a < ages; ++a) {
        selected[f][a] = T(0);
        selected_weight[f][a] = T(0);
        for (int k = 0; k < bins; ++k) {
          T s = T(bio.midpoint[a][k]) * selection[f][k];
          selected[f][a] += s;
          selected_weight[f][a] += s * T(bio.weight[k]);
        }
      }
    }
    const T r0 = exp(p[14]), h = p[15], sigma = p[16];
    for (int a = 0; a < ages; ++a) {
      for (auto &v : weight_at_age[a])
        v = T(0);
      for (int k = 0; k < bins; ++k)
        for (int j = 0; j < 32; ++j)
          if (bio.transition[k][j] > 0)
            weight_at_age[a][j] +=
                T(bio.midpoint[a][k] * bio.transition[k][j]) * selection[0][k];
    }
    virgin[0] = r0;
    initial[0] = r0 * exp(p[17]);
    State<T> init_z{};
    for (int a = 0; a < ages; ++a)
      init_z[a] = T(bio.m) + p[106] * selected[0][a];
    for (int a = 1; a < ages; ++a) {
      virgin[a] = virgin[a - 1] * T(std::exp(-bio.m));
      initial[a] = initial[a - 1] * exp(-init_z[a - 1]);
    }
    virgin[32] /= T(1 - std::exp(-bio.m));
    initial[32] /= T(1) - exp(-init_z[32]);
    for (int a = 0; a < ages; ++a) {
      virgin_ssb += virgin[a] * T(bio.fecundity[a]);
      initial_ssb += initial[a] * T(bio.fecundity[a]);
      equilibrium_catch += initial[a] * p[106] * selected_weight[0][a] *
                           (T(1) - exp(-init_z[a])) / init_z[a];
    }
    auto n = initial;
    for (int a = 1; a <= 10; ++a)
      n[a] *= exp(p[29 - a] - T(.5 * bias(1948 - a)) * sigma * sigma);
    for (int y = 1948; y <= 2023; ++y) {
      Year<T> out;
      for (int a = 0; a < ages; ++a)
        out.ssb += n[a] * T(bio.fecundity[a]);
      const T ssb = out.ssb + T(.1),
              expected = T(4) * h * r0 * ssb /
                         (virgin_ssb * (T(1) - h) + ssb * (T(5) * h - T(1)));
      n[0] = expected * exp(p[29 + y - 1948] - T(.5 * bias(y)) * sigma * sigma);
      out.n = n;
      out.recruitment = n[0];
      for (int f = 0; f < fleets; ++f) {
        auto i = d.f_parameters.find({y, f});
        out.apical[f] = i == d.f_parameters.end() ? T(0) : p[i->second];
        out.catch_bio[f] = out.vulnerable_bio[f] = out.vulnerable_num[f] = T(0);
      }
      for (int a = 0; a < ages; ++a) {
        out.z[a] = T(bio.m);
        for (int f = 0; f < fleets; ++f)
          out.z[a] += out.apical[f] * selected[f][a];
        T exposure = (T(1) - exp(-out.z[a])) / out.z[a];
        if (a >= 1)
          out.biomass += n[a] * T(bio.weight_begin[a]);
        for (int f = 0; f < fleets; ++f) {
          T available = n[a] * exposure;
          out.vulnerable_num[f] += available * selected[f][a];
          out.vulnerable_bio[f] += available * selected_weight[f][a];
        }
        n[a] *= exp(-out.z[a]);
      }
      for (int f = 0; f < fleets; ++f)
        out.catch_bio[f] = out.apical[f] * out.vulnerable_bio[f];
      years.push_back(std::move(out));
      n[32] += n[31];
      for (int a = 31; a > 0; --a)
        n[a] = n[a - 1];
      n[0] = T(0);
    }
    for (auto name : {"Catch", "Equil_catch", "Survey", "SizeFreq",
                      "Recruitment", "Forecast_Recruitment", "Parm_softbounds"})
      components[name] = T(0);
    for (auto &c : d.catches)
      if (c[3] > 0) {
        T predicted =
            c[0] == -999
                ? equilibrium_catch
                : years.at(int(c[0]) - 1948).catch_bio.at(int(c[2]) - 1);
        T residual =
            (T(std::log(1.1 * c[3])) - log(predicted + T(.1 * c[3]))) / T(c[4]);
        components[c[0] == -999 ? "Equil_catch" : "Catch"] +=
            T(.5) * residual * residual;
      }
    for (auto &r : d.indices) {
      int f = int(r[2]) - 1, q = f == 6 ? 481 : 477 + f;
      const auto &yr = years.at(int(std::abs(r[0])) - 1948);
      T abundance = f == 6 ? yr.vulnerable_num[f] : yr.vulnerable_bio[f];
      T prediction = abundance * exp(p[q]);
      index_predictions.push_back(prediction);
      double se = r[4] + .1;
      T residual = (T(std::log(r[3])) - log(prediction)) / T(se);
      if (r[0] > 0)
        components["Survey"] += T(.5) * residual * residual + T(std::log(se));
    }
    for (auto &r : d.weights) {
      const auto &yr = years.at(int(r[1]) - 1948);
      std::array<T, 32> pred{};
      for (auto &v : pred)
        v = T(0);
      for (int a = 0; a < ages; ++a) {
        T available = yr.n[a] * (T(1) - exp(-yr.z[a])) / yr.z[a];
        for (int j = 0; j < 32; ++j)
          pred[j] += available * weight_at_age[a][j];
      }
      T sum = T(0);
      double osum = 0;
      for (int j = 0; j < 32; ++j) {
        sum += pred[j];
        osum += r[7 + j];
      }
      for (int j = 0; j < 32; ++j) {
        T prob = (pred[j] / sum + T(1e-9)) / T(1 + 32e-9);
        double obs = (r[7 + j] / osum + 1e-9) / (1 + 32e-9);
        weight_predictions.push_back(prob);
        components["SizeFreq"] +=
            T(r[6] * obs) * (T(std::log(obs)) - log(prob));
      }
    }
    double biassum = 0;
    for (int y = 1938; y <= 2022; ++y)
      biassum += bias(y);
    components["Recruitment"] = T(biassum) * log(sigma);
    for (int i = 19; i <= 103; ++i)
      components["Recruitment"] += p[i] * p[i] / (T(2) * sigma * sigma);
    components["Forecast_Recruitment"] =
        (p[104] * p[104] + p[105] * p[105]) / (T(2) * sigma * sigma);
    for (int i = 482; i < 496; ++i)
      if (d.parameters[i].phase > 0) {
        auto &sp = d.parameters[i];
        double w = sp.upper - sp.lower,
               mu = -.001 * (std::log(w * .5) + std::log(.5));
        components["Parm_softbounds"] -=
            T(mu) + T(.001) * log(p[i] - T(sp.lower) + T(.0001)) +
            T(.001) * log(T(1) - (p[i] - T(sp.lower) - T(.0001)) / T(w));
      }
    for (auto &v : components)
      total += v.second;
  }
};
class Model : public quadra::QuadraModel<Model> {
public:
  Data data;
  FixedBiology biology;
  std::vector<int> free;
  explicit Model(Data d) : data(std::move(d)), biology(data) {
    for (int i = 0; i < 496; ++i)
      if (data.parameters[i].phase > 0 && i != 103)
        free.push_back(i);
    if (free.size() != 465)
      throw std::runtime_error("independent count");
  }
  std::vector<std::string> parameter_names_impl() const {
    std::vector<std::string> v;
    for (int i : free)
      v.push_back(data.parameters[i].name);
    return v;
  }
  std::vector<double> initial_vector() const {
    std::vector<double> x;
    for (int i : free) {
      auto &p = data.parameters[i];
      if (!(p.value > p.lower && p.value < p.upper))
        throw std::runtime_error("boundary start");
      x.push_back(std::log((p.value - p.lower) / (p.upper - p.value)));
    }
    return x;
  }
  quadra::ParameterVector initial_parameters() const {
    quadra::ParameterVector out;
    auto x = initial_vector();
    for (size_t j = 0; j < x.size(); ++j)
      out.add(quadra::Parameter(data.parameters[free[j]].name, x[j]));
    return out;
  }
  template <class T> std::vector<T> decode(const std::vector<T> &x) const {
    if (x.size() != free.size())
      throw std::runtime_error("coordinate count");
    std::vector<T> p;
    for (auto &s : data.parameters)
      p.push_back(T(s.value));
    for (size_t j = 0; j < x.size(); ++j) {
      auto &s = data.parameters[free[j]];
      p[free[j]] = T(s.lower) + T(s.upper - s.lower) * logistic(x[j]);
    }
    p[103] = T(0);
    for (int i = 29; i < 103; ++i)
      p[103] -= p[i];
    if (p[103] < -10 || p[103] > 10)
      throw std::runtime_error("dependent recruitment bound");
    return p;
  }
  template <class T> T operator()(const std::vector<T> &x) const {
    return Evaluation<T>(data, biology, decode(x)).total;
  }
  template <class T>
  T evaluate_impl(const std::vector<T> &x, quadra::ModelReportContext &) const {
    return (*this)(x);
  }
};
} // namespace uku
