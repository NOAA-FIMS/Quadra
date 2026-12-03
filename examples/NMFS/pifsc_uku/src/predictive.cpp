#include "extensions/fit_io.hpp"
#include "extensions/management.hpp"
#include <Eigen/Dense>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
double quantile(std::vector<double> v, double p) {
  std::sort(v.begin(), v.end());
  double k = p * (v.size() - 1);
  size_t i = size_t(k);
  return v[i] + (k - i) * (v[std::min(i + 1, v.size() - 1)] - v[i]);
}
struct Dynamics {
  uku::State<double> initial{}, survival{}, yield{}, fec{};
  double r0, h, b0;
  Dynamics(const uku::Evaluation<double> &pop, const std::vector<double> &p,
           const uku::Pattern &r)
      : fec(pop.bio.fecundity), r0(std::exp(p[14])), h(p[15]),
        b0(pop.virgin_ssb) {
    auto &last = pop.years.back();
    for (int a = 0; a < 33; ++a) {
      initial[a] = last.n[a] * std::exp(-last.z[a]);
      double z = pop.bio.m, y = 0;
      for (int f = 0; f < 7; ++f) {
        z += r[f] * pop.selected[f][a];
        y += r[f] * pop.selected_weight[f][a];
      }
      survival[a] = std::exp(-z);
      yield[a] = y * (1 - std::exp(-z)) / z;
    }
    age(initial);
  }
  static void age(uku::State<double> &n) {
    n[32] += n[31];
    for (int a = 31; a > 0; --a)
      n[a] = n[a - 1];
    n[0] = 0;
  }
  std::array<std::pair<double, double>, 10>
  simulate(const std::array<double, 10> &eps, double sigma) const {
    auto n = initial;
    std::array<std::pair<double, double>, 10> out;
    for (int t = 0; t < 10; ++t) {
      double ssb = 0, total = 0;
      for (int a = 0; a < 33; ++a)
        ssb += n[a] * fec[a];
      double s = ssb + .1;
      n[0] = 4 * h * r0 * s / (b0 * (1 - h) + (5 * h - 1) * s) *
             std::exp(sigma * eps[t] - .5 * sigma * sigma);
      for (int a = 0; a < 33; ++a) {
        total += n[a] * yield[a];
        n[a] *= survival[a];
      }
      out[t] = {ssb, total};
      age(n);
    }
    return out;
  }
};
int main() {
  try {
    const std::string dir = "build/extensions";
    const int draws = 20000;
    uku::Model model(
        uku::fitted_data("reference/validation/fitted_parameters.csv"));
    auto p = model.decode(model.initial_vector());
    uku::Management management(model.data, p);
    auto values = management.quantities();
    auto names = model.parameter_names_impl();
    std::ifstream in(dir + "/log_quantity_factor.csv");
    std::string line, header = "quantity";
    for (auto &n : names)
      header += "," + n;
    std::getline(in, line);
    if (line != header)
      throw std::runtime_error("parameter factor header");
    Eigen::MatrixXd factor(values.size(), names.size());
    std::map<std::string, int> index;
    for (size_t i = 0; i < values.size(); ++i) {
      if (!std::getline(in, line))
        throw std::runtime_error("factor rows");
      std::stringstream s(line);
      std::string cell;
      std::getline(s, cell, ',');
      if (cell != values[i].first)
        throw std::runtime_error("factor row order");
      index[cell] = int(i);
      for (size_t j = 0; j < names.size(); ++j) {
        if (!std::getline(s, cell, ','))
          throw std::runtime_error("factor width");
        factor(i, j) = std::stod(cell);
      }
      if (std::getline(s, cell, ','))
        throw std::runtime_error("extra factor column");
    }
    if (std::getline(in, line) || !factor.allFinite())
      throw std::runtime_error("invalid factor");
    auto terminal = management.population.years.back().apical;
    std::vector<Dynamics> dyn;
    for (double scale : {0., .5, 1., 1.5}) {
      auto r = terminal;
      for (auto &f : r)
        f *= scale;
      dyn.emplace_back(management.population, p, r);
    }
    uku::ReferencePoints refs(management.population, p);
    dyn.emplace_back(management.population, p, refs.rates(refs.msy().scale));
    dyn.emplace_back(management.population, p, refs.rates(1));
    std::array<double, 10> zero{};
    for (size_t s = 0; s < dyn.size(); ++s) {
      auto v = dyn[s].simulate(zero, 0);
      for (int t = 0; t < 10; ++t)
        if (std::abs(v[t].first - management.scenarios[s].second[t].ssb) >
                1e-8 ||
            std::abs(v[t].second - management.scenarios[s].second[t].yield) >
                1e-8)
          throw std::runtime_error("zero-process replay");
    }
    struct Samples {
      std::vector<double> ssb, yield, combined_ssb, combined_yield;
    };
    std::vector<Samples> samples(60);
    std::mt19937 process(20261203), parameters(20261204);
    std::normal_distribution<double> pn, qn;
    double multiplier_sum = 0;
    Eigen::VectorXd esum = Eigen::VectorXd::Zero(values.size()), esquare = esum;
    for (int draw = 0; draw < draws; ++draw) {
      std::array<double, 10> eps;
      for (auto &e : eps) {
        e = pn(process);
        multiplier_sum += std::exp(p[16] * e - .5 * p[16] * p[16]);
      }
      Eigen::VectorXd z(names.size());
      for (int i = 0; i < z.size(); ++i)
        z[i] = qn(parameters);
      Eigen::VectorXd eta = factor * z;
      esum += eta;
      esquare += eta.cwiseProduct(eta);
      for (size_t s = 0; s < dyn.size(); ++s) {
        auto path = dyn[s].simulate(eps, p[16]);
        for (int t = 0; t < 10; ++t) {
          auto &v = samples[s * 10 + t];
          auto key =
              management.scenarios[s].first + "_" + std::to_string(t + 2024);
          double ssb = path[t].first, yield = path[t].second,
                 cs = ssb * std::exp(eta[index.at(key + "_ssb")]),
                 cy = yield * std::exp(eta[index.at(key + "_yield")]);
          if (!std::isfinite(ssb) || !std::isfinite(yield) ||
              !std::isfinite(cs) || !std::isfinite(cy))
            throw std::runtime_error("nonfinite predictive path");
          v.ssb.push_back(ssb);
          v.yield.push_back(yield);
          v.combined_ssb.push_back(cs);
          v.combined_yield.push_back(cy);
        }
      }
    }
    double maxsplit = 0, maxsd = 0;
    for (int i = 0; i < factor.rows(); ++i) {
      double sd = factor.row(i).norm(),
             v = esquare[i] / draws - std::pow(esum[i] / draws, 2);
      if (sd > 1e-8)
        maxsd = std::max(maxsd, std::abs(std::sqrt(v) / sd - 1));
    }
    std::ofstream out(dir + "/predictive_projections.csv");
    out << std::setprecision(17)
        << "scenario,year,quantity,deterministic,process_median,process_q025,"
           "process_q975,approx_combined_median,approx_combined_q025,approx_"
           "combined_q975\n";
    for (size_t s = 0; s < dyn.size(); ++s)
      for (int t = 0; t < 10; ++t) {
        auto &v = samples[s * 10 + t];
        for (int k = 0; k < 2; ++k) {
          auto &a = k ? v.yield : v.ssb;
          auto &b = k ? v.combined_yield : v.combined_ssb;
          for (auto *z : {&a, &b})
            for (double q : {.025, .5, .975}) {
              std::vector<double> first(z->begin(), z->begin() + draws / 2),
                  second(z->begin() + draws / 2, z->end());
              double x = quantile(first, q), y = quantile(second, q);
              if (std::max(x, y) > 1e-8)
                maxsplit = std::max(maxsplit, std::abs(x - y) / std::max(x, y));
            }
          double deterministic = k ? management.scenarios[s].second[t].yield
                                   : management.scenarios[s].second[t].ssb;
          out << management.scenarios[s].first << ',' << 2024 + t << ','
              << (k ? "yield" : "ssb") << ',' << deterministic << ','
              << quantile(a, .5) << ',' << quantile(a, .025) << ','
              << quantile(a, .975) << ',' << quantile(b, .5) << ','
              << quantile(b, .025) << ',' << quantile(b, .975) << '\n';
        }
      }
    double mean = multiplier_sum / (draws * 10);
    bool accepted = maxsplit < .05 && maxsd < .05 && std::abs(mean - 1) < .005;
    std::ofstream summary(dir + "/predictive_summary.json");
    summary << std::setprecision(17)
            << "{\"accepted\":" << (accepted ? "true" : "false")
            << ",\"draws\":" << draws << ",\"sigmaR\":" << p[16]
            << ",\"maximum_split_quantile_change\":" << maxsplit
            << ",\"maximum_parameter_sd_error\":" << maxsd
            << ",\"mean_recruitment_multiplier\":" << mean
            << ",\"process_seed\":20261203,\"parameter_seed\":20261204,"
               "\"combined_method\":\"first_order_log_parameter_effect_plus_"
               "nonlinear_process_no_interactions\"}\n";
    std::cout << "Predictive checks accepted=" << accepted
              << " split=" << maxsplit << " sd=" << maxsd << " mean=" << mean
              << '\n';
    return accepted ? 0 : 2;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
