#include "marlin/fit_io.hpp"
#include "marlin/management.hpp"
#include "marlin/model.hpp"
#include "refinement/point_io.hpp"
#include <Eigen/Dense>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
using Matrix = Eigen::MatrixXd;
Matrix read_cov(const std::string &path,
                const std::vector<std::string> &names) {
  std::ifstream f(path);
  std::string line;
  std::getline(f, line);
  std::string header = "parameter";
  for (auto &n : names)
    header += "," + n;
  if (line != header)
    throw std::runtime_error("covariance order");
  Matrix c(names.size(), names.size());
  for (size_t i = 0; i < names.size(); ++i) {
    if (!std::getline(f, line))
      throw std::runtime_error("covariance rows");
    std::stringstream s(line);
    std::string v;
    std::getline(s, v, ',');
    if (v != names[i])
      throw std::runtime_error("covariance row order");
    for (size_t j = 0; j < names.size(); ++j) {
      if (!std::getline(s, v, ','))
        throw std::runtime_error("covariance width");
      c(i, j) = std::stod(v);
    }
  }
  if (!c.allFinite())
    throw std::runtime_error("nonfinite covariance");
  return c;
}
double quantile(std::vector<double> v, double p) {
  std::sort(v.begin(), v.end());
  double i = p * (v.size() - 1);
  size_t j = size_t(i);
  return v[j] + (i - j) * (v[std::min(j + 1, v.size() - 1)] - v[j]);
}
struct Dynamics {
  marlin::State<double> initial, fec;
  std::array<marlin::State<double>, 4> survival, yield;
  double r0, h, b0, annual_f = 0;
  Dynamics(const marlin::Population<double> &pop, const std::vector<double> &p,
           const marlin::Pattern &rates)
      : initial(marlin::zero<double>()), fec(pop.biology.fecundity),
        r0(std::exp(p[13])), h(p[14]), b0(pop.virgin_ssb) {
    auto &last = pop.at(2022, 3);
    for (int a = 0; a < 11; ++a)
      initial[a] = last.beginning[a] * std::exp(-.25 * last.z[a]);
    age(initial);
    for (int s = 0; s < 4; ++s) {
      for (auto f : rates[s])
        annual_f += .25 * f;
      for (int a = 0; a < 11; ++a) {
        double z = pop.biology.mortality[s][a], yv = 0;
        for (int f = 0; f < 15; ++f) {
          z += rates[s][f] * pop.biology.selected[s][f][a];
          yv += rates[s][f] * pop.biology.selected_weight[s][f][a];
        }
        survival[s][a] = std::exp(-.25 * z);
        yield[s][a] = yv * marlin::exposure(z);
      }
    }
  }
  static void age(marlin::State<double> &n) {
    n[10] += n[9];
    for (int a = 9; a > 0; --a)
      n[a] = n[a - 1];
    n[0] = 0;
  }
  std::array<std::pair<double, double>, 10>
  simulate(const std::array<double, 10> &eps, double sigma) const {
    auto n = initial;
    std::array<std::pair<double, double>, 10> out;
    for (int t = 0; t < 10; ++t) {
      double ssb = 0;
      for (int a = 0; a < 11; ++a)
        ssb += n[a] * fec[a];
      double adjusted = ssb + .1;
      n[0] = 4 * h * r0 * adjusted / (b0 * (1 - h) + (5 * h - 1) * adjusted) *
             std::exp(sigma * eps[t] - .5 * sigma * sigma);
      double total = 0;
      for (int s = 0; s < 4; ++s)
        for (int a = 0; a < 11; ++a) {
          total += n[a] * yield[s][a];
          n[a] *= survival[s][a];
        }
      out[t] = {ssb, total};
      age(n);
    }
    return out;
  }
};
int main(int argc, char **argv) {
  try {
    if (argc < 4)
      throw std::runtime_error("Use forecast_uncertainty fit.csv "
                               "covariance.csv output_directory [draws]");
    std::string outdir = argv[3];
    std::filesystem::create_directories(outdir);
    int draws = argc > 4 ? std::stoi(argv[4]) : 20000;
    if (draws < 2000)
      throw std::runtime_error("at least 2000 predictive draws");
    marlin::Model model(marlin::fitted_data(argv[1]));
    auto x = argc > 5 ? refinement::coordinates(model, argv[5])
                      : model.initial_vector();
    auto p = model.decode(x);
    auto names = model.parameter_names_impl();
    auto cov = read_cov(argv[2], names);
    Eigen::LLT<Matrix> ch(cov);
    if (ch.info() != Eigen::Success)
      throw std::runtime_error("covariance factorization");
    marlin::Management central(model.data, p);
    auto values = central.quantities();
    Matrix coarse(x.size(), values.size()), fine(x.size(), values.size());
    for (int pass = 0; pass < 2; ++pass) {
      double step = pass == 0 ? 1e-6 : 5e-7;
      auto &j = pass == 0 ? coarse : fine;
      for (size_t k = 0; k < x.size(); ++k) {
        auto up = x, down = x;
        up[k] += step;
        down[k] -= step;
        auto a = marlin::Management(model.data, model.decode(up)).quantities(),
             b = marlin::Management(model.data, model.decode(down))
                     .quantities();
        for (size_t i = 0; i < values.size(); ++i)
          j(k, i) = (a[i].second - b[i].second) / (2 * step);
        if (k % 40 == 0)
          std::cout << (pass ? "fine" : "coarse") << " derivative " << k << '/'
                    << x.size() << std::endl;
      }
    }
    Matrix logjac = fine;
    double maxsechange = 0;
    std::ofstream parameter(outdir + "/local_uncertainty.csv");
    parameter << std::setprecision(17)
              << "quantity,estimate,se,lower95_log_delta,upper95_log_delta\n";
    for (size_t i = 0; i < values.size(); ++i) {
      double variance = (fine.col(i).transpose() * cov * fine.col(i))(0),
             cv = (coarse.col(i).transpose() * cov * coarse.col(i))(0);
      if (variance < 0 || cv < 0)
        throw std::runtime_error("negative derived variance");
      double se = std::sqrt(variance), sc = std::sqrt(cv),
             estimate = values[i].second;
      maxsechange = std::max(maxsechange, se > 1e-10 ? std::abs(sc / se - 1)
                                                     : std::abs(sc - se));
      double logs = estimate > 0 ? se / estimate : 0;
      parameter << values[i].first << ',' << estimate << ',' << se << ','
                << estimate * std::exp(-1.96 * logs) << ','
                << estimate * std::exp(1.96 * logs) << '\n';
      if (estimate > 0)
        logjac.col(i) /= estimate;
      else
        logjac.col(i).setZero();
    }
    if (maxsechange > .01)
      throw std::runtime_error("derived SE step sensitivity >1%");
    parameter.close();
    for (auto item : std::vector<std::pair<std::string, Matrix *>>{
             {"coarse", &coarse}, {"fine", &fine}}) {
      std::ofstream f(outdir + "/jacobian_" + item.first + ".csv");
      f << std::setprecision(17) << "parameter";
      for (auto &v : values)
        f << ',' << v.first;
      f << '\n';
      for (size_t k = 0; k < x.size(); ++k) {
        f << names[k];
        for (size_t i = 0; i < values.size(); ++i)
          f << ',' << (*item.second)(k, i);
        f << '\n';
      }
    }
    Matrix linear = logjac.transpose() * Matrix(ch.matrixL());
    std::map<std::string, int> quantity_index;
    for (size_t i = 0; i < values.size(); ++i)
      quantity_index[values[i].first] = int(i);
    marlin::Pattern terminal{};
    for (int s = 0; s < 4; ++s)
      terminal[s] = central.population.at(2022, s).apical;
    marlin::ReferencePoints ref(central.population, p);
    auto msyrates = ref.rates(ref.msy().scale);
    std::vector<Dynamics> dyn;
    for (double scale : {0., .5, 1., 1.5}) {
      auto r = terminal;
      for (auto &s : r)
        for (auto &f : s)
          f *= scale;
      dyn.emplace_back(central.population, p, r);
    }
    dyn.emplace_back(central.population, p, msyrates);
    std::array<double, 10> zero{};
    for (size_t s = 0; s < dyn.size(); ++s) {
      auto path = dyn[s].simulate(zero, 0);
      for (int t = 0; t < 10; ++t) {
        auto &expected = central.scenarios[s].second[t];
        if (std::abs(path[t].first - expected.ssb) > 1e-8 ||
            std::abs(path[t].second - expected.yield) > 1e-8)
          throw std::runtime_error("sigma-zero deterministic replay failed");
      }
    }
    struct Samples {
      std::vector<double> ssb, yield, combined_ssb, combined_yield;
    };
    std::vector<Samples> samples(50);
    for (auto &s : samples) {
      s.ssb.reserve(draws);
      s.yield.reserve(draws);
      s.combined_ssb.reserve(draws);
      s.combined_yield.reserve(draws);
    }
    std::mt19937 rng_process(20261202), rng_parameter(20261203);
    std::normal_distribution<double> normal_process, normal_parameter;
    double shocksum = 0;
    Eigen::VectorXd eta_sum = Eigen::VectorXd::Zero(values.size()),
                    eta_square = eta_sum;
    for (int draw = 0; draw < draws; ++draw) {
      std::array<double, 10> eps;
      for (auto &e : eps) {
        e = normal_process(rng_process);
        shocksum += std::exp(p[15] * e - .5 * p[15] * p[15]);
      }
      Eigen::VectorXd standard(x.size());
      for (int i = 0; i < standard.size(); ++i)
        standard[i] = normal_parameter(rng_parameter);
      Eigen::VectorXd eta = linear * standard;
      eta_sum += eta;
      eta_square += eta.cwiseProduct(eta);
      for (size_t s = 0; s < dyn.size(); ++s) {
        auto path = dyn[s].simulate(eps, p[15]);
        for (int t = 0; t < 10; ++t) {
          auto &sample = samples[s * 10 + t];
          auto key =
              central.scenarios[s].first + "_" + std::to_string(2023 + t);
          sample.ssb.push_back(path[t].first);
          sample.yield.push_back(path[t].second);
          sample.combined_ssb.push_back(
              path[t].first * std::exp(eta[quantity_index.at(key + "_ssb")]));
          sample.combined_yield.push_back(
              path[t].second *
              std::exp(eta[quantity_index.at(key + "_yield")]));
        }
      }
    }
    double maxsplit = 0, maxnormal = 0;
    for (int i = 0; i < linear.rows(); ++i) {
      double sd = linear.row(i).norm(),
             variance = eta_square[i] / draws - std::pow(eta_sum[i] / draws, 2);
      if (sd > 1e-8)
        maxnormal = std::max(maxnormal, std::abs(std::sqrt(variance) / sd - 1));
    }
    std::ofstream predictions(outdir + "/predictive_projections.csv");
    predictions << std::setprecision(17)
                << "scenario,year,quantity,deterministic,process_median,"
                   "process_q025,process_q975,approx_combined_median,approx_"
                   "combined_q025,approx_combined_q975\n";
    for (size_t s = 0; s < dyn.size(); ++s)
      for (int t = 0; t < 10; ++t) {
        auto &sample = samples[s * 10 + t];
        for (int k = 0; k < 2; ++k) {
          auto &process = k ? sample.yield : sample.ssb;
          auto &combined = k ? sample.combined_yield : sample.combined_ssb;
          double estimate = k ? central.scenarios[s].second[t].yield
                              : central.scenarios[s].second[t].ssb;
          for (auto *v : {&process, &combined})
            for (double prob : {.025, .5, .975}) {
              std::vector<double> a(v->begin(), v->begin() + draws / 2),
                  b(v->begin() + draws / 2, v->end());
              double qa = quantile(a, prob), qb = quantile(b, prob);
              if (std::max(qa, qb) > 1e-8)
                maxsplit =
                    std::max(maxsplit, std::abs(qa - qb) / std::max(qa, qb));
            }
          predictions << central.scenarios[s].first << ',' << t + 2023 << ','
                      << (k ? "yield" : "ssb") << ',' << estimate << ','
                      << quantile(process, .5) << ',' << quantile(process, .025)
                      << ',' << quantile(process, .975) << ','
                      << quantile(combined, .5) << ','
                      << quantile(combined, .025) << ','
                      << quantile(combined, .975) << '\n';
        }
      }
    double shockmean = shocksum / (draws * 10);
    bool accepted =
        maxsplit < .05 && maxnormal < .05 && std::abs(shockmean - 1) < .005;
    std::ofstream report(outdir + "/uncertainty_summary.json");
    report
        << std::setprecision(17)
        << "{\"accepted\":" << (accepted ? "true" : "false")
        << ",\"draws\":" << draws << ",\"sigmaR\":" << p[15]
        << ",\"process_seed\":20261202,\"parameter_seed\":20261203,\"maximum_"
           "derived_se_step_change\":"
        << maxsechange << ",\"maximum_split_quantile_change\":" << maxsplit
        << ",\"maximum_parameter_sd_monte_carlo_error\":" << maxnormal
        << ",\"mean_recruitment_multiplier\":" << shockmean
        << ",\"combined_method\":\"first_order_log_parameter_effect_plus_"
           "nonlinear_process_simulation_no_parameter_process_interaction\"}\n";
    std::cout << "Forecast checks: accepted=" << accepted
              << " split=" << maxsplit << " normal=" << maxnormal
              << " shockmean=" << shockmean << std::endl;
    return accepted ? 0 : 2;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
