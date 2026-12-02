#include "core/autodiff/model_gradient.hpp"
#include "core/optimizer.hpp"
#include "marlin/fit_io.hpp"
#include "marlin/management.hpp"
#include "marlin/model.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <random>
#include <sstream>
DECLARE_ADGRAPH();
struct LocalModel : quadra::QuadraModel<LocalModel> {
  const marlin::Model &model;
  std::vector<double> center;
  Eigen::MatrixXd factor;
  LocalModel(const marlin::Model &m, std::vector<double> c, Eigen::MatrixXd f)
      : model(m), center(std::move(c)), factor(std::move(f)) {}
  std::vector<std::string> parameter_names_impl() const {
    return model.parameter_names_impl();
  }
  template <class T> std::vector<T> original(const std::vector<T> &z) const {
    std::vector<T> x;
    for (size_t i = 0; i < z.size(); ++i) {
      T v = T(center[i]);
      for (size_t j = 0; j < z.size(); ++j)
        if (factor(i, j) != 0)
          v += T(factor(i, j)) * z[j];
      x.push_back(v);
    }
    return x;
  }
  template <class T> T operator()(const std::vector<T> &z) const {
    return model(original(z));
  }
  template <class T>
  T evaluate_impl(const std::vector<T> &z, quadra::ModelReportContext &) const {
    return (*this)(z);
  }
};
int main(int argc, char **argv) {
  try {
    if (argc < 2)
      throw std::runtime_error("Use local_start seed [maximum_iterations]");
    bool check_only = argc > 2 && std::string(argv[2]) == "check";
    int seed = std::stoi(argv[1]),
        maximum = argc > 2 && !check_only ? std::stoi(argv[2]) : 1200;
    if (maximum < 1)
      throw std::runtime_error("positive iteration budget required");
    marlin::Model model(marlin::fitted_data());
    auto center = model.initial_vector();
    auto names = model.parameter_names_impl();
    std::ifstream in("build/coordinate_covariance.csv");
    std::string line;
    std::getline(in, line);
    std::string header = "parameter";
    for (auto &n : names)
      header += "," + n;
    if (line != header)
      throw std::runtime_error("covariance header/order");
    Eigen::MatrixXd cov(names.size(), names.size());
    for (size_t i = 0; i < names.size(); ++i) {
      if (!std::getline(in, line))
        throw std::runtime_error("covariance rows");
      std::stringstream ss(line);
      std::string cell;
      std::getline(ss, cell, ',');
      if (cell != names[i])
        throw std::runtime_error("covariance row order");
      for (size_t j = 0; j < names.size(); ++j) {
        if (!std::getline(ss, cell, ','))
          throw std::runtime_error("covariance width");
        cov(i, j) = std::stod(cell);
      }
    }
    Eigen::LLT<Eigen::MatrixXd> ch(cov);
    if (ch.info() != Eigen::Success)
      throw std::runtime_error("covariance Cholesky");
    LocalModel scaled(model, center, ch.matrixL());
    std::mt19937 rng(seed);
    std::normal_distribution<double> normal(0, .05);
    quadra::ParameterVector pars;
    std::vector<double> z;
    for (auto &name : names) {
      double v = normal(rng);
      z.push_back(v);
      pars.add(quadra::Parameter(name, v));
    }
    const double baseline = model(center), initial = model(scaled.original(z));
    std::cout << std::setprecision(17) << "Seed " << seed << " starts at "
              << initial << std::endl;
    auto transformed_gradient = quadra::evaluate_gradient(scaled, z);
    auto direct_gradient = quadra::evaluate_gradient(model, scaled.original(z));
    Eigen::VectorXd original_g = Eigen::Map<Eigen::VectorXd>(
        direct_gradient.gradient_m.data(), direct_gradient.gradient_m.size());
    Eigen::VectorXd transformed_g =
        Eigen::Map<Eigen::VectorXd>(transformed_gradient.gradient_m.data(),
                                    transformed_gradient.gradient_m.size());
    const double chain_error =
        (transformed_g - scaled.factor.transpose() * original_g).norm();
    if (chain_error > 1e-7 * (1 + transformed_g.norm()) ||
        std::abs(transformed_gradient.objective_value_m -
                 direct_gradient.objective_value_m) > 1e-8)
      throw std::runtime_error("rescaling value/gradient chain rule failed");
    std::cout << "Rescaling chain-rule error " << chain_error << std::endl;
    if (check_only)
      return 0;
    // Retain more history for the narrow, correlated selectivity directions.
    // The likelihood and its Quadra AD gradients are unchanged.
    quadra::LBFGSObjective<LocalModel> fun(scaled, pars,
                                           quadra::build_fixed_index(pars), {},
                                           quadra::default_laplace_options());
    fun.epsilon = 1e-5;
    fun.print_every = 25;
    LBFGSpp::LBFGSParam<double> options;
    options.m = 100;
    options.max_iterations = maximum;
    options.max_linesearch = 100;
    options.epsilon = 1e-5;
    options.epsilon_rel = 0;
    LBFGSpp::LBFGSSolver<double> solver(options);
    Eigen::VectorXd work = Eigen::Map<Eigen::VectorXd>(z.data(), z.size());
    double value = initial;
    try {
      solver.minimize(fun, work, value);
    } catch (const quadra::LBFGSConvergedByGradient &) {
    } catch (const std::exception &error) {
      std::cout << "Optimizer stop: " << error.what() << std::endl;
    }
    if (!fun.best_available)
      throw std::runtime_error("no finite alternate point");
    auto selected = fun.has_best_converged ? fun.best_converged_x : fun.best_x;
    quadra::OptResult fit;
    fit.par.assign(selected.data(), selected.data() + selected.size());
    fit.iterations = fun.iter;
    fit.converged = fun.has_best_converged;
    auto point = scaled.original(fit.par);
    auto fresh = quadra::evaluate_gradient(scaled, fit.par),
         original = quadra::evaluate_gradient(model, point);
    bool accepted = fit.converged && std::isfinite(fresh.gradient_norm_m) &&
                    fresh.gradient_norm_m < 1e-5;
    bool agrees = std::abs(original.objective_value_m - baseline) < 1e-4;
    std::filesystem::create_directories("build/starts");
    const auto prefix = "build/starts/seed" + std::to_string(seed);
    std::ofstream report(prefix + "_summary.csv");
    report << std::setprecision(17)
           << "seed,start_objective,final_objective,scaled_gradient_norm,"
              "original_gradient_norm,iterations,accepted,agrees_with_"
              "reference,objective_difference\n"
           << seed << ',' << initial << ',' << original.objective_value_m << ','
           << fresh.gradient_norm_m << ',' << original.gradient_norm_m << ','
           << fit.iterations << ',' << accepted << ',' << agrees << ','
           << original.objective_value_m - baseline << '\n';
    auto native = model.decode(point);
    marlin::Likelihood<double> likelihood(model.data, native);
    native[2507] = likelihood.log_q;
    std::ofstream parameters(prefix + "_parameters.csv");
    parameters << std::setprecision(17) << "parameter,value\n";
    for (size_t i = 0; i < native.size(); ++i)
      parameters << model.data.parameters[i].name << ',' << native[i] << '\n';
    auto values = marlin::Management(model.data, native).quantities();
    std::ofstream derived(prefix + "_management.csv");
    derived << std::setprecision(17) << "quantity,estimate\n";
    for (auto &kv : values)
      derived << kv.first << ',' << kv.second << '\n';
    std::cout << std::setprecision(17) << "Seed " << seed
              << " converged=" << accepted
              << " objective=" << original.objective_value_m
              << " agreement=" << agrees << std::endl;
    return accepted ? 0 : 2;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
