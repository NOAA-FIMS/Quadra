#include "core/autodiff/model_gradient.hpp"
#include "include/quadra/sampling.hpp"
#include "model.hpp"
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <sstream>
DECLARE_ADGRAPH();
struct Posterior {
  Deep7 model;
  template <class T> T operator()(const std::vector<T> &x) const {
    return -model(x);
  }
};
int main(int argc, char **argv) {
  try {
    const int warmup = argc > 1 ? std::stoi(argv[1]) : 4000;
    const int samples = argc > 2 ? std::stoi(argv[2]) : 4000;
    const std::string output = argc > 3 ? argv[3] : "build/posterior";
    if (warmup < 100 || samples < 100)
      throw std::runtime_error(
          "At least 100 warmup and retained iterations required");
    Deep7 model("reference/native/model_input.txt");
    auto initial = model.initial_vector();
    std::ifstream f("reference/native/point_fit_0.csv");
    std::string line;
    std::getline(f, line);
    for (size_t i = 0; i < initial.size(); ++i) {
      if (!std::getline(f, line))
        throw std::runtime_error("Missing fitted coordinate");
      std::istringstream row(line);
      std::string id, value;
      std::getline(row, id, ',');
      std::getline(row, value, ',');
      if (std::stoul(id) != i)
        throw std::runtime_error("Coordinate order mismatch");
      initial[i] = std::stod(value);
    }
    std::vector<std::string> names;
    for (size_t i = 0; i < initial.size(); ++i)
      names.push_back("coordinate_" + std::to_string(i));
    quadra::sampling::NutsWorkflowOptions options;
    options.chains = 5;
    options.initial_jitter = .02;
    options.initialization_seed = 65423;
    options.sampler.warmup = warmup;
    options.sampler.samples = samples;
    options.sampler.seed = 99173;
    options.sampler.target_acceptance = .995;
    options.sampler.max_tree_depth = 15;
    options.sampler.adapt_diagonal_mass = false;
    options.sampler.adapt_dense_mass = true;
    // Production branches and observation validity checks depend on parameters.
    options.sampler.reuse_ad_graph = false;
    options.health.max_rhat = 1.01;
    options.health.min_bulk_ess = 500;
    options.health.min_tail_ess = 500;
    std::filesystem::create_directories(output);
    auto result = quadra::sampling::run_nuts_workflow(
        [&model](size_t) { return Posterior{model}; }, initial, names, options);
    quadra::sampling::write_parameter_diagnostics_csv(
        output + "/parameter_diagnostics.csv", result);
    quadra::sampling::write_chain_diagnostics_csv(
        output + "/chain_diagnostics.csv", result);
    quadra::sampling::write_nuts_summary_csv(output + "/nuts_summary.csv",
                                             result);
    std::ofstream draws(output + "/draws.csv");
    draws << std::setprecision(17) << "chain,iteration,log_density";
    for (auto &name : names)
      draws << ',' << name;
    draws << '\n';
    for (size_t c = 0; c < result.fit.chains.size(); ++c) {
      const auto &chain = result.fit.chains[c];
      for (size_t i = 0; i < chain.draws.size(); ++i) {
        draws << c + 1 << ',' << i + 1 << ',' << chain.log_density[i];
        for (double x : chain.draws[i])
          draws << ',' << x;
        draws << '\n';
      }
    }
    std::ofstream starts(output + "/initial_states.csv");
    starts << std::setprecision(17) << "chain,coordinate,value\n";
    for (size_t c = 0; c < result.initial_states.size(); ++c)
      for (size_t j = 0; j < initial.size(); ++j)
        starts << c + 1 << ',' << j << ',' << result.initial_states[c][j]
               << '\n';
    std::ofstream settings(output + "/settings.csv");
    settings << "chains,warmup,samples,seed,target_acceptance,max_tree_depth,"
                "reuse_ad_graph,dense_mass,initial_jitter\n5,"
             << warmup << ',' << samples << ",99173,0.995,15,false,true,0.02\n";
    for (int group = 0; group < 5; ++group) {
      std::string directory =
          output + "/probes/group_" + std::to_string(group) + "/build";
      std::filesystem::create_directories(directory);
      for (size_t chain = 0; chain < result.fit.chains.size(); ++chain) {
        const auto &draws = result.fit.chains[chain];
        size_t iteration = (draws.draws.size() - 1) * (2 * group + 1) / 10;
        const auto &point = draws.draws[iteration];
        auto gradient = quadra::evaluate_gradient(model, point);
        if (std::abs(gradient.objective_value_m +
                     draws.log_density[iteration]) > 1e-8)
          throw std::runtime_error("Posterior density replay mismatch");
        std::ofstream check(directory + "/point_fit_" + std::to_string(chain) +
                            ".csv");
        check << std::setprecision(17)
              << "coordinate,value,gradient,numerical\n";
        for (size_t j = 0; j < point.size(); ++j) {
          auto up = point, down = point;
          up[j] += 1e-6;
          down[j] -= 1e-6;
          double fd = (model(up) - model(down)) / 2e-6;
          if (!std::isfinite(fd) || !std::isfinite(gradient.gradient_m[j]) ||
              std::abs(fd - gradient.gradient_m[j]) > 3e-4 * (1 + std::abs(fd)))
            throw std::runtime_error("Posterior gradient replay mismatch");
          check << j << ',' << point[j] << ',' << gradient.gradient_m[j] << ','
                << fd << '\n';
        }
        std::ofstream objective(directory + "/objective_fit_" +
                                std::to_string(chain) + ".txt");
        objective << std::setprecision(17) << gradient.objective_value_m
                  << '\n';
      }
    }
    std::cout << "Health passed: " << result.health.passed << "; max Rhat "
              << result.health.max_rhat << "; min bulk ESS "
              << result.health.min_bulk_ess << "; divergences "
              << result.health.divergences << '\n';
    return result.health.passed ? 0 : 2;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
