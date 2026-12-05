#include "include/quadra/sampling.hpp"
#include "model.hpp"
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <sstream>
DECLARE_ADGRAPH();
struct Posterior {
  Mako model;
  template <class T> T operator()(const std::vector<T> &x) const {
    return -model(x);
  }
};
int main(int argc, char **argv) {
  try {
    const int warmup = argc > 1 ? std::stoi(argv[1]) : 2000;
    const int samples = argc > 2 ? std::stoi(argv[2]) : 2000;
    const std::string output = argc > 3 ? argv[3] : "build/posterior";
    if (warmup < 100 || samples < 100)
      throw std::runtime_error(
          "At least 100 warmup and retained iterations required");
    Mako model("build/model_input.txt");
    auto initial = model.initial_vector();
    std::ifstream f("build/fit/parameters_0.csv");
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
    options.initial_jitter = .3;
    options.initialization_seed = 321;
    options.sampler.warmup = warmup;
    options.sampler.samples = samples;
    options.sampler.seed = 321;
    options.sampler.target_acceptance = .995;
    options.sampler.max_tree_depth = 15;
    options.sampler.adapt_dense_mass = true;
    // Production branches and observation validity checks depend on parameters.
    options.sampler.reuse_ad_graph = false;
    options.health.max_rhat = 1.01;
    options.health.min_bulk_ess = 500;
    options.health.min_tail_ess = 500;
    std::filesystem::create_directories(output);
    auto result = quadra::sampling::run_nuts_workflow(
        [](size_t) { return Posterior{Mako("build/model_input.txt")}; },
        initial, names, options);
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
             << warmup << ',' << samples << ",321,0.995,15,false,true,0.3\n";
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
