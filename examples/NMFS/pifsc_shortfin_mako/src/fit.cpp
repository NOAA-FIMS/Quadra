#include "core/autodiff/model_gradient.hpp"
#include "core/optimizer.hpp"
#include "model.hpp"
#include "model/parameter.hpp"
#include <filesystem>
#include <iomanip>
#include <iostream>
DECLARE_ADGRAPH();
int main() {
  try {
    Mako model("build/model_input.txt");
    std::filesystem::create_directories("build/fit");
    std::ofstream summary("build/fit/starts.csv");
    summary << std::setprecision(17)
            << "start,objective,gradient_norm,iterations,accepted\n";
    bool passed = true;
    for (int start = 0; start < 5; ++start) {
      auto x = model.initial_vector();
      for (size_t i = 0; i < x.size(); ++i)
        x[i] += .15 * start * std::sin(double(i + 1) * (start + 1));
      quadra::ParameterVector params;
      for (size_t i = 0; i < x.size(); ++i)
        params.add(quadra::Parameter("coordinate_" + std::to_string(i), x[i]));
      auto fit = quadra::optimize_lbfgs(
          model, params, quadra::default_laplace_options(), 3000, 1e-6);
      auto g = quadra::evaluate_gradient(model, fit.par);
      bool accepted = fit.converged && std::isfinite(g.objective_value_m) &&
                      std::isfinite(g.gradient_norm_m) &&
                      g.gradient_norm_m <= 1e-6;
      summary << start << ',' << g.objective_value_m << ',' << g.gradient_norm_m
              << ',' << fit.iterations << ',' << accepted << '\n';
      summary.flush();
      std::cout << "Start " << start << ": " << std::setprecision(17)
                << g.objective_value_m << " gradient " << g.gradient_norm_m
                << " accepted " << accepted << '\n';
      // Attempt files remain available even on failure; only the validated set
      // is archived.
      std::ofstream out("build/fit/parameters_" + std::to_string(start) +
                        ".csv");
      out << std::setprecision(17) << "coordinate,value,gradient\n";
      for (size_t i = 0; i < fit.par.size(); ++i)
        out << i << ',' << fit.par[i] << ',' << g.gradient_m[i] << '\n';
      passed = passed && accepted;
    }
    return passed ? 0 : 1;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
