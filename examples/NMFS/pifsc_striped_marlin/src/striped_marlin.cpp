#include "core/autodiff/model_gradient.hpp"
#include "core/optimizer.hpp"
#include "marlin/input.hpp"
#include "marlin/model.hpp"
#include "marlin/ss3_conversion.hpp"
#include "utilities/assessment_cli.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
DECLARE_ADGRAPH();
int main(int argc, char **argv) {
  try {
    if (argc > 1 && std::string(argv[1]).rfind("-", 0) == 0 &&
        std::string(argv[1]) != "--evaluate" &&
        std::string(argv[1]) != "--gradient" &&
        std::string(argv[1]) != "--test-gradient" &&
        std::string(argv[1]) != "--fit")
      return ss3::native_main<marlin::Model>(
          argc, argv, "pifsc_striped_marlin", "MARLIN_INPUT_V1",
          marlin::convert_ss3,
          [](const std::string &p) { return marlin::imported_data(p); },
          marlin::native_text, marlin::validate_native,
          [](const marlin::Model &m, std::vector<double> &p) {
            p[2507] = marlin::Likelihood<double>(m.data, p).log_q;
          });
    const std::string mode = argc > 1 ? argv[1] : "--evaluate";
    if (mode != "--evaluate" && mode != "--gradient" &&
        mode != "--test-gradient" && mode != "--fit")
      throw std::runtime_error("Use --evaluate, --gradient, --test-gradient, "
                               "or --fit [maximum_iterations]");
    marlin::Model model(marlin::imported_data());
    auto x = model.initial_vector();
    std::cout << std::setprecision(16) << "Independent parameters: " << x.size()
              << '\n';
    if (mode == "--test-gradient")
      for (size_t i = 0; i < x.size(); ++i)
        x[i] += .002 * std::sin(double(i + 1));
    if (mode == "--evaluate") {
      std::cout << "Objective: " << model(x) << '\n';
      return 0;
    }
    auto g = quadra::evaluate_gradient(model, x);
    std::cout << "Objective: " << g.objective_value_m
              << "; gradient norm: " << g.gradient_norm_m << std::endl;
    if (mode == "--test-gradient") {
      std::ofstream f("build/gradient_check.csv");
      f << std::setprecision(16)
        << "parameter,automatic,numerical,error,tolerance\n";
      int failures = 0;
      double worst = 0;
      for (size_t i = 0; i < x.size(); ++i) {
        auto up = x, down = x;
        const double step = 1e-6;
        up[i] += step;
        down[i] -= step;
        double numeric = (model(up) - model(down)) / (2 * step);
        double error = std::abs(numeric - g.gradient_m[i]),
               tol = 2e-4 + 2e-4 * std::abs(numeric);
        if (!std::isfinite(error) || error > tol)
          ++failures;
        worst = std::max(worst, error / tol);
        f << model.data.parameters[model.free[i]].name << ',' << g.gradient_m[i]
          << ',' << numeric << ',' << error << ',' << tol << '\n';
      }
      std::cout << "Gradient checks: " << x.size() << "; failures: " << failures
                << "; worst tolerance fraction: " << worst << '\n';
      return failures ? 1 : 0;
    }
    if (mode == "--gradient") {
      std::ofstream f("build/gradient.csv");
      f << std::setprecision(16) << "parameter,coordinate,gradient\n";
      for (size_t i = 0; i < x.size(); ++i)
        f << model.data.parameters[model.free[i]].name << ',' << x[i] << ','
          << g.gradient_m[i] << '\n';
      return 0;
    }
    auto parameters = model.initial_parameters();
    int maximum = argc > 2 ? std::stoi(argv[2]) : 300;
    if (maximum < 1)
      throw std::runtime_error("positive iteration count required");
    const auto fit = quadra::optimize_lbfgs(
        model, parameters, quadra::default_laplace_options(), maximum, 1e-4);
    // Independently recheck the final gradient; do not publish failed fits as
    // successful.
    auto final = quadra::evaluate_gradient(model, fit.par);
    bool accepted = fit.converged && std::isfinite(final.objective_value_m) &&
                    final.gradient_norm_m <= 1e-4;
    std::ofstream summary("build/fit_attempt.json");
    summary << std::setprecision(16)
            << "{\n  \"converged\": " << (accepted ? "true" : "false")
            << ",\n  \"objective\": " << final.objective_value_m
            << ",\n  \"gradient_norm\": " << final.gradient_norm_m
            << ",\n  \"iterations\": " << fit.iterations
            << ",\n  \"independent_parameters\": " << x.size() << "\n}\n";
    summary.close();
    if (!accepted)
      throw std::runtime_error("Fit did not meet the requested gradient "
                               "tolerance; see build/fit_attempt.json");
    auto native = model.decode(fit.par);
    marlin::Likelihood<double> result(model.data, native);
    native[2507] = result.log_q;
    std::ofstream fitted("build/fitted_parameters.csv");
    fitted << std::setprecision(16) << "parameter,value\n";
    for (size_t i = 0; i < native.size(); ++i)
      fitted << model.data.parameters[i].name << ',' << native[i] << '\n';
    std::ofstream annual("build/fitted_annual.csv");
    annual << std::setprecision(16)
           << "year,ssb,recruitment,biomass,integrated_apical_f\n";
    for (int y = 1952; y <= 2022; ++y) {
      double f = 0;
      for (int s = 0; s < 4; ++s)
        for (auto v : result.population.at(y, s).apical)
          f += v * .25;
      const auto &row = result.population.at(y, 0);
      annual << y << ',' << row.ssb << ',' << row.recruitment << ','
             << row.biomass << ',' << f << '\n';
    }
    std::ofstream components("build/fitted_likelihood.csv");
    components << std::setprecision(16) << "component,value\n";
    for (const auto &kv : result.components)
      components << kv.first << ',' << kv.second << '\n';
    components << "TOTAL," << result.total << '\n';
    std::cout << std::defaultfloat << std::setprecision(16)
              << "Converged objective: " << result.total
              << "; final gradient norm: " << final.gradient_norm_m
              << std::endl;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
