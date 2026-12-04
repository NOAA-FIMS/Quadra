#include "core/autodiff/model_gradient.hpp"
#include "core/optimizer.hpp"
#include "uku/model.hpp"
#include "uku/ss3_conversion.hpp"
#include "utilities/assessment_cli.hpp"
#include <filesystem>
#include <iomanip>
#include <iostream>
DECLARE_ADGRAPH();
void reports(const uku::Model &model, const std::vector<double> &x,
             const std::string &prefix) {
  auto p = model.decode(x);
  uku::Evaluation<double> fit(model.data, model.biology, p);
  std::ofstream params(prefix + "_parameters.csv");
  params << std::setprecision(17) << "parameter,value\n";
  for (size_t i = 0; i < p.size(); ++i)
    params << model.data.parameters[i].name << ',' << p[i] << '\n';
  std::ofstream comp(prefix + "_likelihood.csv");
  comp << std::setprecision(17) << "component,value\n";
  for (auto &v : fit.components)
    comp << v.first << ',' << v.second << '\n';
  comp << "TOTAL," << fit.total << '\n';
  std::ofstream annual(prefix + "_annual.csv");
  annual << std::setprecision(17) << "year,ssb,recruitment,biomass";
  for (int f = 0; f < 7; ++f)
    annual << ",catch_" << f + 1 << ",F_" << f + 1;
  annual << '\n';
  for (int y = 1948; y <= 2023; ++y) {
    auto &r = fit.years[y - 1948];
    annual << y << ',' << r.ssb << ',' << r.recruitment << ',' << r.biomass;
    for (int f = 0; f < 7; ++f)
      annual << ',' << r.catch_bio[f] << ',' << r.apical[f];
    annual << '\n';
  }
  std::ofstream refs(prefix + "_initialization.csv");
  refs << std::setprecision(17) << "quantity,value\nvirgin_ssb,"
       << fit.virgin_ssb << "\ninitial_ssb," << fit.initial_ssb
       << "\nequilibrium_catch," << fit.equilibrium_catch << '\n';
  std::ofstream bio(prefix + "_biology.csv");
  bio << std::setprecision(17)
      << "age,length_begin,length_mid,weight_begin,weight_mid,fecundity\n";
  for (int a = 0; a < 33; ++a)
    bio << a << ',' << model.biology.length_begin[a] << ','
        << model.biology.length_mid[a] << ',' << model.biology.weight_begin[a]
        << ',' << model.biology.weight_mid[a] << ','
        << model.biology.fecundity[a] << '\n';
  std::ofstream indices(prefix + "_indices.csv");
  indices << std::setprecision(17) << "row,prediction\n";
  for (size_t i = 0; i < fit.index_predictions.size(); ++i)
    indices << i << ',' << fit.index_predictions[i] << '\n';
  std::ofstream weights(prefix + "_weights.csv");
  weights << std::setprecision(17) << "row,bin,prediction\n";
  for (size_t i = 0; i < fit.weight_predictions.size(); ++i)
    weights << i / 32 << ',' << i % 32 << ',' << fit.weight_predictions[i]
            << '\n';
  std::ofstream transition(prefix + "_transition.csv");
  transition << std::setprecision(17) << "bin";
  for (int k = 0; k < 32; ++k)
    transition << ',' << k;
  transition << '\n';
  for (int k = 0; k < 113; ++k) {
    transition << k;
    for (double v : model.biology.transition[k])
      transition << ',' << v;
    transition << '\n';
  }
  std::ofstream numbers(prefix + "_numbers.csv");
  numbers << std::setprecision(17) << "year,age,beginning,midpoint\n";
  for (int y = 1948; y <= 2023; ++y) {
    auto &r = fit.years[y - 1948];
    for (int a = 0; a < 33; ++a)
      numbers << y << ',' << a << ',' << r.n[a] << ','
              << r.n[a] * std::exp(-.5 * r.z[a]) << '\n';
  }
  std::ofstream wf(prefix + "_weight_fits.csv");
  wf << std::setprecision(17) << "year,value\n";
  for (int y = 0; y < 76; ++y) {
    auto &r = model.data.weights[y];
    double sum = std::accumulate(r.begin() + 7, r.end(), 0.), value = 0;
    for (int j = 0; j < 32; ++j) {
      double obs = (r[7 + j] / sum + 1e-9) / (1 + 32e-9);
      value += r[6] * obs *
               (std::log(obs) - std::log(fit.weight_predictions[y * 32 + j]));
    }
    wf << 1948 + y << ',' << value << '\n';
  }
}
int main(int argc, char **argv) {
  try {
    if (argc > 1 && std::string(argv[1]).rfind("-", 0) == 0)
      return ss3::native_main<uku::Model>(
          argc, argv, "pifsc_uku", "UKU1", uku::convert_ss3,
          [](const std::string &p) { return uku::load(p); }, uku::native_text,
          uku::validate_native,
          [](const uku::Model &, std::vector<double> &) {});
    std::string mode = argc > 1 ? argv[1] : "evaluate",
                path = argc > 2 ? argv[2] : "build/model_input.txt";
    uku::Model model(uku::load(path));
    auto x = model.initial_vector();
    std::filesystem::create_directories("build");
    if (mode == "evaluate") {
      reports(model, x, "build/evaluated");
      std::cout << std::setprecision(17) << "Objective: " << model(x) << '\n';
      return 0;
    }
    if (mode == "test-gradient")
      for (size_t i = 0; i < x.size(); ++i)
        x[i] += .002 * std::sin(double(i + 1));
    if (mode == "gradient" || mode == "test-gradient") {
      auto g = quadra::evaluate_gradient(model, x);
      std::cout << std::setprecision(17) << "Objective " << g.objective_value_m
                << " gradient norm " << g.gradient_norm_m << '\n';
      if (mode == "gradient")
        return 0;
      int failures = 0;
      double worst = 0;
      std::ofstream out("build/gradient_check.csv");
      out << std::setprecision(17)
          << "parameter,automatic,numerical,error,tolerance\n";
      for (size_t i = 0; i < x.size(); ++i) {
        auto up = x, down = x;
        up[i] += 1e-6;
        down[i] -= 1e-6;
        double num = (model(up) - model(down)) / 2e-6,
               err = std::abs(num - g.gradient_m[i]),
               tol = 2e-4 + 2e-4 * std::abs(num);
        if (!std::isfinite(err) || err > tol)
          ++failures;
        worst = std::max(worst, err / tol);
        out << model.data.parameters[model.free[i]].name << ','
            << g.gradient_m[i] << ',' << num << ',' << err << ',' << tol
            << '\n';
      }
      std::ofstream summary("build/gradient_check.json");
      summary << std::setprecision(17)
              << "{\"passed\":" << (failures ? "false" : "true")
              << ",\"count\":" << x.size() << ",\"failures\":" << failures
              << ",\"worst_tolerance_fraction\":" << worst << "}\n";
      std::cout << x.size() << " derivative checks; failures=" << failures
                << " worst=" << worst << '\n';
      return failures ? 1 : 0;
    }
    if (mode != "fit")
      throw std::runtime_error(
          "Use evaluate|gradient|test-gradient|fit [model_input.txt]");
    auto params = model.initial_parameters();
    auto fit = quadra::optimize_lbfgs(
        model, params, quadra::default_laplace_options(), 1000, 1e-4);
    auto final = quadra::evaluate_gradient(model, fit.par);
    bool accepted = fit.converged && std::isfinite(final.objective_value_m) &&
                    final.gradient_norm_m <= 1e-4;
    std::ofstream summary("build/fit_attempt.json");
    summary << std::setprecision(17)
            << "{\"converged\":" << (accepted ? "true" : "false")
            << ",\"objective\":" << final.objective_value_m
            << ",\"gradient_norm\":" << final.gradient_norm_m
            << ",\"iterations\":" << fit.iterations
            << ",\"independent_parameters\":" << x.size() << "}\n";
    summary.close();
    if (!accepted)
      throw std::runtime_error("fit did not pass gradient criterion");
    reports(model, fit.par, "build/fitted");
    return 0;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
