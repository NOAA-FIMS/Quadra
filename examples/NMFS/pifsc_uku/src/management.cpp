#include "extensions/management.hpp"
#include "extensions/fit_io.hpp"
#include <filesystem>
#include <iomanip>
#include <iostream>
void report(const uku::Management &m, const std::string &dir) {
  std::ofstream refs(dir + "/reference_points.csv");
  refs << std::setprecision(17)
       << "reference,scale,spr,ssb,recruitment,yield,annual_f\n";
  for (auto &r : m.references) {
    auto &v = r.second;
    refs << r.first << ',' << v.scale << ',' << v.spr << ',' << v.ssb << ','
         << v.recruitment << ',' << v.yield << ',' << v.annual_f << '\n';
  }
  std::ofstream scenarios(dir + "/projections.csv");
  scenarios << std::setprecision(17)
            << "scenario,year,ssb,recruitment,biomass,yield,annual_f\n";
  for (auto &s : m.scenarios)
    for (auto &r : s.second)
      scenarios << s.first << ',' << r.year << ',' << r.ssb << ','
                << r.recruitment << ',' << r.biomass << ',' << r.yield << ','
                << r.annual_f << '\n';
  std::ofstream quantities(dir + "/quantities.csv");
  quantities << std::setprecision(17) << "quantity,estimate\n";
  for (auto &v : m.quantities())
    quantities << v.first << ',' << v.second << '\n';
}
int main(int argc, char **argv) {
  try {
    std::string mode = argc > 1 ? argv[1] : "report",
                dir = argc > 2 ? argv[2] : "build/extensions/management";
    std::filesystem::create_directories(dir);
    uku::Model model(
        mode == "reference"
            ? uku::load()
            : uku::fitted_data("reference/validation/fitted_parameters.csv"));
    auto x = model.initial_vector(), p = model.decode(x);
    uku::Management m(model.data, p);
    report(m, dir);
    if (mode == "jacobian")
      for (auto pass : std::vector<std::pair<std::string, double>>{
               {"coarse", 1e-6}, {"fine", 5e-7}}) {
        std::ofstream out(dir + "/jacobian_" + pass.first + ".csv");
        out << std::setprecision(17) << "parameter";
        for (auto &v : m.quantities())
          out << ',' << v.first;
        out << '\n';
        auto names = model.parameter_names_impl();
        for (size_t k = 0; k < x.size(); ++k) {
          auto a = x, b = x;
          a[k] += pass.second;
          b[k] -= pass.second;
          auto up = uku::Management(model.data, model.decode(a)).quantities(),
               down = uku::Management(model.data, model.decode(b)).quantities();
          out << names[k];
          for (size_t j = 0; j < up.size(); ++j)
            out << ',' << (up[j].second - down[j].second) / (2 * pass.second);
          out << '\n';
        }
        std::cout << pass.first << " Jacobian complete\n";
      }
    else if (mode == "test") {
      auto require = [](bool ok, const char *message) {
        if (!ok)
          throw std::runtime_error(message);
      };
      uku::ReferencePoints ref(m.population, p);
      auto ms = ref.msy();
      require(std::abs(ref(0).ssb - m.population.virgin_ssb) < 1e-8,
              "unfished equilibrium");
      require(std::abs(ref.target(.4, true).ssb / ref(0).ssb - .4) < 1e-12,
              "biomass target");
      require(std::abs(ref.target(.3, false).spr - .3) < 1e-12, "SPR target");
      require(ms.yield > ref(ms.scale * .999).yield &&
                  ms.yield > ref(ms.scale * 1.001).yield,
              "MSY local yield maximum");
      for (double scale : {0., ms.scale}) {
        auto rates = ref.rates(scale);
        auto e = ref(scale);
        auto path = uku::project(m.population, p, rates, 500);
        double phi = e.ssb / e.recruitment, A = 5 * p[15] - 1,
               B = m.population.virgin_ssb * (1 - p[15]) + .1 * A -
                   4 * p[15] * std::exp(p[14]) * phi,
               C = -.1 * 4 * p[15] * std::exp(p[14]) * phi;
        double limit = (-B + std::sqrt(B * B - 4 * A * C)) / (2 * A);
        require(std::abs(path.back().ssb - limit) < 1e-6,
                "projection equilibrium limit with SS3 +0.1");
      }
      std::cout
          << "Reference roots, MSY maximum and projection limits passed.\n";
    } else if (mode != "report" && mode != "reference")
      throw std::runtime_error(
          "Use report|reference|jacobian|test [output_directory]");
    return 0;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
