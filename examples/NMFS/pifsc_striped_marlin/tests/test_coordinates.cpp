#include "core/autodiff/model_gradient.hpp"
#include "marlin/fit_io.hpp"
#include "refinement/point_io.hpp"
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <sstream>
DECLARE_ADGRAPH();
int main() {
  try {
    marlin::Model model(
        marlin::fitted_data("reference/refinement/preferred/parameters.csv"));
    const std::string path = "reference/refinement/preferred/coordinates.csv";
    auto x = refinement::coordinates(model, path);
    if (x.size() != 223)
      throw std::runtime_error("coordinate count");
    std::ifstream f(path);
    std::ostringstream s;
    s << f.rdbuf();
    std::string original = s.str();
    int count = 0;
    auto reject = [&](std::string text) {
      const std::string bad = "build/test-bad-coordinates.csv";
      {
        std::ofstream out(bad);
        out << text;
      }
      bool failed = false;
      try {
        refinement::coordinates(model, bad);
      } catch (const std::exception &) {
        failed = true;
      }
      std::remove(bad.c_str());
      if (!failed)
        throw std::runtime_error("invalid coordinate point accepted");
      ++count;
    };
    reject(original.substr(0, 100));
    reject(original + "extra,0\n");
    auto start = original.find(',', original.find('\n') + 1) + 1;
    auto end = original.find('\n', start);
    auto changed = original;
    changed.replace(start, end - start, "nan");
    reject(changed);
    changed = original;
    changed.replace(start, end - start, "0");
    reject(changed);
    changed = original;
    changed.replace(start, end - start, "1,2");
    reject(changed);
    changed = original;
    changed.replace(original.find('\n') + 1, 1, "X");
    reject(changed);
    std::cout << "Exact preferred coordinates accepted; " << count
              << " invalid files rejected.\n";
    // Exercise the newly found positive selectivity-tail branch away from
    // stationarity.
    for (size_t i = 0; i < x.size(); ++i)
      x[i] += .002 * std::sin(double(i + 1));
    auto g = quadra::evaluate_gradient(model, x);
    int failures = 0;
    double worst = 0;
    std::ofstream check("build/preferred_gradient_check.csv");
    check << std::setprecision(17)
          << "parameter,automatic,numerical,error,tolerance\n";
    auto names = model.parameter_names_impl();
    for (size_t i = 0; i < x.size(); ++i) {
      auto up = x, down = x;
      up[i] += 1e-6;
      down[i] -= 1e-6;
      double numeric = (model(up) - model(down)) / 2e-6;
      double error = std::abs(numeric - g.gradient_m[i]);
      double tolerance = 2e-4 + 2e-4 * std::abs(numeric);
      if (!std::isfinite(error) || error > tolerance)
        ++failures;
      worst = std::max(worst, error / tolerance);
      check << names[i] << ',' << g.gradient_m[i] << ',' << numeric << ','
            << error << ',' << tolerance << '\n';
    }
    std::ofstream summary("build/preferred_gradient_check.json");
    summary << std::setprecision(17)
            << "{\"passed\":" << (failures ? "false" : "true")
            << ",\"coordinates\":" << x.size() << ",\"failures\":" << failures
            << ",\"worst_tolerance_fraction\":" << worst << "}\n";
    if (failures)
      throw std::runtime_error("preferred-branch gradient check failed");
    std::cout << "Preferred branch: all " << x.size()
              << " centered derivative checks passed.\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
