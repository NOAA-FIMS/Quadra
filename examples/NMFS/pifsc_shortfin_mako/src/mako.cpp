#include "core/autodiff/model_gradient.hpp"
#include "model.hpp"
#include <iomanip>
#include <iostream>
DECLARE_ADGRAPH();
int main(int argc, char **argv) {
  try {
    Mako m(argc > 1 ? argv[1] : "build/model_input.txt");
    auto x = m.initial_vector();
    double amplitude = argc > 2 ? std::stod(argv[2]) : .002;
    for (size_t i = 0; i < x.size(); ++i)
      x[i] += amplitude * std::sin(double(i + 1));
    if (argc > 3)
      x[2] += std::stod(argv[3]);
    auto g = quadra::evaluate_gradient(m, x);
    std::cout << std::setprecision(17) << "objective," << g.objective_value_m
              << '\n';
    std::ofstream out("build/quadra_check.csv");
    out << std::setprecision(17) << "coordinate,value,gradient,numerical\n";
    for (size_t i = 0; i < x.size(); ++i) {
      auto p = x, n = x;
      p[i] += 1e-6;
      n[i] -= 1e-6;
      double fd = (m(p) - m(n)) / 2e-6;
      if (!std::isfinite(fd) || !std::isfinite(g.gradient_m[i]) ||
          std::abs(fd - g.gradient_m[i]) > 2e-4 * (1 + std::abs(fd)))
        throw std::runtime_error("Derivative mismatch");
      out << i << ',' << x[i] << ',' << g.gradient_m[i] << ',' << fd << '\n';
    }
    std::ofstream obj("build/quadra_objective.txt");
    obj << std::setprecision(17) << g.objective_value_m << '\n';
    std::cout << "Checked " << x.size() << " derivatives\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
