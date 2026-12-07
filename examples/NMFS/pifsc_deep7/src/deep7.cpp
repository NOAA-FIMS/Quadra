#include "core/autodiff/model_gradient.hpp"
#include "model.hpp"
#include <iomanip>
#include <iostream>
DECLARE_ADGRAPH();
int main(int argc, char **argv) {
  try {
    Deep7 model(argc > 2 ? argv[2] : "build/model_input.txt");
    auto x = model.initial_vector();
    int point = argc > 1 ? std::stoi(argv[1]) : 0;
    if (point < 0 || point > 3)
      throw std::runtime_error("Unknown point");
    for (size_t i = 0; i < x.size(); ++i)
      x[i] += .002 * point * std::sin(double(i + 1));
    if (point == 2) {
      x[8] = std::log(1.4);
      x[4] = std::log(1 / (.25 * .25));
      x[5] = std::log(1 / (1.2 * 1.2));
      x[84] = std::log(1000.);
    }
    if (point == 3) {
      x[0] = std::log(.009);
      x[8] = std::log(.01);
    }
    for (double q : {model.c[16] / 2, model.c[17] * 1.01}) {
      auto invalid = x;
      invalid[6] = std::log(q);
      if (std::isfinite(model(invalid)))
        throw std::runtime_error("Catchability support check failed");
    }
    auto g = quadra::evaluate_gradient(model, x);
    if (!std::isfinite(g.objective_value_m))
      throw std::runtime_error("Invalid objective");
    std::ofstream out("build/point_" + std::to_string(point) + ".csv");
    out << std::setprecision(17) << "coordinate,value,gradient,numerical\n";
    for (size_t i = 0; i < x.size(); ++i) {
      auto p = x, m = x;
      p[i] += 1e-6;
      m[i] -= 1e-6;
      double fd = (model(p) - model(m)) / 2e-6;
      if (!std::isfinite(fd) || !std::isfinite(g.gradient_m[i]) ||
          std::abs(fd - g.gradient_m[i]) > 3e-4 * (1 + std::abs(fd)))
        throw std::runtime_error("Derivative mismatch at " + std::to_string(i));
      out << i << ',' << x[i] << ',' << g.gradient_m[i] << ',' << fd << '\n';
    }
    std::ofstream obj("build/objective_" + std::to_string(point) + ".txt");
    obj << std::setprecision(17) << g.objective_value_m << '\n';
    std::cout << std::setprecision(17) << "Point " << point << " objective "
              << g.objective_value_m << "; checked " << x.size()
              << " derivatives\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
