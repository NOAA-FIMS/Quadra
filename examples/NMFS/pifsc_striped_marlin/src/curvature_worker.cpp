#include "core/autodiff/model_gradient.hpp"
#include "marlin/fit_io.hpp"
#include "marlin/model.hpp"
#include "refinement/point_io.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
DECLARE_ADGRAPH();
int main(int argc, char **argv) {
  try {
    if (argc != 7 && argc != 8)
      throw std::runtime_error("Use curvature_worker fitted.csv step first "
                               "last output.csv coordinates.csv");
    marlin::Model model(marlin::fitted_data(argv[1]));
    auto x = argc == 8 ? refinement::coordinates(model, argv[7])
                       : model.initial_vector();
    auto names = model.parameter_names_impl();
    double step = std::stod(argv[2]);
    int first = std::stoi(argv[3]), last = std::stoi(argv[4]);
    if (!(step > 0 && step < .001) || first < 0 || last > int(x.size()) ||
        first >= last)
      throw std::runtime_error("invalid Hessian work range");
    if (first == 0) {
      std::ofstream c(argv[6]);
      c << std::setprecision(17) << "parameter,coordinate,native,lower,upper\n";
      for (size_t i = 0; i < x.size(); ++i) {
        auto &p = model.data.parameters[model.free[i]];
        c << names[i] << ',' << x[i] << ',' << p.value << ',' << p.lower << ','
          << p.upper << '\n';
      }
    }
    std::ofstream out(argv[5]);
    out << std::setprecision(17) << "column";
    for (auto &name : names)
      out << ',' << name;
    out << '\n';
    for (int j = first; j < last; ++j) {
      auto up = x, down = x;
      up[j] += step;
      down[j] -= step;
      auto gp = quadra::evaluate_gradient(model, up),
           gm = quadra::evaluate_gradient(model, down);
      out << names[j];
      for (size_t i = 0; i < x.size(); ++i)
        out << ',' << (gp.gradient_m[i] - gm.gradient_m[i]) / (2 * step);
      out << '\n';
      out.flush();
      if ((j - first) % 10 == 0)
        std::cout << "column " << j << '/' << x.size() << std::endl;
    }
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
