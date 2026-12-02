#include "marlin/management.hpp"
#include "marlin/fit_io.hpp"
#include "marlin/model.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
int main(int argc, char **argv) {
  try {
    const std::string mode = argc > 1 ? argv[1] : "report";
    marlin::Model model(marlin::fitted_data());
    auto x = model.initial_vector();
    auto p = model.decode(x);
    marlin::Management result(model.data, p);
    if (mode == "report") {
      std::ofstream ref("build/reference_points.csv"),
          forecast("build/projections.csv");
      ref << std::setprecision(17)
          << "reference,scale,spr,ssb,recruitment,yield,annual_f\n";
      for (const auto &item : result.references) {
        auto r = item.second;
        ref << item.first << ',' << r.scale << ',' << r.spr << ',' << r.ssb
            << ',' << r.recruitment << ',' << r.yield << ',' << r.annual_f
            << '\n';
      }
      forecast << std::setprecision(17)
               << "scenario,year,ssb,recruitment,biomass,yield,annual_f\n";
      for (const auto &scenario : result.scenarios)
        for (const auto &r : scenario.second)
          forecast << scenario.first << ',' << r.year << ',' << r.ssb << ','
                   << r.recruitment << ',' << r.biomass << ',' << r.yield << ','
                   << r.annual_f << '\n';
      std::ofstream q("build/management_estimates.csv");
      q << std::setprecision(17) << "quantity,estimate\n";
      for (const auto &item : result.quantities())
        q << item.first << ',' << item.second << '\n';
      std::cout << "MSY " << result.references[3].second.yield << "; SSB_MSY "
                << result.references[3].second.ssb << "; annual F_MSY "
                << result.references[3].second.annual_f << std::endl;
    } else if (mode == "jacobian") {
      for (const auto &entry : std::vector<std::pair<std::string, double>>{
               {"coarse", 1e-6}, {"fine", 5e-7}}) {
        std::ofstream out("build/management_jacobian_" + entry.first + ".csv");
        out << std::setprecision(17) << "parameter";
        auto values = result.quantities();
        for (auto &item : values)
          out << ',' << item.first;
        out << '\n';
        for (size_t j = 0; j < x.size(); ++j) {
          auto up = x, down = x;
          up[j] += entry.second;
          down[j] -= entry.second;
          auto a = marlin::Management(model.data, model.decode(up))
                       .quantities(),
               b = marlin::Management(model.data, model.decode(down))
                       .quantities();
          out << model.data.parameters[model.free[j]].name;
          for (size_t i = 0; i < a.size(); ++i)
            out << ',' << (a[i].second - b[i].second) / (2 * entry.second);
          out << '\n';
          out.flush();
          if (j % 20 == 0)
            std::cout << entry.first << " derived Jacobian " << j << '/'
                      << x.size() << std::endl;
        }
      }
    } else
      throw std::runtime_error("Use report or jacobian");
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
