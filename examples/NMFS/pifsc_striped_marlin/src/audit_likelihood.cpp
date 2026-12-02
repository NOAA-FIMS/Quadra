#include "marlin/input.hpp"
#include "marlin/likelihood.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
int main() {
  try {
    auto d = marlin::imported_data();
    std::vector<double> p;
    for (auto &x : d.parameters)
      p.push_back(x.value);
    marlin::Likelihood<double> fit(d, p);
    std::ofstream out("build/likelihood.csv");
    out << std::setprecision(16) << "component,predicted\n";
    for (auto &kv : fit.components) {
      out << kv.first << ',' << kv.second << '\n';
      std::cout << kv.first << ": " << std::setprecision(15) << kv.second
                << '\n';
    }
    out << "TOTAL," << fit.total << '\n';
    std::cout << "TOTAL: " << fit.total << "; log Q: " << fit.log_q << '\n';
    for (const auto &pair :
         std::vector<std::pair<std::string, std::vector<double>>>{
             {"length", fit.length_fits},
             {"age", fit.age_fits},
             {"weight", fit.weight_fits},
             {"index", fit.index_fits}}) {
      std::ofstream f("build/" + pair.first + "_fits.csv");
      f << std::setprecision(16) << "row,predicted\n";
      for (size_t i = 0; i < pair.second.size(); ++i)
        f << i << ',' << pair.second[i] << '\n';
    }
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
