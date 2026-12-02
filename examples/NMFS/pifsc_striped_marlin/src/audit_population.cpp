#include "marlin/input.hpp"
#include "marlin/population.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
int main() {
  auto d = marlin::imported_data();
  std::vector<double> p;
  for (auto &x : d.parameters)
    p.push_back(x.value);
  marlin::Population<double> pop(d, p);
  std::ofstream series("build/population.csv"), numbers("build/numbers.csv");
  series << std::setprecision(16) << "Yr,Seas,SpawnBio,Recruit_0,Bio_all";
  for (int f = 1; f <= 15; ++f)
    series << ",F:_" << f << ",retain(N):_" << f;
  series << '\n';
  numbers << std::setprecision(16) << "Yr,Seas,Beg/Mid";
  for (int a = 0; a < 11; ++a)
    numbers << ',' << a;
  numbers << '\n';
  for (int y = 1952; y <= 2022; ++y)
    for (int s = 0; s < 4; ++s) {
      const auto &v = pop.at(y, s);
      series << y << ',' << s + 1 << ',' << v.ssb << ',' << v.recruitment << ','
             << v.biomass;
      for (int f = 0; f < 15; ++f)
        series << ',' << v.apical[f] << ',' << v.catch_number[f];
      series << '\n';
      for (int mid = 0; mid < 2; ++mid) {
        numbers << y << ',' << s + 1 << ',' << (mid ? "M" : "B");
        for (auto &x : mid ? v.midpoint : v.beginning)
          numbers << ',' << x;
        numbers << '\n';
      }
    }
  std::cout << "Virgin SSB " << std::setprecision(15) << pop.virgin_ssb
            << "; terminal SSB " << pop.at(2022, 0).ssb << '\n';
}
