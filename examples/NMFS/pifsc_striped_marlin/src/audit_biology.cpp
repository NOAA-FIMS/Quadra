#include "marlin/biology.hpp"
#include "marlin/input.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
int main() {
  auto d = marlin::imported_data();
  std::vector<double> p;
  for (auto &x : d.parameters)
    p.push_back(x.value);
  marlin::Biology<double> bio(d, p);
  std::ofstream out("build/biology.csv");
  out << std::setprecision(16);
  out << "Seas,int_Age,M,Len_Beg,Len_Mid,SD_Beg,SD_Mid,Wt_Beg,Wt_Mid,Mat*"
         "Fecund";
  for (int f = 1; f <= 16; ++f)
    out << ",Len:_" << f << ",SelWt:_" << f;
  out << '\n';
  for (int s = 0; s < 4; ++s)
    for (int a = 0; a < 11; ++a) {
      double lb = marlin::length(p, a, s * .25),
             lm = marlin::length(p, a, s * .25 + .125);
      out << s + 1 << ',' << a << ',' << bio.mortality[s][a] << ',' << lb << ','
          << lm << ',' << marlin::sd_length(p, a, s * .25, lb) << ','
          << marlin::sd_length(p, a, s * .25 + .125, lm) << ','
          << bio.beginning_weight[s][a] << ',' << bio.mid_weight[s][a] << ','
          << bio.fecundity[a];
      for (int f = 0; f < 16; ++f)
        out << ',' << bio.selected_length[s][f][a] / bio.selected[s][f][a]
            << ',' << bio.selected_weight[s][f][a] / bio.selected[s][f][a];
      out << '\n';
    }
  std::ofstream curves("build/length_selectivity.csv");
  curves << std::setprecision(16) << "fleet,bin,predicted\n";
  for (int f = 0; f < 16; ++f)
    for (int b = 0; b < 331; ++b)
      curves << f + 1 << ',' << 5.5 + b << ',' << bio.selectivity[f][b] << '\n';
  std::ofstream sel("build/age_selectivity.csv");
  sel << std::setprecision(16) << "season,fleet,age,predicted\n";
  for (int s = 0; s < 4; ++s)
    for (int f = 0; f < 16; ++f)
      for (int a = 0; a < 11; ++a)
        sel << s + 1 << ',' << f + 1 << ',' << a << ',' << bio.selected[s][f][a]
            << '\n';
  std::cout << "Wrote independently calculated seasonal biology.\n";
}
