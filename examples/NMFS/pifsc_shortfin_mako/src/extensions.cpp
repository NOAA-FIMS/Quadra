#include "source_quantities.hpp"
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
int main(int argc, char **argv) {
  try {
    std::string input = argc > 1 ? argv[1] : "build/posterior/draws.csv",
                output = argc > 2 ? argv[2] : "build/extensions/quadra";
    std::vector<double> scalars = argc > 3
                                      ? std::vector<double>{std::stod(argv[3])}
                                      : std::vector<double>{0., .5, 1., 1.5};
    for (double scalar : scalars)
      if (!std::isfinite(scalar) || scalar < 0)
        throw std::runtime_error("Invalid catch scalar");
    Mako model("build/model_input.txt");
    std::ifstream in(input);
    std::string line;
    if (!std::getline(in, line))
      throw std::runtime_error("Missing posterior input");
    std::string expected = "chain,iteration,log_density";
    for (int i = 0; i < 63; ++i)
      expected += ",coordinate_" + std::to_string(i);
    if (line != expected)
      throw std::runtime_error("Unsupported coordinate header");
    std::filesystem::create_directories(output);
    std::ofstream refs(output + "/reference_draws.csv"),
        projections(output + "/projection_draws.csv"),
        noise(output + "/innovations.csv");
    refs << std::setprecision(17)
         << "chain,iteration,MSY,Dmsy,Pmsy,Umsy,Fmsy_source,P2022,P2022_over_"
            "Pmsy,U2021_source,F2021_over_Fmsy_source\n";
    projections << std::setprecision(17)
                << "chain,iteration,catch_scalar,year,depletion,population,P_"
                   "over_Pmsy,catch_numbers,catch_capped\n";
    noise << std::setprecision(17)
          << "chain,iteration,terminal_catch,eps1,eps2,eps3,eps4,eps5\n";
    std::mt19937_64 rng(20261205);
    std::normal_distribution<double> normal;
    int count = 0;
    while (std::getline(in, line)) {
      std::istringstream row(line);
      std::string cell;
      std::vector<double> v;
      while (std::getline(row, cell, ',')) {
        size_t n;
        double a = std::stod(cell, &n);
        if (n != cell.size() || !std::isfinite(a))
          throw std::runtime_error("Invalid draw");
        v.push_back(a);
      }
      if (v.size() != 66)
        throw std::runtime_error("Incomplete draw");
      std::vector<double> z(v.begin() + 3, v.end());
      SourceState state(model, z);
      refs << v[0] << ',' << v[1];
      for (double a : state.reference())
        refs << ',' << a;
      refs << '\n';
      double terminal = model.catch_.back() * std::exp(model.sc * normal(rng) -
                                                       model.sc * model.sc / 2);
      std::array<double, 5> eps;
      for (double &e : eps)
        e = std::exp(state.sp * normal(rng) - state.sp * state.sp / 2);
      noise << v[0] << ',' << v[1] << ',' << terminal;
      for (double e : eps)
        noise << ',' << e;
      noise << '\n';
      // The first projected state uses the unmodelled terminal 2022 catch for
      // all policies.
      double initial = state.x[28],
             bridge = std::min(terminal / state.K, initial);
      for (double scalar : scalars) {
        double x = (state.grow(initial) - bridge) * eps[0];
        double quota = (state.rem[26] + state.rem[27] + terminal) / 3 * scalar;
        for (int t = 0; t < 5; ++t) {
          if (t > 0) {
            double c = std::min(quota / state.K, x);
            x = (state.grow(x) - c) * eps[t];
          }
          if (!(x >= 0 && std::isfinite(x)))
            throw std::runtime_error("Invalid forecast state");
          double realized = std::min(quota / state.K, x) * state.K;
          projections << v[0] << ',' << v[1] << ',' << scalar << ',' << 2023 + t
                      << ',' << x << ',' << x * state.K << ',' << x / state.dm
                      << ',' << realized << ',' << (realized + 1e-8 < quota)
                      << '\n';
        }
      }
      ++count;
    }
    if (count == 0 || !refs || !projections || !noise)
      throw std::runtime_error("Extension output failure");
    std::cout << "Projected " << count
              << " posterior draws under selected catch policies\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
