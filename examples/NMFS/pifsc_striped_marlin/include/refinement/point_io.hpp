#pragma once
#include "marlin/model.hpp"
#include <fstream>
namespace refinement {
inline std::vector<double> coordinates(const marlin::Model &model,
                                       const std::string &path) {
  std::ifstream f(path);
  std::string line;
  if (!std::getline(f, line) || line != "parameter,coordinate")
    throw std::runtime_error("coordinate header");
  auto names = model.parameter_names_impl();
  std::vector<double> x;
  for (auto &name : names) {
    if (!std::getline(f, line))
      throw std::runtime_error("coordinate rows");
    auto comma = line.find(',');
    if (comma == std::string::npos || line.substr(0, comma) != name)
      throw std::runtime_error("coordinate order");
    size_t used = 0;
    double value = std::stod(line.substr(comma + 1), &used);
    if (used != line.size() - comma - 1 || !std::isfinite(value))
      throw std::runtime_error("coordinate value");
    x.push_back(value);
  }
  if (std::getline(f, line))
    throw std::runtime_error("extra coordinate rows");
  auto p = model.decode(x);
  for (size_t j = 0; j < x.size(); ++j) {
    int i = model.free[j];
    if (std::abs(p[i] - model.data.parameters[i].value) >
        1e-12 * (1 + std::abs(p[i])))
      throw std::runtime_error("coordinate/native point mismatch");
  }
  return x;
}
} // namespace refinement
