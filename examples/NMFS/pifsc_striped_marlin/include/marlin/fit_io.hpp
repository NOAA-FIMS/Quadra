#pragma once
#include "input.hpp"
#include <sstream>
namespace marlin {
inline Data
fitted_data(const std::string &path = "build/fitted_parameters.csv") {
  Data d = imported_data();
  std::ifstream in(path);
  std::string line;
  if (!std::getline(in, line) || line != "parameter,value")
    throw std::runtime_error("fitted parameter header");
  for (auto &spec : d.parameters) {
    if (!std::getline(in, line))
      throw std::runtime_error("incomplete fit");
    auto comma = line.find(',');
    if (comma == std::string::npos || line.substr(0, comma) != spec.name)
      throw std::runtime_error("fit parameter order");
    size_t used = 0;
    spec.value = std::stod(line.substr(comma + 1), &used);
    if (used != line.size() - comma - 1 || !std::isfinite(spec.value) ||
        spec.value < spec.lower || spec.value > spec.upper)
      throw std::runtime_error("fit parameter value");
  }
  if (std::getline(in, line))
    throw std::runtime_error("trailing fitted parameter");
  return d;
}
} // namespace marlin
