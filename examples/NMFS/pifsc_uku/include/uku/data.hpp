#pragma once
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
namespace uku {
constexpr int ages = 33, bins = 113, fleets = 7;
template <class T> using State = std::array<T, ages>;
struct Parameter {
  std::string name;
  double lower, upper, value;
  int phase;
};
struct Data {
  std::vector<Parameter> parameters;
  std::vector<std::array<double, 5>> catches, indices;
  std::vector<std::array<double, 39>> weights;
  std::array<double, 32> weight_bins;
  std::map<std::pair<int, int>, int> f_parameters;
};
inline Data load(const std::string &path = "build/model_input.txt") {
  std::ifstream f(path);
  Data d;
  std::string tag;
  int n;
  if (!(f >> tag >> n) || tag != "UKU1" || n != 496)
    throw std::runtime_error("native input header");
  for (int i = 0; i < n; ++i) {
    Parameter p;
    if (!(f >> p.name >> p.lower >> p.upper >> p.value >> p.phase) ||
        !std::isfinite(p.lower) || !std::isfinite(p.upper) ||
        p.lower > p.upper || !std::isfinite(p.value) || p.value < p.lower ||
        p.value > p.upper)
      throw std::runtime_error("native parameter");
    d.parameters.push_back(p);
  }
  auto read = [&](const std::string &name, int count, auto &v) {
    if (!(f >> tag >> n) || tag != name || n != count)
      throw std::runtime_error("native table: " + name);
    v.resize(n);
    for (auto &r : v)
      for (auto &x : r)
        if (!(f >> x) || !std::isfinite(x))
          throw std::runtime_error("native table value");
  };
  read("catches", 385, d.catches);
  read("indices", 125, d.indices);
  read("weights", 76, d.weights);
  if (!(f >> tag >> n) || tag != "weight_bins" || n != 32)
    throw std::runtime_error("weight bin count");
  for (auto &x : d.weight_bins)
    if (!(f >> x) || !std::isfinite(x))
      throw std::runtime_error("weight bins");
  if (f >> tag)
    throw std::runtime_error("trailing native input");
  std::set<std::pair<int, int>> catch_keys;
  for (auto &r : d.catches) {
    if (r[0] != std::floor(r[0]) ||
        (r[0] != -999 && (r[0] < 1948 || r[0] > 2023)) || r[1] != 1 ||
        r[2] != std::floor(r[2]) || r[2] < 1 || r[2] > 7 || r[3] < 0 ||
        r[4] <= 0 || !catch_keys.emplace(int(r[0]), int(r[2])).second)
      throw std::runtime_error("invalid catch row");
  }
  for (auto &r : d.indices)
    if (r[0] != std::floor(r[0]) || std::abs(r[0]) < 1948 ||
        std::abs(r[0]) > 2023 || r[1] != 1 ||
        !(r[2] == 1 || r[2] == 2 || r[2] == 3 || r[2] == 4 || r[2] == 7) ||
        r[3] <= 0 || r[4] <= 0)
      throw std::runtime_error("invalid index row");
  for (size_t i = 0; i < d.weights.size(); ++i) {
    auto &r = d.weights[i];
    double sum = 0;
    if (r[0] != 1 || r[1] != 1948 + double(i) || r[2] != 1 || r[3] != 1 ||
        r[4] != 0 || r[5] != 2 || r[6] <= 0)
      throw std::runtime_error("invalid weight header");
    for (size_t j = 7; j < r.size(); ++j) {
      if (r[j] < 0)
        throw std::runtime_error("negative composition");
      sum += r[j];
    }
    if (sum <= 0)
      throw std::runtime_error("empty composition");
  }
  for (size_t j = 0; j < d.weight_bins.size(); ++j)
    if (d.weight_bins[j] <= 0 ||
        (j && d.weight_bins[j] <= d.weight_bins[j - 1]))
      throw std::runtime_error("unordered weight bins");
  if (d.parameters[103].name != "Main_RecrDev_2022" ||
      d.parameters[14].name != "SR_LN(R0)" ||
      d.parameters[482].name != "Size_inflection_Com_DSH_Old(1)")
    throw std::runtime_error("parameter roles");
  for (int i = 107; i < 477; ++i) {
    int fleet, year, season;
    if (std::sscanf(d.parameters[i].name.c_str(), "F_fleet_%d_YR_%d_s_%d",
                    &fleet, &year, &season) != 3 ||
        fleet < 1 || fleet > 6 || year < 1948 || year > 2023 || season != 1 ||
        !d.f_parameters.emplace(std::make_pair(year, fleet - 1), i).second)
      throw std::runtime_error("F parameter mapping");
  }
  for (auto &r : d.catches)
    if (r[0] > 0 &&
        ((r[3] > 0) != (d.f_parameters.count({int(r[0]), int(r[2]) - 1}) > 0)))
      throw std::runtime_error("catch/F mapping");
  return d;
}
} // namespace uku
