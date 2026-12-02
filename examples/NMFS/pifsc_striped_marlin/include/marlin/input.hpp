#pragma once
#include "data.hpp"
#include <cmath>
#include <fstream>
#include <stdexcept>
namespace marlin {
inline Data imported_data(const std::string &path = "build/model_input.txt") {
  std::ifstream in(path);
  std::string magic;
  in >> magic;
  if (magic != "MARLIN_INPUT_V1")
    throw std::runtime_error("native input header: " + path);
  auto size = [&]() {
    int n = -1;
    in >> n;
    if (!in || n < 0 || n > 100000)
      throw std::runtime_error("input count");
    return n;
  };
  auto vector = [&]() {
    std::vector<double> v(size());
    for (auto &x : v) {
      if (!(in >> x) || !std::isfinite(x))
        throw std::runtime_error("invalid native numeric value");
    }
    return v;
  };
  Data d;
  d.parameters.resize(size());
  for (auto &p : d.parameters) {
    if (!(in >> p.name >> p.value >> p.lower >> p.upper >> p.phase) ||
        !std::isfinite(p.value) || !std::isfinite(p.lower) ||
        !std::isfinite(p.upper) || p.lower > p.upper || p.value < p.lower ||
        p.value > p.upper)
      throw std::runtime_error("invalid native parameter");
  }
  d.mortality = vector();
  d.rec_options = vector();
  d.length_bins = vector();
  d.weight_bins = vector();
  for (int f = 0; f < 16; ++f) {
    Selection s;
    if (!(in >> s.pattern >> s.mirror >> s.offset) ||
        (s.pattern != 1 && s.pattern != 5 && s.pattern != 24) ||
        s.offset < 2509 || s.offset > 2571)
      throw std::runtime_error("invalid native selection");
    d.selection.push_back(s);
  }
  int nf = size();
  for (int i = 0; i < nf; ++i) {
    int y, s, f, p;
    if (!(in >> y >> s >> f >> p) || y < 1952 || y > 2022 || s < 1 || s > 4 ||
        f < 1 || f > 15 || p < 100 || p > 2506)
      throw std::runtime_error("invalid native F mapping");
    d.f_parameters[{y, s, f}] = p;
  }
  for (auto *group :
       {&d.catches, &d.indices, &d.lengths, &d.ages, &d.weights,
        &d.length_controls, &d.age_controls, &d.age_error, &d.variance}) {
    int n = size();
    for (int i = 0; i < n; ++i)
      group->push_back(vector());
  }
  int end = 0;
  in >> end;
  if (!in || end != 999)
    throw std::runtime_error("truncated native input");
  if (in >> magic)
    throw std::runtime_error("trailing native input");
  if (d.parameters.size() != 2605 || d.mortality.size() != 11 ||
      d.selection.size() != 16)
    throw std::runtime_error("native dimensions");
  auto shape = [](const auto &group, size_t rows, size_t columns) {
    if (group.size() != rows)
      throw std::runtime_error("native table row count");
    for (const auto &r : group)
      if (r.size() != columns)
        throw std::runtime_error("native table width");
  };
  if (d.rec_options.size() != 13 || d.length_bins.size() != 63 ||
      d.weight_bins.size() != 95 || d.f_parameters.size() != 2407)
    throw std::runtime_error("native control dimensions");
  shape(d.catches, 4320, 5);
  shape(d.indices, 44, 5);
  shape(d.lengths, 460, 69);
  shape(d.ages, 75, 20);
  shape(d.weights, 296, 102);
  shape(d.length_controls, 16, 7);
  shape(d.age_controls, 16, 7);
  shape(d.age_error, 2, 11);
  shape(d.variance, 112, 3);
  return d;
}
} // namespace marlin
