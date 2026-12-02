#pragma once
#include <array>
#include <map>
#include <string>
#include <tuple>
#include <vector>
namespace marlin {
constexpr int ages = 11, fleets = 16, fishing = 15, bins = 331;
// Canonical saved-vector offsets (verified against source labels in Python):
// MG 0..12, SR 13..17, early deviations 18..27, main 28..97, late/fore 98..99,
// F entries 100..2506, Q 2507..2508, length selection 2509..2572, age
// 2573..2604.
struct Parameter {
  std::string name;
  double value, lower, upper;
  int phase;
};
struct Selection {
  int pattern, mirror, offset;
};
struct Data {
  std::vector<Parameter> parameters;
  std::vector<double> mortality, rec_options, length_bins, weight_bins;
  std::vector<Selection> selection;
  std::map<std::tuple<int, int, int>, int> f_parameters;
  std::vector<std::vector<double>> catches, indices, lengths, ages, weights;
  std::vector<std::vector<double>> length_controls, age_controls, age_error,
      variance;
};
template <class T> using State = std::array<T, marlin::ages>;
template <class T> State<T> zero() {
  State<T> a;
  a.fill(T(0));
  return a;
}
} // namespace marlin
