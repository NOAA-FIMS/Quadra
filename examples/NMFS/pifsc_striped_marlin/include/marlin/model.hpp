#pragma once
#include "core/model/quadra_model.hpp"
#include "likelihood.hpp"
#include "model/parameter.hpp"
namespace marlin {
// Joint penalized likelihood, with recruitment deviations optimized explicitly.
// The main deviation vector sums to zero; its final element is dependent.
class Model : public quadra::QuadraModel<Model> {
public:
  Data data;
  std::vector<int> free;
  explicit Model(Data d) : data(std::move(d)) {
    for (size_t i = 0; i < data.parameters.size(); ++i)
      if (data.parameters[i].phase > 0 && i != 97)
        free.push_back(int(i));
    if (free.size() != 223)
      throw std::runtime_error("independent parameter count");
  }
  std::vector<std::string> parameter_names_impl() const {
    std::vector<std::string> n;
    for (int i : free)
      n.push_back(data.parameters[i].name);
    return n;
  }
  std::vector<double> initial_vector() const {
    std::vector<double> x;
    for (int i : free) {
      const auto &p = data.parameters[i];
      if (!(p.value > p.lower && p.value < p.upper))
        throw std::runtime_error("boundary seed: " + p.name);
      x.push_back(std::log((p.value - p.lower) / (p.upper - p.value)));
    }
    return x;
  }
  quadra::ParameterVector initial_parameters() const {
    quadra::ParameterVector params;
    auto x = initial_vector();
    for (size_t i = 0; i < x.size(); ++i)
      params.add(quadra::Parameter(data.parameters[free[i]].name, x[i]));
    return params;
  }
  template <class T> std::vector<T> decode(const std::vector<T> &x) const {
    if (x.size() != free.size())
      throw std::runtime_error("coordinate dimension");
    std::vector<T> p;
    for (auto &s : data.parameters)
      p.push_back(T(s.value));
    for (size_t j = 0; j < x.size(); ++j) {
      int i = free[j];
      const auto &spec = data.parameters[i];
      p[i] = T(spec.lower) + T(spec.upper - spec.lower) * logistic(x[j]);
    }
    p[97] = T(0);
    for (int i = 28; i < 97; ++i)
      p[97] -= p[i];
    if (p[97] < -5 || p[97] > 5)
      throw std::runtime_error("dependent deviation outside bounds");
    return p;
  }
  template <class T> T operator()(const std::vector<T> &x) const {
    return Likelihood<T>(data, decode(x)).total;
  }
  template <class T>
  T evaluate_impl(const std::vector<T> &x,
                  quadra::ModelReportContext &ctx) const {
    T result = (*this)(x);
    ctx.report("objective", result);
    return result;
  }
};
} // namespace marlin
