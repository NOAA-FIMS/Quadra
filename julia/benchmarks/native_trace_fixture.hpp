#pragma once
#include "core/autodiff.hpp"
#include "core/laplace/reverse_hessian_trace_contraction.hpp"
#include <cmath>
#include <stdexcept>
// Controlled nonlinear contraction with a closed-form partial trace gradient.
struct NativeTraceFixture {
  int n, k;
  quadra::TapeContext tape;
  std::vector<quadra::AD> fixed, random;
  quadra::LaplaceGraphPlan plan;
  quadra::laplace::RandomHessianPattern pattern;
  std::vector<double> rates, inverse;
  NativeTraceFixture(int count, int fixed_count)
      : n(count), k(fixed_count), rates(n), inverse(n) {
    if (n <= 0 || k <= 0)
      throw std::invalid_argument("positive dimensions required");
    quadra::ADScope scope(tape.graph);
    fixed = quadra::to_ad(std::vector<double>(k, .05));
    random = quadra::to_ad(std::vector<double>(n, .1));
    quadra::AD objective(0.);
    for (int i = 0; i < n; ++i) {
      auto eta = fixed[0] + random[i];
      for (int j = 1; j < k; ++j)
        eta += fixed[j] * design(i, j);
      objective += exp(eta) + .25 * random[i] * random[i];
      pattern.emplace_back(i, i);
    }
    std::vector<had::VertexId> f, r;
    for (const auto &x : fixed)
      f.push_back(x.varId);
    for (const auto &x : random)
      r.push_back(x.varId);
    plan.Build(tape.graph, f, r, objective.varId);
    quadra::PropagateRandomHessianRestricted(tape.graph, plan);
    tape.graph.FreezeHessianTopology();
    update(.01);
  }
  double design(int i, int j) const {
    return j == 0 ? 1. : std::sin(.17 * (i + 1) * j) / std::sqrt(double(k));
  }
  void update(double phase) {
    had::g_ADGraph = &tape.graph;
    for (int j = 0; j < k; ++j)
      quadra::set_value(fixed[j], .05 * std::cos(j + .1 * phase));
    for (int i = 0; i < n; ++i) {
      const double u = .2 * std::sin(.11 * (i + 1) + phase);
      quadra::set_value(random[i], u);
      double eta = u;
      for (int j = 0; j < k; ++j)
        eta += fixed[j].val * design(i, j);
      rates[i] = std::exp(eta);
      inverse[i] = 1. / (rates[i] + .5);
    }
    tape.forward();
  }
  auto accessor() const {
    return [this](int row, int col) {
      if (row != col)
        throw std::runtime_error("fixture inverse is diagonal");
      return inverse[row];
    };
  }
  quadra::laplace::ReverseHessianTraceResult fresh() {
    return quadra::laplace::reverse_hessian_trace_contraction(
        tape.graph, plan, fixed, random, pattern, accessor());
  }
  const quadra::laplace::ReverseHessianTraceResult &
  reuse(quadra::laplace::ReverseHessianTraceWorkspace &workspace,
        std::size_t cap = 64U * 1024U * 1024U) {
    return quadra::laplace::reverse_hessian_trace_contraction(
        tape.graph, plan, fixed, random, pattern, accessor(), workspace, cap);
  }
  void check(const quadra::laplace::ReverseHessianTraceResult &result) const {
    if (result.input_gradient.size() != n + k)
      throw std::runtime_error("wrong trace gradient size");
    for (int j = 0; j < k; ++j) {
      double expected = 0.;
      for (int i = 0; i < n; ++i)
        expected += .5 * rates[i] * inverse[i] * design(i, j);
      if (std::abs(result.input_gradient[j] - expected) >
          1e-9 * (1 + std::abs(expected)))
        throw std::runtime_error("fixed trace score differs from closed form");
    }
    for (int i = 0; i < n; ++i)
      if (std::abs(result.input_gradient[k + i] - .5 * rates[i] * inverse[i]) >
          1e-10)
        throw std::runtime_error("random trace score differs from closed form");
  }
};
