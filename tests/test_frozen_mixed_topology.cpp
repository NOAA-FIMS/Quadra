#include "../core/laplace/random_effect_hessian.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

DECLARE_ADGRAPH();

struct NormalGroups {
  template <class Context> void initialize(Context &) {}
  template <class T, class Context>
  T evaluate(const std::vector<T> &p, Context &) const {
    T nll = T(0.0);
    for (int group = 0; group < 2; ++group) {
      const T u = p[3 + group];
      nll += T(0.5) * u * u / exp(T(2) * p[2]) + p[2];
      for (double y : {1.0 + group, 1.2 + group}) {
        const T residual = p[0] + u - T(y);
        nll += T(0.5) * residual * residual / exp(T(2) * p[1]) + p[1];
      }
    }
    return nll;
  }
};

int main() {
  NormalGroups model;
  quadra::ParameterPartition partition;
  partition.fixed_indices_m = {0, 1, 2};
  partition.random_indices_m = {3, 4};
  std::vector<double> fixed{1.0, std::log(0.3), std::log(0.5)};
  std::vector<double> random{0.05, -0.08};
  quadra::RandomEffectHessianWorkspace<NormalGroups> workspace(
      model, fixed, random, partition);
  workspace.Evaluate(fixed, random);
  // Deliberately freeze a random-only topology: mixed creation edges can be
  // absent. The mixed sweep must thaw/restart safely instead of reading freed
  // shared values. Reuse the same incomplete shared topology across copies:
  // a failed initializer must publish its fallback without poisoning once_flag.
  workspace.FreezeHessianTopology();
  auto *graph = had::g_ADGraph;
  const auto frozen = graph->sharedSoTopology;
  const auto frozen_values = graph->sharedSoValues;
  for (int repetition = 0; repetition < 3; ++repetition) {
    graph->sharedSoTopology = frozen;
    graph->sharedSoValues = frozen_values;
    const auto result =
        workspace.EvaluateFixedGradientMixedHessian(fixed, random);
    for (int group = 0; group < 2; ++group) {
      const double residual_sum =
          2 * (fixed[0] + random[group]) - (2.2 + 2 * group);
      const double expected[] = {2 / 0.09, -2 * residual_sum / 0.09,
                                 -2 * random[group] / 0.25};
      for (int j = 0; j < 3; ++j)
        if (std::abs(result.mixed_hessian_m(group, j) - expected[j]) > 1e-10)
          throw std::runtime_error(
              "mixed Hessian mismatch after frozen topology transition");
    }
  }
  std::cout << "Frozen mixed-topology regression passed\n";
}
