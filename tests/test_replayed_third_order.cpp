#include "../core/autodiff.hpp"
#include "../include/quadra/stats/laplace.hpp"
#include <iostream>
#include <stdexcept>
DECLARE_ADGRAPH();
void primitive_weights() {
  quadra::TapeContext tape;
  quadra::ADScope scope(tape.graph);
  auto x = quadra::to_ad(std::vector<double>{1.2});
  const auto a = exp(x[0]), b = log(x[0]), c = sqrt(x[0]), d = 1.0 / x[0];
  for (double point : {2.4, 0.7, 1.8}) {
    quadra::set_value(x[0], point);
    tape.forward();
    const double expected[] = {std::exp(point), 2 / std::pow(point, 3),
                               0.375 / std::pow(point, 2.5),
                               -6 / std::pow(point, 4)};
    const had::VertexId ids[] = {a.varId, b.varId, c.varId, d.varId};
    // 1/x records a reciprocal node followed by a constant multiply.
    const auto reciprocal = tape.graph.vertices[d.varId].left;
    const had::VertexId actual_ids[] = {ids[0], ids[1], ids[2], reciprocal};
    for (int i = 0; i < 4; ++i)
      if (std::abs(tape.graph.vertices[actual_ids[i]].toW - expected[i]) >
          1e-11 * (1 + std::abs(expected[i])))
        throw std::runtime_error(
            "replay retained a stale unary third derivative");
  }
}
struct PoissonGroups {
  std::vector<double> y{2, 5, 12, 3, 8, 15, 9, 4};
  template <class C> void initialize(C &) {}
  template <class T, class C> T evaluate(const std::vector<T> &p, C &) const {
    T value = T(0);
    const T precision = exp(T(-2) * p[1]);
    for (size_t i = 0; i < y.size(); ++i) {
      const T u = p[2 + i], eta = p[0] + u;
      value += T(.5) * precision * u * u + p[1] + exp(eta) - T(y[i]) * eta;
    }
    return value;
  }
};
int main() {
  primitive_weights();
  PoissonGroups model;
  quadra::ParameterPartition partition;
  partition.fixed_indices_m = {0, 1};
  for (int i = 0; i < 8; ++i)
    partition.random_indices_m.push_back(2 + i);
  quadra::LaplaceObjectiveOptions options;
  options.newton_m.gradient_tolerance_m = 1e-11;
  quadra::laplace::ExactLaplaceGradientEngineOptions engine;
  engine.hdot_workers = 1;
  engine.discover_active_directions = false;
  quadra::stats::ExactLaplaceEvaluator<PoissonGroups> evaluator(
      model, {1.0, -.2}, std::vector<double>(8), partition, options, engine);
  for (const auto &p : std::vector<std::vector<double>>{
           {1., -.2}, {2.2, -.9}, {.5, .1}, {1., -.2}}) {
    const auto result = evaluator.evaluate(p);
    Eigen::Vector2d expected = Eigen::Vector2d::Zero();
    const double precision = std::exp(-2 * p[1]);
    for (size_t i = 0; i < model.y.size(); ++i) {
      const double u = result.objective.u_hat_m[i], rate = std::exp(p[0] + u),
                   H = rate + precision;
      if (std::abs(rate - model.y[i] + precision * u) > 1e-8)
        throw std::runtime_error("mode does not satisfy independent score");
      expected[0] += rate - model.y[i] + .5 * rate * (1 - rate / H) / H;
      expected[1] += 1 - precision * u * u +
                     .5 * (rate * 2 * precision * u / H - 2 * precision) / H;
    }
    if (!result.success || std::abs(result.gradient[0] - expected[0]) > 1e-8 ||
        std::abs(result.gradient[1] - expected[1]) > 1e-8)
      throw std::runtime_error(
          "reused exact gradient differs from analytic Poisson marginal score");
  }
  std::cout << "PASS: refreshed unary third derivatives and repeated nonlinear "
               "marginal scores\n";
}
