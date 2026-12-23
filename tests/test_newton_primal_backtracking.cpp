#include "../core/laplace/random_effect_newton.hpp"
#include <iostream>
#include <stdexcept>
int main() {
  quadra::ParameterPartition partition;
  partition.fixed_indices_m = {0};
  partition.random_indices_m = {1};
  quadra::RandomEffectNewtonOptions options;
  options.max_iterations_m = 100;
  options.gradient_tolerance_m = 1e-9;
  auto value = [](const std::vector<double> &u) {
    return std::exp(u[0]) - 20 * u[0] + 0.005 * u[0] * u[0];
  };
  auto evaluate = [&](const std::vector<double> &u) {
    quadra::RandomEffectHessianResult out;
    out.objective_value_m = value(u);
    out.random_m = u;
    out.full_m = {0., u[0]};
    out.gradient_random_m = {std::exp(u[0]) - 20 + 0.01 * u[0]};
    out.gradient_norm_m = std::abs(out.gradient_random_m[0]);
    out.hessian_random_m.resize(1, 1);
    out.hessian_random_m.insert(0, 0) = std::exp(u[0]) + 0.01;
    out.hessian_random_m.makeCompressed();
    return out;
  };
  options.primal_backtracking_m = false;
  const auto before = quadra::optimize_random_effects_newton_with_evaluator(
      {0.}, {-5.}, partition, options, evaluate, value);
  options.primal_backtracking_m = true;
  const auto after = quadra::optimize_random_effects_newton_with_evaluator(
      {0.}, {-5.}, partition, options, evaluate, value);
  if (!before.converged_m || !after.converged_m ||
      std::abs(before.u_hat_m[0] - after.u_hat_m[0]) > 1e-12 ||
      std::abs(before.objective_value_m - after.objective_value_m) > 1e-12 ||
      before.hessian_evaluations_m <= after.hessian_evaluations_m ||
      after.rejected_value_trials_m < 2 || before.value_evaluations_m != 0)
    throw std::runtime_error(
        "primal rejection changed mode or failed to save Hessians");
  const auto ordinary = quadra::optimize_random_effects_newton_with_evaluator(
      {0.}, {3.}, partition, options, evaluate, value);
  if (!ordinary.converged_m || ordinary.value_evaluations_m != 0)
    throw std::runtime_error(
        "ordinary Newton steps paid primal screening overhead");
  auto nonlinear_value = [](const std::vector<double> &u) {
    const double residual = 1.5 - std::exp(u[0]);
    return residual * residual / 0.08 + 0.125 * u[0] * u[0];
  };
  auto nonlinear = [&](const std::vector<double> &u) {
    quadra::RandomEffectHessianResult out;
    const double prediction = std::exp(u[0]);
    out.objective_value_m = nonlinear_value(u);
    out.random_m = u;
    out.full_m = {0., u[0]};
    out.gradient_random_m = {
        (prediction * prediction - 1.5 * prediction) / 0.04 + 0.25 * u[0]};
    out.gradient_norm_m = std::abs(out.gradient_random_m[0]);
    out.hessian_random_m.resize(1, 1);
    out.hessian_random_m.insert(0, 0) =
        (2 * prediction * prediction - 1.5 * prediction) / 0.04 + 0.25;
    out.hessian_random_m.makeCompressed();
    return out;
  };
  const auto damped = quadra::optimize_random_effects_newton_with_evaluator(
      {0.}, {-3.}, partition, options, nonlinear, nonlinear_value);
  if (!damped.converged_m || damped.gradient_norm_m > 1e-8 ||
      !damped.damping_was_used_m || damped.hessian_random_m.coeff(0, 0) <= 0)
    throw std::runtime_error(
        "scale-aware damping failed on nonlinear negative curvature");
  std::cout << "PASS: identical mode, Hessian sweeps "
            << before.hessian_evaluations_m << " -> "
            << after.hessian_evaluations_m << ", primal rejections "
            << after.rejected_value_trials_m << '\n';
}
