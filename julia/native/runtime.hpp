#pragma once
#include <cstdint>
#include <limits>
#include <memory>

namespace {
using ExactEvaluator =
    quadra::stats::ExactLaplaceEvaluator<LaplaceModelAdapter>;
using ExactResult = quadra::stats::ExactLaplaceResult;
using ObjectiveResult = quadra::LaplaceObjectiveResult;

quadra::ParameterPartition runtime_partition(int n, const int *indices,
                                             int nr) {
  if (n <= 0 || nr <= 0 || nr >= n)
    throw std::invalid_argument("runtime requires fixed and random parameters");
  quadra::ParameterPartition partition;
  std::vector<bool> random(n, false);
  for (int j = 0; j < nr; ++j) {
    if (indices[j] < 0 || indices[j] >= n || random[indices[j]])
      throw std::invalid_argument("invalid or duplicate random index");
    random[indices[j]] = true;
    partition.random_indices_m.push_back(indices[j]);
  }
  for (int i = 0; i < n; ++i)
    if (!random[i])
      partition.fixed_indices_m.push_back(i);
  return partition;
}

bool valid_objective(const ObjectiveResult &r) {
  return r.converged_m && r.logdet_ok_m && std::isfinite(r.laplace_objective_m);
}
std::vector<std::pair<int, int>>
runtime_pattern(const Eigen::SparseMatrix<double> &H) {
  std::vector<std::pair<int, int>> out;
  out.reserve(H.nonZeros());
  for (int c = 0; c < H.outerSize(); ++c)
    for (Eigen::SparseMatrix<double>::InnerIterator e(H, c); e; ++e)
      out.emplace_back(e.row(), e.col());
  return out;
}

// One owner for the model, mode, primal/reverse tapes, Hdot workspaces and
// structured logdet state. No model/data reconstruction in the evaluation loop.
struct JuliaLaplaceRuntime {
  LaplaceModelAdapter model;
  quadra::ParameterPartition partition;
  quadra::LaplaceObjectiveOptions options;
  quadra::laplace::ExactLaplaceGradientEngineOptions engine_options;
  std::unique_ptr<ExactEvaluator> exact;
  std::unique_ptr<quadra::laplace::SparseHuuFactorization> solve_factor;
  std::vector<double> random, theta;
  std::vector<std::pair<int, int>> pattern;
  ExactResult cached;
  ObjectiveResult rejected;
  std::string optimizer_message;
  bool has_value = false, has_gradient = false;
  std::int64_t values = 0, gradients = 0, hits = 0, rebuilds = 0;
  std::int64_t previous_objective_rebuilds = 0, previous_hdot_rebuilds = 0;
  std::int64_t previous_symbolic = 0, previous_numeric = 0, previous_mixed = 0;
  std::int64_t inner_hessians = 0, inner_values = 0, inner_rejections = 0;
  double objective_ms = 0., gradient_ms = 0., factorization_ms = 0.;
  double sensitivity_ms = 0., hdot_ms = 0., trace_ms = 0.;

  JuliaLaplaceRuntime(const double *p, int n, const double *data, int nd,
                      const int *indices, int nr, int constant, int iterations,
                      double tolerance, int workers, int quadratic, int primal)
      : model{make_model<QuadraJuliaModel>(data, nd)},
        partition(runtime_partition(n, indices, nr)) {
    if (iterations <= 0 || !(tolerance > 0) || !std::isfinite(tolerance) ||
        workers < 0)
      throw std::invalid_argument("invalid runtime solver options");
    options.include_constant_m = constant != 0;
    options.newton_m.max_iterations_m = iterations;
    options.newton_m.gradient_tolerance_m = tolerance;
    options.compute_mixed_derivatives_m = true;
    options.newton_m.quadratic_objective_m = quadratic != 0;
    options.newton_m.primal_backtracking_m = primal != 0;
    engine_options.hdot_workers = workers;
    // A zero derivative at the discovery point is not proof of structural
    // inactivity. Preserve every fixed direction for correctness by default.
    engine_options.discover_active_directions = false;
    engine_options.dense_hdot_bandwidth = -1; // Never silently approximate.
    auto split =
        quadra::split_parameters(std::vector<double>(p, p + n), partition);
    random = split.random_m;
    exact.reset(new ExactEvaluator(model, split.fixed_m, random, partition,
                                   options, engine_options));
    // Discovery already solved this conditional mode. Reuse the native state
    // when assembling the initial value cache instead of cold-solving it again.
    random = exact->random_mode();
    auto initial = exact->evaluate_objective(split.fixed_m, random, false);
    ++values;
    objective_ms += initial.total_ms_m;
    inner_hessians += initial.newton_hessian_evaluations_m;
    inner_values += initial.newton_value_evaluations_m;
    inner_rejections += initial.newton_rejected_value_trials_m;
    if (!valid_objective(initial))
      throw std::runtime_error(initial.message_m);
    pattern = runtime_pattern(initial.hessian_random_m);
    store_value(std::move(initial));
  }

  void store_value(ObjectiveResult result) {
    theta = result.fixed_m;
    random = result.u_hat_m;
    cached = ExactResult();
    cached.objective = std::move(result);
    has_value = true;
    has_gradient = false;
    solve_factor.reset();
  }

  // Reference-returning hot path avoids copying H_uu and all latent outputs
  // just to return a scalar/gradient across the FFI boundary.
  const ObjectiveResult &update_objective(const std::vector<double> &fixed,
                                          const std::vector<double> &guess) {
    if (has_value && fixed == theta) {
      ++hits;
      return cached.objective;
    }
    auto result = exact->evaluate_objective(fixed, guess, false);
    ++values;
    objective_ms += result.total_ms_m;
    inner_hessians += result.newton_hessian_evaluations_m;
    inner_values += result.newton_value_evaluations_m;
    inner_rejections += result.newton_rejected_value_trials_m;
    if (valid_objective(result)) {
      store_value(std::move(result));
      return cached.objective;
    }
    rejected = std::move(result);
    return rejected;
  }

  bool same_pattern(const Eigen::SparseMatrix<double> &H) const {
    if (static_cast<size_t>(H.nonZeros()) != pattern.size())
      return false;
    size_t slot = 0;
    for (int c = 0; c < H.outerSize(); ++c)
      for (Eigen::SparseMatrix<double>::InnerIterator e(H, c); e; ++e, ++slot)
        if (pattern[slot].first != e.row() || pattern[slot].second != e.col())
          return false;
    return true;
  }
  void rebuild_exact(const std::vector<double> &fixed,
                     const std::vector<double> &mode) {
    std::unique_ptr<ExactEvaluator> replacement(new ExactEvaluator(
        model, fixed, mode, partition, options, engine_options));
    previous_objective_rebuilds += exact->objective_tape_rebuild_count();
    previous_hdot_rebuilds += exact->hdot_tape_rebuild_count();
    previous_mixed += exact->mixed_evaluation_count();
    previous_symbolic += exact->gradient_symbolic_analysis_count();
    previous_numeric += exact->gradient_numeric_factorization_count();
    exact = std::move(replacement);
    ++rebuilds;
  }
  void prepare_exact(const ObjectiveResult &objective) {
    if (objective.tape_rebuilt_m || !same_pattern(objective.hessian_random_m)) {
      rebuild_exact(objective.fixed_m, objective.u_hat_m);
      pattern = runtime_pattern(objective.hessian_random_m);
    }
  }
  void update_gradient(const ObjectiveResult &objective) {
    if (has_gradient && has_value && objective.fixed_m == theta) {
      ++hits;
      return;
    }
    if (!valid_objective(objective))
      throw std::runtime_error("Laplace evaluation failed: " +
                               objective.message_m);
    prepare_exact(objective);
    auto result = exact->evaluate_from_objective(objective);
    ++gradients;
    gradient_ms += result.timings.total_ms;
    factorization_ms += result.timings.factorization_ms;
    sensitivity_ms += result.timings.mode_sensitivity_ms;
    hdot_ms += result.timings.hdot_ms;
    trace_ms += result.timings.trace_ms;
    if (!result.success)
      throw std::runtime_error("exact marginal gradient failed");
    for (double g : result.gradient)
      if (!std::isfinite(g))
        throw std::runtime_error("nonfinite exact marginal gradient");
    theta = result.objective.fixed_m;
    random = result.objective.u_hat_m;
    // The input may alias cached.objective; it is no longer read after this
    // move.
    cached = std::move(result);
    has_value = has_gradient = true;
    solve_factor.reset();
  }

  // Adapter contracts used by Quadra's native optimizer. Failed objective
  // trials are returned for backtracking; accepted exact gradients are reused.
  ObjectiveResult evaluate_objective(const std::vector<double> &fixed,
                                     const std::vector<double> &guess,
                                     bool = false) {
    return update_objective(fixed, guess);
  }
  ExactResult evaluate_from_objective(const ObjectiveResult &objective) {
    if (!valid_objective(objective)) {
      ExactResult failed;
      failed.objective = objective;
      return failed;
    }
    update_gradient(objective);
    return cached;
  }
  ExactResult evaluate(const std::vector<double> &fixed) {
    if (has_gradient && has_value && fixed == theta) {
      ++hits;
      return cached;
    }
    return evaluate_from_objective(update_objective(fixed, random));
  }
  void ensure(const std::vector<double> &fixed, bool gradient) {
    if (has_value && fixed == theta && (!gradient || has_gradient)) {
      ++hits;
      return;
    }
    const auto &objective = update_objective(fixed, random);
    if (!valid_objective(objective))
      throw std::runtime_error("Laplace evaluation failed: " +
                               objective.message_m);
    if (gradient)
      update_gradient(objective);
  }

  quadra::laplace::SparseHuuFactorization &factor() {
    if (!solve_factor)
      solve_factor.reset(new quadra::laplace::SparseHuuFactorization(
          cached.objective.hessian_random_m));
    return *solve_factor;
  }
};

template <class Function> int runtime_call(Function &&function) noexcept {
  try {
    last_error.clear();
    function();
    return 0;
  } catch (const std::exception &e) {
    last_error = e.what();
  } catch (...) {
    last_error = "unknown C++ exception";
  }
  return 1;
}
JuliaLaplaceRuntime &runtime_cast(void *p) {
  if (!p)
    throw std::invalid_argument("null Laplace runtime");
  return *static_cast<JuliaLaplaceRuntime *>(p);
}
} // namespace

QUADRA_EXPORT int
quadra_jl_runtime_create(const double *p, int n, const double *data, int nd,
                         const int *indices, int nr, int constant,
                         int iterations, double tolerance, int workers,
                         int quadratic, int primal, void **out) noexcept {
  return runtime_call([&] {
    *out = new JuliaLaplaceRuntime(p, n, data, nd, indices, nr, constant,
                                   iterations, tolerance, workers, quadratic,
                                   primal);
  });
}
QUADRA_EXPORT void quadra_jl_runtime_destroy(void *p) noexcept {
  delete static_cast<JuliaLaplaceRuntime *>(p);
}
QUADRA_EXPORT int quadra_jl_runtime_evaluate(void *p, const double *fixed,
                                             int nf, int order, double *value,
                                             double *gradient,
                                             double *mode) noexcept {
  return runtime_call([&] {
    auto &r = runtime_cast(p);
    if (nf != static_cast<int>(r.partition.n_fixed()) || order < 0 || order > 1)
      throw std::invalid_argument(
          "runtime evaluation dimension/order mismatch");
    r.ensure(std::vector<double>(fixed, fixed + nf), order == 1);
    *value = r.cached.objective.laplace_objective_m;
    if (order == 1 && gradient)
      std::copy(r.cached.gradient.begin(), r.cached.gradient.end(), gradient);
    if (mode)
      std::copy(r.random.begin(), r.random.end(), mode);
  });
}
QUADRA_EXPORT int quadra_jl_runtime_reset(void *p, const double *mode,
                                          int nr) noexcept {
  return runtime_call([&] {
    auto &r = runtime_cast(p);
    if (nr != static_cast<int>(r.partition.n_random()))
      throw std::invalid_argument("mode dimension mismatch");
    r.random.assign(mode, mode + nr);
    r.has_value = r.has_gradient = false;
    r.solve_factor.reset();
  });
}
QUADRA_EXPORT int quadra_jl_runtime_diagnostics(void *p, std::int64_t *counts,
                                                double *times) noexcept {
  return runtime_call([&] {
    auto &r = runtime_cast(p);
    const auto &o = r.cached.objective;
    const auto &t = r.cached.timings;
    std::int64_t c[] = {
        r.values,
        r.gradients,
        r.hits,
        r.previous_objective_rebuilds +
            static_cast<std::int64_t>(r.exact->objective_tape_rebuild_count()),
        r.previous_hdot_rebuilds +
            static_cast<std::int64_t>(r.exact->hdot_tape_rebuild_count()),
        static_cast<std::int64_t>(r.exact->hdot_worker_count()),
        static_cast<std::int64_t>(r.partition.n_random()),
        static_cast<std::int64_t>(r.partition.n_fixed()),
        static_cast<std::int64_t>(o.hessian_random_m.nonZeros()),
        o.backend_m.bandwidth,
        o.newton_iterations_m,
        r.rebuilds,
        r.previous_symbolic + static_cast<std::int64_t>(
                                  r.exact->gradient_symbolic_analysis_count()),
        r.previous_numeric +
            static_cast<std::int64_t>(
                r.exact->gradient_numeric_factorization_count()),
        r.previous_mixed +
            static_cast<std::int64_t>(r.exact->mixed_evaluation_count()),
        r.inner_hessians,
        r.inner_values,
        r.inner_rejections,
        static_cast<std::int64_t>(r.exact->trace_workspace_bytes())};
    std::copy(std::begin(c), std::end(c), counts);
    double v[] = {o.mode_solve_ms_m,  o.logdet_ms_m,
                  t.factorization_ms, t.mode_sensitivity_ms,
                  t.hdot_ms,          t.trace_ms,
                  t.total_ms,         o.gradient_norm_random_m,
                  r.objective_ms,     r.gradient_ms,
                  r.factorization_ms, r.sensitivity_ms,
                  r.hdot_ms,          r.trace_ms};
    std::copy(std::begin(v), std::end(v), times);
  });
}
QUADRA_EXPORT const char *quadra_jl_runtime_backend(void *p) noexcept {
  return p ? quadra::laplace::ToString(static_cast<JuliaLaplaceRuntime *>(p)
                                           ->cached.objective.backend_m.backend)
           : "closed";
}
QUADRA_EXPORT const char *quadra_jl_runtime_structure(void *p) noexcept {
  return p ? quadra::laplace::ToString(
                 static_cast<JuliaLaplaceRuntime *>(p)
                     ->cached.objective.backend_m.structure)
           : "closed";
}
QUADRA_EXPORT int quadra_jl_runtime_hessian(void *p, int nnz, int *outer,
                                            int *inner,
                                            double *values) noexcept {
  return runtime_call([&] {
    auto &H = runtime_cast(p).cached.objective.hessian_random_m;
    if (nnz != H.nonZeros())
      throw std::invalid_argument("Hessian buffer dimension mismatch");
    std::copy(H.outerIndexPtr(), H.outerIndexPtr() + H.outerSize() + 1, outer);
    std::copy(H.innerIndexPtr(), H.innerIndexPtr() + nnz, inner);
    std::copy(H.valuePtr(), H.valuePtr() + nnz, values);
  });
}
QUADRA_EXPORT int quadra_jl_runtime_solve(void *p, const double *rhs, int nr,
                                          double *out) noexcept {
  return runtime_call([&] {
    auto &r = runtime_cast(p);
    if (nr != static_cast<int>(r.partition.n_random()))
      throw std::invalid_argument("solve dimension mismatch");
    const Eigen::VectorXd result = r.factor().solve(
        Eigen::VectorXd(Eigen::Map<const Eigen::VectorXd>(rhs, nr)));
    std::copy(result.data(), result.data() + nr, out);
  });
}
QUADRA_EXPORT int quadra_jl_runtime_optimize(
    void *p, const double *initial, int nf, int max_iterations, int memory,
    double tolerance, double direction_norm, double *fixed, double *gradient,
    double *objective, int *iterations, int *converged) noexcept {
  return runtime_call([&] {
    auto &r = runtime_cast(p);
    if (nf != static_cast<int>(r.partition.n_fixed()))
      throw std::invalid_argument("fit dimension mismatch");
    quadra::stats::LaplaceOptimizerOptions options;
    options.max_iterations = max_iterations;
    options.memory = memory;
    options.gradient_tolerance = tolerance;
    options.maximum_direction_norm = direction_norm;
    options.step_tolerance = 0.0;
    const auto result = quadra::stats::optimize_laplace_runtime(
        r, std::vector<double>(initial, initial + nf), options);
    if (result.fixed.size() != static_cast<size_t>(nf) ||
        result.gradient.size() != static_cast<size_t>(nf) ||
        !std::isfinite(result.objective))
      throw std::runtime_error("Native optimizer failed: " + result.message);
    std::copy(result.fixed.begin(), result.fixed.end(), fixed);
    std::copy(result.gradient.begin(), result.gradient.end(), gradient);
    r.optimizer_message = result.message;
    *objective = result.objective;
    *iterations = result.iterations;
    *converged = result.converged ? 1 : 0;
    // Ensure the exported cached state is the returned point, not a rejected
    // trial.
    r.cached = result.evaluation;
    r.theta = result.fixed;
    r.random = result.random_mode;
    r.has_value = r.has_gradient = true;
    r.solve_factor.reset();
  });
}

QUADRA_EXPORT int quadra_jl_runtime_mode(void *p, double *mode) noexcept {
  return runtime_call([&] {
    auto &r = runtime_cast(p);
    std::copy(r.random.begin(), r.random.end(), mode);
  });
}

QUADRA_EXPORT const char *
quadra_jl_runtime_optimizer_message(void *p) noexcept {
  return p ? static_cast<JuliaLaplaceRuntime *>(p)->optimizer_message.c_str()
           : "closed";
}

QUADRA_EXPORT int quadra_jl_runtime_retape(void *p, const double *fixed,
                                           int nf) noexcept {
  return runtime_call([&] {
    auto &r = runtime_cast(p);
    if (nf != static_cast<int>(r.partition.n_fixed()))
      throw std::invalid_argument("retape dimension mismatch");
    const std::vector<double> point(fixed, fixed + nf);
    r.rebuild_exact(point, r.random);
    r.random = r.exact->random_mode();
    r.has_value = r.has_gradient = false;
    r.ensure(point, false);
    r.pattern = runtime_pattern(r.cached.objective.hessian_random_m);
  });
}
