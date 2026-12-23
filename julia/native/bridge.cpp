#include "core/autodiff.hpp"
#include "core/laplace/laplace_objective.hpp"
#include "include/quadra/stats/laplace.hpp"
#include "model.hpp"
#include <exception>
#include <string>
#include <type_traits>

DECLARE_ADGRAPH();

#if defined(_WIN32)
#define QUADRA_EXPORT extern "C" __declspec(dllexport)
#else
#define QUADRA_EXPORT extern "C" __attribute__((visibility("default")))
#endif

namespace {
thread_local std::string last_error;

template <class Model> Model make_model(const double *data, int ndata) {
  if constexpr (std::is_constructible_v<Model, const std::vector<double> &>) {
    const std::vector<double> values(data, data + ndata);
    return Model(values);
  } else {
    if (ndata != 0)
      throw std::invalid_argument("model does not accept a data vector");
    return Model();
  }
}

struct LaplaceModelAdapter {
  QuadraJuliaModel model;
  template <class Context> void initialize(Context &) {}
  template <class T, class Context>
  T evaluate(const std::vector<T> &p, Context &) const {
    return model.template evaluate<T>(p);
  }
};
} // namespace

QUADRA_EXPORT int quadra_jl_abi_version() noexcept { return 7; }

QUADRA_EXPORT const char *quadra_jl_error() { return last_error.c_str(); }

// order: 0=value, 1=gradient, 2=Hessian. Output Hessian is column major.
QUADRA_EXPORT int quadra_jl_evaluate(const double *p, int n, int order,
                                     const double *data, int ndata,
                                     double *value, double *gradient,
                                     double *hessian) noexcept {
  try {
    last_error.clear();
    if (n <= 0 || order < 0 || order > 2)
      throw std::invalid_argument("invalid dimension or derivative order");
    auto model = make_model<QuadraJuliaModel>(data, ndata);
    std::vector<double> parameters(p, p + n);
    if (order == 0) {
      *value = model.template evaluate<double>(parameters);
      return 0;
    }
    quadra::TapeContext tape;
    quadra::ADScope scope(tape.graph);
    auto x = quadra::to_ad(parameters);
    auto objective = model.template evaluate<quadra::AD>(x);
    *value = quadra::value_of(objective);
    if (order == 1)
      scope.backward_first_order(objective);
    else
      scope.backward(objective);
    for (int i = 0; i < n; ++i) {
      gradient[i] = scope.grad(x[i]);
      if (order == 2)
        for (int j = 0; j < n; ++j)
          hessian[i + n * j] = scope.hess(x[i], x[j]);
    }
    return 0;
  } catch (const std::exception &e) {
    last_error = e.what();
  } catch (...) {
    last_error = "unknown C++ exception";
  }
  return 1;
}

// Random indices use zero-based C indexing; order is preserved in mode output.
QUADRA_EXPORT int quadra_jl_laplace(const double *p, int n, const double *data,
                                    int ndata, const int *random_indices,
                                    int nr, int include_constant,
                                    int max_iterations, double tolerance,
                                    double *metrics, double *mode,
                                    int *iterations) noexcept {
  try {
    last_error.clear();
    if (n <= 0 || nr <= 0 || nr > n)
      throw std::invalid_argument("invalid Laplace dimensions");
    LaplaceModelAdapter model{make_model<QuadraJuliaModel>(data, ndata)};
    quadra::ParameterPartition partition;
    std::vector<bool> is_random(n, false);
    for (int j = 0; j < nr; ++j) {
      const int idx = random_indices[j];
      if (idx < 0 || idx >= n || is_random[idx])
        throw std::invalid_argument("invalid or duplicate random index");
      is_random[idx] = true;
      partition.random_indices_m.push_back(static_cast<size_t>(idx));
    }
    for (int i = 0; i < n; ++i)
      if (!is_random[i])
        partition.fixed_indices_m.push_back(i);
    const std::vector<double> full(p, p + n);
    const auto split = quadra::split_parameters(full, partition);
    quadra::LaplaceObjectiveOptions options;
    options.include_constant_m = include_constant != 0;
    options.compute_mixed_derivatives_m = false;
    options.newton_m.max_iterations_m = max_iterations;
    options.newton_m.gradient_tolerance_m = tolerance;
    const auto result = quadra::evaluate_laplace_objective(
        model, split.fixed_m, split.random_m, partition, options);
    if (!result.converged_m || !result.logdet_ok_m ||
        !std::isfinite(result.laplace_objective_m))
      throw std::runtime_error("Laplace evaluation failed: " +
                               result.message_m);
    metrics[0] = result.laplace_objective_m;
    metrics[1] = result.joint_objective_m;
    metrics[2] = result.log_det_hessian_m;
    metrics[3] = result.gradient_norm_random_m;
    for (int j = 0; j < nr; ++j)
      mode[j] = result.u_hat_m[j];
    *iterations = result.newton_iterations_m;
    return 0;
  } catch (const std::exception &e) {
    last_error = e.what();
  } catch (...) {
    last_error = "unknown C++ exception";
  }
  return 1;
}

#include "runtime.hpp"
