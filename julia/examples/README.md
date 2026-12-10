# Quadra.jl example suite

Each example pairs a C++ objective template (`suite/<name>.hpp`) with a Julia
script (`suite/<name>.jl`) that supplies data, compiles the model, checks the
math, and reports results. This follows the paired template/script organization
of [TMB's example collection](https://kaskr.github.io/adcomp/Introduction.html).
The suite runs independently of R or TMB and does not claim TMB API compatibility
or benchmark parity.

## Run it

From the Quadra repository root:

```bash
julia --project=. julia/examples/run_all.jl
```

If Bash cannot find `julia`, use the Juliaup installation directly:

```bash
"$HOME/.juliaup/bin/julia" --project=. julia/examples/run_all.jl
```

Run one script or select a subset:

```bash
julia --project=. julia/examples/suite/linear_regression.jl
julia --project=. julia/examples/run_all.jl random_intercept local_level
```

Run package tests, which include the entire suite:

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```

A C++17 compiler is required; `CXX` selects its executable. Models compile into
unique temporary libraries on each run. `compile_model` also offers an opt-in
`cache_dir` for repeated builds; the teaching scripts use fresh builds.
Compilation dominates these small
examples' runtime. No packages beyond Julia standard libraries are required.
The original `normal.jl` remains a minimal evaluation-only introduction.

## Examples and checks

| Name | Workflow | Independent validation |
| --- | --- | --- |
| `normal_fit` | Estimate normal mean and SD; Hessian SEs; delta method for SD | Closed-form MLEs and SEs |
| `linear_regression` | Fit intercept, slope, residual SD; predictions and SEs | Ordinary least squares and analytic covariance |
| `poisson_regression` | Fit a log-link count GLM; report expected counts | Score equations and Fisher information |
| `logistic_regression` | Fit grouped binomial responses; stable likelihood | Score equations, information matrix, extreme logits |
| `random_intercept` | Integrate four group effects; fit mean and random-effect SD with observation SD held known | Exact multivariate normal likelihood, conditional modes, analytic marginal MLE |
| `local_level` | Integrate a drifting latent random walk; fit drift with noise SDs held known; report smoothed states | Independent Kalman likelihood and Gaussian conditioning |
| `poisson_random_effect` | Integrate one shared Gaussian intercept in a Poisson model at fixed hyperparameters | Refined numerical quadrature; explicit Laplace approximation error |

All examples use deterministic data. Every template's joint gradient and Hessian
are checked by central finite differences away from the optimum. Fitting examples
require successful convergence and print estimates, objective, gradient norm,
iterations, and standard errors. Failed assertions cause a nonzero process exit.
The non-Gaussian example checks an approximation tolerance; Gaussian examples
check equality to numerical precision.

## Supplying data from Julia

`compile_model(...; data=vector)` copies a finite Float64 vector into the model
handle. On every evaluation, the bridge passes those values to the C++ model's
constructor:

```cpp
explicit QuadraJuliaModel(const std::vector<double>& data);
```

The model may instead remain default-constructible if no data is supplied.
Each template documents its data layout and parameter order. For example:

```julia
using Quadra
x = [-1.0, 0.0, 1.0, 2.0]
y = [0.3, 1.2, 1.6, 2.8]
model = compile_model("julia/examples/suite/linear_regression.hpp";
                      nparameters=3, data=vcat(x, y))
try
    println(evaluate(model, [1.0, 0.5, log(0.3)]))
finally
    close(model)
end
```

## Random effects and derivatives

`laplace(model, full_parameters; random=[...])` takes **one-based** random-effect
indices. Entries outside that index list stay fixed; entries within it give the
initial mode guess. Returned modes follow the supplied index order. This calls
Quadra's native random-effect Newton solver and Hessian/log-determinant machinery.
A failed mode solve or invalid Hessian throws instead of reporting a successful
marginal likelihood.

```julia
# For random_intercept.hpp with four groups:
full = vcat(1.0, log(0.25), log(0.8), zeros(4))
result = laplace(model, full; random=collect(4:7))
# result.value, result.random_mode, result.joint_value, result.logdet,
# result.gradient_norm, result.iterations
```

The Laplace value is `joint_at_mode + logdet(H_uu)/2 - n_random*log(2π)/2`.
All suite templates include density normalization constants. The native
`gradient` and `hessian` functions always differentiate the **joint** objective.
The current Julia bridge returns marginal values and modes, without marginal
AD derivatives. The two marginal fitting scripts explicitly use finite
differences of Laplace values. Their standard errors also use numerical marginal
Hessians. These small examples prioritize independent checks over speed.

`suite/common.jl` contains the educational damped Newton optimizer, derivative
checks, and inverse-Hessian uncertainty calculations. The optimizer uses an
Armijo line search and regularizes indefinite Hessians. It reports failed
convergence explicitly. It is example support code, not a general fitting API.
SEs use likelihood curvature in the coordinates being fitted; positive SDs are
modeled on log scales, and `normal_fit` demonstrates the delta method explicitly.
