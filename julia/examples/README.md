# Quadra.jl example suite

The native examples pair a C++ objective template (`suite/<name>.hpp`)
with a Julia script (`suite/<name>.jl`) that supplies data, compiles the model, checks the
math, and reports results. This follows the paired template/script organization
of [TMB's example collection](https://kaskr.github.io/adcomp/Introduction.html).
The suite runs independently of R or TMB and does not claim TMB API compatibility
or benchmark parity.

The optional [PIFSC swordfish assessment](swordfish/README.md) wraps the full
seasonal C++ model and creates PDF/HTML reports with SVG charts. It requires
the repository's assessment headers and local native input, so it is run
separately from this lightweight suite.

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
a native library on the first run and reuse cached builds on subsequent runs.
Each loaded model still gets a private temporary library copy. Compilation
usually dominates the first run of these small examples. Additional
Julia packages beyond the fitting dependencies are needed only for the optional
population plot. `Pkg.instantiate()` installs the declared fitting dependencies.
The original `normal.jl` remains a minimal evaluation-only introduction.

## Native build caching

All C++ example scripts, including `normal.jl`, enable persistent caching by
default. The Julia-only `population_fit` example needs no native compilation.
The cache lives under the first Julia depot:
`DEPOT_PATH[1]/scratchspaces/a6de9b82-84a7-49e5-99f8-e2df6a7c4f10/native`.
Nothing is written into the package source tree.

The first run compiles each model. Later runs preprocess the C++ source to check
all included headers, then reuse the native binary if its compiler, flags, and
preprocessed source match. Data and parameter changes do not require a rebuild.
The compiler is still required for this validation step.

Choose a cache directory or bypass caching from Bash:

```bash
QUADRA_CACHE_DIR=/tmp/quadra-cache julia --project=. julia/examples/run_all.jl
QUADRA_CACHE=0 julia --project=. julia/examples/normal.jl
```

In PowerShell, set `$env:QUADRA_CACHE_DIR` or `$env:QUADRA_CACHE` before running
Julia. Remove the selected cache directory to clear stored builds; the next run
will recreate it. See `cache.jl` for the shared example configuration.

## Examples and checks

| Name | Workflow | Independent validation |
| --- | --- | --- |
| `normal_fit` | Estimate normal mean and SD; Hessian SEs; delta method for SD | Closed-form MLEs and SEs |
| `linear_regression` | Fit intercept, slope, residual SD; predictions and SEs | Ordinary least squares and analytic covariance |
| `poisson_regression` | Fit a log-link count GLM; report expected counts | Score equations and Fisher information |
| `logistic_regression` | Fit grouped binomial responses; stable likelihood | Score equations, information matrix, extreme logits |
| `random_intercept` | Integrate four group effects; fit mean and random-effect SD with observation SD held known | Exact multivariate normal likelihood, conditional modes, analytic marginal MLE |
| `local_level` | Integrate a drifting latent random walk; fit drift with noise SDs held known; report smoothed states | Independent Kalman likelihood and Gaussian conditioning |
| `recruitment_deviations` | Fit total mortality, mean recruitment, and recruitment variability; integrate cohort effects | Exact Gaussian marginal density, closed-form MLEs, covariance, and shrinkage |
| `population_fit` | Fit a Julia-defined population survival model with `Quadra.fit`; transform likelihood SEs to natural scales | Independent log-linear solution and covariance; optional Plots output |
| `poisson_random_effect` | Integrate one shared Gaussian intercept in a Poisson model at fixed hyperparameters | Refined numerical quadrature; explicit Laplace approximation error |

All examples use deterministic data. Every C++ template's joint gradient and Hessian
are checked by central finite differences away from the optimum. Fitting examples
require successful convergence and print estimates, objective, gradient norm,
iterations, and standard errors. Failed assertions cause a nonzero process exit.
The non-Gaussian example checks an approximation tolerance; Gaussian examples
check equality to numerical precision.

The [population walkthrough](population/README.md) shows the Julia-only
`PopulationModel`, `Quadra.fit`, `summary(result)`, and optional plotting workflow.
Run it with `julia --project=. julia/examples/population_fit.jl`.

The [recruitment deviations walkthrough](population/RECRUITMENT.md) adds random
cohort effects through `Quadra.fit(model, full_initial; random=indices)` and shows
conditional recruitment uncertainty and shrinkage.

## Supplying data from Julia

`compile_model(...; data=vector)` copies a finite Float64 vector into the model
handle. Joint evaluations pass these values to the C++ constructor; persistent
`LaplaceModel` objects retain the constructed model:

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
All suite templates include density normalization constants. For a `CompiledModel`,
`gradient` and `hessian` differentiate the **joint** objective. For a persistent
`LaplaceModel`, `gradient` returns exact marginal AD derivatives and `hessian`
uses central differences of those gradients. `fit(model, initial; random=indices)`
uses the persistent exact path and native L-BFGS, as demonstrated in
`recruitment_deviations`. The older `random_intercept` and `poisson_random_intercept`
scripts retain explicit numerical marginal derivatives for independent checking.

`suite/common.jl` contains the educational damped Newton optimizer, derivative
checks, and inverse-Hessian uncertainty calculations. The optimizer uses an
Armijo line search and regularizes indefinite Hessians. It reports failed
convergence explicitly. It is example support code, not a general fitting API.
SEs use likelihood curvature in the coordinates being fitted; positive SDs are
modeled on log scales, and `normal_fit` demonstrates the delta method explicitly.
