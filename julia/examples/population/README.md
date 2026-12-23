# A Julia-defined population model

Run from the repository root:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. julia/examples/population_fit.jl
```

Use `"$HOME/.juliaup/bin/julia"` if Julia is not on your Bash PATH. This example
uses ForwardDiff for Julia AD and Optim for BFGS optimization. It needs no C++
compiler or native model cache. These new fitting APIs are local development
changes until they are committed and released.

## The workflow

```julia
using Quadra

struct PopulationModel{T}
    ages::Vector{Int}
    Z::T
    R₀::T
end

abundance(model::PopulationModel) =
    [model.R₀ * exp(-model.Z * (a-1)) for a in model.ages]

ages = collect(1:12)
log_errors = [0.05, -0.08, 0.10, -0.06, 0.02, -0.04,
              0.08, -0.07, 0.03, -0.02, 0.04, -0.05]
observed = abundance(PopulationModel(ages, 0.32, 10_000.0)) .* exp.(log_errors)
log_sd = 0.12 # Assumed known observation SD on the log scale.

function objective(θ)
    log_Z, log_R₀ = θ
    log_predicted = log_R₀ .- exp(log_Z) .* (ages .- 1)
    residual = (log.(observed) .- log_predicted) ./ log_sd
    # Full negative lognormal log-likelihood.
    0.5sum(abs2, residual) + length(observed)*log(log_sd*sqrt(2π)) + sum(log, observed)
end

result = Quadra.fit(objective, [log(0.2), log(8_000.0)];
                   parameter_names=["log_Z", "log_R0"],
                   likelihood=true, tolerance=1e-6)
println(summary(result))
model = PopulationModel(ages, exp(result.parameters[1]), exp(result.parameters[2]))
predicted = abundance(model)
```

The executable `population_fit.jl` generates these deterministic observations
from a known curve and log errors. It also checks fitted parameters and uncertainty
against an independent log-linear solution.

Only total mortality `Z = M + F` is identifiable from this abundance curve. To
estimate fishing mortality `F` separately, hold natural mortality `M` known or
supply additional information. The model assumes a simple survival curve with
no plus group, age-dependent selectivity, or recruitment deviations.

The observation SD is held known here. `likelihood=true` declares that the
objective is a negative log-likelihood and requests inverse-Hessian covariance.
The reported parameter SEs are on the log scale; the script uses the delta
method to report SEs for `Z` and `R₀`. A raw sum of squared errors alone should
not be declared a negative log-likelihood without appropriate scaling.
Observed values must be positive. The objective computes log abundance directly
to avoid underflow from taking the log of very small predicted abundance.

## Optional plot with Plots.jl

The plotting dependencies are kept in a separate example environment. From the
repository root, connect that environment to this local Quadra checkout:

```bash
julia --project=julia/examples/population -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=julia/examples/population julia/examples/population/plot.jl
```

This fits the model and writes `build/julia-population/population_fit.png`, with
observations, the fitted median abundance curve, and the generating curve on a
log abundance axis. Pass an output filename as the script's first argument to
save elsewhere. Plots is optional and is not a Quadra runtime dependency.

## Fitting API

`Quadra.fit` accepts Julia callables that support ForwardDiff's dual numbers.
The result exposes `parameters`, `objective`, `gradient_norm`, `iterations`,
`converged`, `message`, `derivative_backend`, `parameter_names`, `covariance`,
`standard_errors`, and `uncertainty_message`. Check convergence before using
estimates. Standard errors are absent by default; enable them only for a
negative log-likelihood. A singular/indefinite Hessian or failed convergence
leaves uncertainty unavailable and reports the reason.

`fit(compiled_model, initial)` uses the C++ engine's exact joint derivatives.
For random effects, use `fit(compiled_model, full_initial; random=indices)`;
it uses persistent exact native marginal gradients and native L-BFGS. See the
[recruitment deviations example](RECRUITMENT.md). Passing a Julia closure around
a native `laplace` call does not make that call ForwardDiff-compatible.
