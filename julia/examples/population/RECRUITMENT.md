# Random recruitment deviations

This example fits 12 cohort-specific recruitment deviations, total mortality,
mean recruitment, and recruitment variability using Quadra's native C++ Laplace
engine from Julia. It extends the simple population-survival example with
repeated abundance observations across six ages for each cohort.

## Run

From the repository root:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. julia/examples/suite/recruitment_deviations.jl
# Or run as part of the suite:
julia --project=. julia/examples/run_all.jl recruitment_deviations
```

A C++17 compiler is required. The model template is
`../suite/recruitment_deviations.hpp`; native builds use the shared example cache.
The Julia controller is `../suite/recruitment_deviations.jl`.

## Model and conventions

For cohort `c` and age `a`:

```text
epsilon_c ~ Normal(0, sigma_R^2)
R_c = Rbar * exp(epsilon_c - sigma_R^2/2)
N_c,a = R_c * exp(-Z*(a-1))
log(Y_c,a) ~ Normal(log(N_c,a), sigma_obs^2)
```

The `-sigma_R^2/2` term defines `Rbar` as arithmetic mean recruitment under this
specific generative model. It is a parameterization choice, not a blanket
recommendation to apply bias adjustments in every stock assessment. A median
recruitment parameterization would omit that term consistently in simulation
and estimation. Recruitment integration is over Gaussian `epsilon`, so its
prior has no extra `log(R_c)` Jacobian. The lognormal **observation** density
does include `log(Y_c,a)`.

The observations use a fixed illustrative error realization. `sigma_obs=0.12`
is held known to isolate recruitment variation. Rows are cohorts, columns are
ages. These are multiple observations of each cohort as it ages, not independent
recruitment deviations for every observation. The example assumes constant total
mortality, no plus group, and no selectivity. It is a teaching model rather than
a full assessment. Natural and fishing mortality remain confounded in `Z=M+F`.

The lognormal mean convention is also described in the
[NOAA-hosted recruitment-distribution discussion](https://repository.library.noaa.gov/view/noaa/68288).

## Julia fitting interface

```julia
initial = vcat(log(0.2), log(9_000.0), log(0.3), zeros(12))
random = collect(4:15)
result = Quadra.fit(model, initial; quadratic_random=true,
                   random,
                   parameter_names=["log_Z", "log_Rbar", "log_sigma_R"],
                   likelihood=true,
                   tolerance=3e-5)
println(summary(result))

# Result parameters contain only the three fixed coordinates.
fitted = Quadra.laplace(model, vcat(result.parameters, zeros(12)); random)
deviations = fitted.random_mode
```

`random` uses unique one-based indices in the full joint parameter vector. Fixed
coordinates retain their original order; parameter names describe those fixed
coordinates. The native engine solves for the random-effect mode and evaluates
the Laplace objective. A persistent runtime reuses tapes and warm-starts the mode.
The outer optimizer uses exact native marginal gradients and native L-BFGS,
reported as `quadra_exact_laplace`. Optional fixed-parameter covariance uses
central differences of those exact gradients. Native solver failures raise errors.
Joint fitting without `random` continues to use native AD derivatives.

The example estimates recruitment variability by **integrating** random effects,
rather than treating all deviations as ordinary fixed parameters. The integrated
likelihood includes the random-Hessian log determinant and normalization terms.

## Independent checks and uncertainty

Because the observation model is linear Gaussian on the log scale and the
random effects enter linearly, the Laplace integral is exact here. The script
checks its value against a separately constructed multivariate normal marginal
density, its fitted parameters against closed-form MLEs, and its numerical
covariance against ForwardDiff differentiation of that exact marginal density.

It also checks the conditional shrinkage formula:

```text
shrinkage = sigma_R^2 / (sigma_R^2 + sigma_obs^2 / n_ages)
epsilon_hat_c = shrinkage * unshrunk_epsilon_c
Var(epsilon_c | data, fixed parameters) =
    1 / (1/sigma_R^2 + n_ages/sigma_obs^2)
```

Recruitment estimates are conditional means on the natural scale, with central
95% conditional intervals. Deviation estimates are conditional Gaussian modes
(equal to conditional means). These intervals condition on the fitted fixed
parameters; they do not include uncertainty in `Z`, `Rbar`, or `sigma_R`.
Fixed-parameter SEs in `summary(result)` are separate marginal-likelihood
curvature approximations on the fitted log scales.

## Plot

Use the optional plotting environment from the population walkthrough:

```bash
julia --project=julia/examples/population -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=julia/examples/population julia/examples/population/recruitment_plot.jl
```

The plot is saved to `build/julia-population/recruitment_deviations.png`. Its two
panels show cohort recruitment and deviation shrinkage, with the same conditional
interval convention described above. Pass an output filename to save elsewhere.

Possible next extensions are AR(1) recruitment deviations, missing or weakly
observed cohorts, and a spawning-biomass/recruitment relationship. Each changes
both the model and the appropriate validation references.

The recruitment objective is quadratic in the log recruitment deviations for
fixed mortality, mean recruitment, and recruitment variance. The example enables
`quadratic_random=true` to reuse conditional curvature during the Newton step.
This declaration concerns the entire joint objective in those random coordinates,
not merely the Gaussian recruitment prior. Poisson or nonlinear observation models
must retain the general mode solver unless they also satisfy this condition.
