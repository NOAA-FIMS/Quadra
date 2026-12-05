# North Pacific shortfin mako (2024)

This example ports the representative model `0020_5.B.B.J.EC2_0` from the
[ISC Shark Working Group assessment reproduction repository](https://github.com/N-DucharmeBarth-NOAA/2024-npo-sma-taf).
It is a Quadra implementation for validation, not an official assessment product.

The source is a Bayesian state-space surplus-production model in Stan, rather
than SS3. The selected scenario uses the Japanese index (column 5), baseline
productivity, depletion and shape priors, the JABBA-derived process-error prior,
and the representative script's catch series and fishing-mortality scale.
The source ensemble contains other scenarios; this example covers one.

Run `make test` to prepare the public inputs, compile the standalone C++ evaluator,
and check all 63 automatic derivatives against centered finite differences.
R is needed for preparation, including the source's seeded simulation and `nlminb`
calculation of the process-error prior. The compiled evaluator reads only
`build/model_input.txt`; it does not require R or Stan at runtime.
Run `make stan-check` for an independent objective and gradient comparison with
the archived upstream Stan program at three coordinate vectors (requires `rstan`
and its compiler toolchain). The third vector raises initial depletion to exercise
the upper production branch. Recorded results in `reference/validation` show a
maximum objective difference of `1.71e-13` and gradient difference of `1.43e-14`.
All 189 finite-difference checks also pass. These checks establish a matched
evaluator, not a fitted assessment or a reproduced posterior.

On this workstation the R compiler needed Apple clang rather than the compiler
on the default PATH. The successful independent check used:

```sh
mkdir -p build
printf 'CXX17 = /usr/bin/clang++\nCXX17FLAGS = -O1\n' > build/Makevars
R_MAKEVARS_USER="$PWD/build/Makevars" make stan-check
```

The C++ coordinates follow Stan declaration order. Positive raw parameters are
exponentially transformed and their log Jacobians enter the objective. The target
is the negative unconstrained posterior density, including normalizing constants;
this choice must be retained for comparison with Stan's transformed target.
Posterior checks below address this representative model; no assessment-management
conclusions or forecasts are validated.

`make fit` optimizes the unconstrained posterior density from five deterministic
starting vectors. A start passes only when the optimizer reports convergence and
a fresh gradient evaluation has norm at most `1e-6`. Attempt files are written
under `build/fit`, including failed attempts. `make check-fit` additionally checks
each solution against Stan, runs independent R BFGS optimization of the original
Stan target from zero, and requires a positive definite numerical Hessian.
The compiler override shown above also applies to `make check-fit`.

The recorded five fits reach objective `379.811045643698` (spread below `2e-13`),
with gradient norms below `8.55e-7`. Independent Stan BFGS reaches the same
objective within `2e-12`; local Hessian eigenvalues range from `0.6886` to `217.19`.
This is a mode in the chosen unconstrained coordinates, including Jacobians.
It is not a coordinate-invariant estimate, a marginal posterior mode, or a
posterior mean. Positive curvature and repeated starts are local fit checks;
they do not establish posterior convergence.

`make sample` runs five Quadra NUTS chains, each with 2,000 warmup iterations
and 2,000 retained draws. `make sample-stan` independently samples the archived
Stan model. Both use dense mass adaptation, target acceptance `0.995`, maximum
tree depth 15, and jittered starts around the fitted unconstrained mode. Seeds
and initial states are recorded. Quadra rebuilds its AD graph at every evaluation
because production branches depend on the parameters. Replaying a fixed graph
would not preserve this model's target across branch changes.

`make posterior-check` runs both samplers and compares all 63 coordinates, seven
physical parameters, 29 annual depletion states and 28 catch predictions. Each
engine must have rank-normalized R-hat below `1.01`, bulk and tail ESS above 500,
BFMI above `0.3`, zero post-warmup divergences and zero tree-depth hits. Posterior
means must agree within five combined Monte Carlo standard errors; relative
standard-deviation differences must be below 15%. Quantile differences are also
reported. These are numerical comparison criteria, not proof that every
posterior feature agrees. Derived states are independently checked against
Stan's transformed parameters, and 25 Quadra posterior points are replayed
through the original Stan density.

The accepted runs pass all criteria across all 127 quantities. Quadra's maximum
R-hat is `1.00385`, minimum bulk ESS `1489.5` and minimum tail ESS `1890.2`;
Stan's are `1.00190`, `5112.0` and `4538.8`. Both have zero divergences and zero
depth hits. The largest mean difference is `3.70` combined Monte Carlo standard
errors. The initial 500-iteration pilot failed mixing checks, and a later Stan
run at target acceptance `0.99` had one divergence; their diagnostic records are
retained separately under `reference/posterior/attempts`.

`make record-posterior` archives successful diagnostics, summaries, predictive
figures and hashes under `reference/posterior`. Raw draws and the fitted Stan
object remain ignored under `build`. The compiler override above applies to
these targets too. `WARMUP` and `SAMPLES` can override iteration counts; health
thresholds remain fixed. R packages `rstan` and `posterior` are required for the
independent checks. Sampler seeds differ between engines, and neither run is
expected to reproduce the upstream assessment's exact random draws or thinning.

[Parameter distributions](reference/posterior/parameter_posteriors.png) and
[conditional predictive intervals](reference/posterior/posterior_predictive.png)
show the cross-engine agreement. Predictive replicates use the source lognormal
bias correction, fitted population states and profiled catchability. They are
in-sample conditional checks with observation noise; they do not simulate future
process errors or independently sample catchability. Missing indices and the last
catch unused by the likelihood are excluded. This remains a single-scenario
port, rather than the full assessment ensemble or a forecasting application.

Source snapshots and SHA-256 checksums are in `reference/upstream` and
`reference/source_manifest.json`, pinned to commit
`1b5613894237cc2f005ab48db9774841f4549f2d`. `scripts/prepare.R` reproduces the
relevant transformations in upstream `01_data.R` and `02a_model.R`: annual catch
aggregation, Chinese catch additions, within-index mean standardization, missing
values, fixed likelihood scales and priors. The last observed catch is retained
in the input but unused by the likelihood, matching the source's `T-1` transitions.
The model preserves the source's piecewise production equation and profiled
catchability calculation, including index-selection weights.

The upstream model, input preparation and derivative implementation are distributed
under GNU GPL version 3; see `reference/upstream/LICENSE` and the upstream copyright
notices. The bundled upstream files are unmodified.
