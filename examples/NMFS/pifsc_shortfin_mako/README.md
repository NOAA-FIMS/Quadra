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
conclusions are validated; the extension below checks assessment-vintage projections.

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
port; it does not reproduce the full assessment ensemble.

`make extensions` uses the accepted posterior draws to compute source-convention
reference quantities and five-year projections; `make record-extensions` archives
successful checks and figures in `reference/extensions`. On a fresh checkout,
run `make record-posterior` first. The extension verifies checksums of the accepted
raw posterior inputs before using them. The native executable
`build/management [draws.csv] [output-directory] [optional-catch-multiplier]`
requires only the prepared native input and posterior coordinates at runtime.
R is used for validation, summaries and plotting. Source-helper replay also
requires R packages `data.table` and `magrittr`.

Reference quantities follow the upstream helper exactly: `MSY = m*K`,
`Pmsy = Dmsy*K`, `Umsy = m/Dmsy`, and `Fmsy_source = -log(1-Umsy)`.
Population and catch are in numbers. The source F diagnostic converts catch
divided by beginning-of-year population into `-log(1-U)`; it differs from the
fitted model's instantaneous F applied after production. Consequently, the
extension uses the source diagnostic for both numerator and denominator of its
F ratio. Population status refers to the fitted 2022 state, while the last fully
estimated catch/F diagnostic refers to 2021. No estimated 2022 F is invented.

Projection years are 2023–2027, relative to the 2024 assessment data, and are
illustrative scenarios. The first transition draws the unused observed 2022
catch with the source observation-error distribution and applies it to the
fitted 2022 population. All four policies share this bridge. Subsequent catches
are 0, 0.5, 1 or 1.5 times each draw's mean 2020–2022 catch, where the first two
catches are fitted and the last is the terminal catch draw. Catch is capped at
beginning population. The source forecast subtracts catch after production and
then applies process noise; this differs from the fitted model's timing and is
preserved for comparison. Process multipliers are independent mean-one
lognormal draws (`resample_raw_epsp="FALSE"`), rather than bootstrap resamples of
historical deviations. The same innovations are used across policy scenarios.
All 10,000 draws per engine propagate joint parameter/state uncertainty and new
process noise. Their quantiles, probabilities below source Pmsy, and catch-cap
frequencies are recorded; they are not management recommendations.

Nine reference quantities and 40 forecast quantity/scenario/year combinations
pass the same R-hat, ESS, mean and spread comparison gates used above (exactly
zero catch is treated as deterministic). For 32 actual Stan posterior draws,
the native reference quantities agree with the unmodified upstream helper to
`7.04e-15` relative error. Across 640 draw/policy/year cases, the forecast states
and catches agree to `1.66e-14`. The replay injects identical native innovations
into the source helper's RNG calls, leaving its equations unchanged. Input
fixtures and comparisons are archived. A deliberately extreme 1000-times catch
quota exposes negative/non-finite states in the source postprocessor; the native
extension rejects that run, and the test verifies this failure. It does not
silently clamp invalid states or include failed stress output among projections.
See the [projection figure](reference/extensions/projections.png) for accepted
scenario summaries.

`make projection-uncertainty` checks probability precision and separates three
sources of projection variance. Run `make record-extensions` first to establish
the accepted inputs; checksums prevent mixing results from different posterior
or projection runs. For each of 10,000 posterior draws per engine, the analysis
simulates 16 terminal-catch draws and 16 independent process trajectories per
catch draw. The same random streams couple scenarios and engines for comparison.
A separately implemented R projection kernel first reproduces all 400,000
accepted native forecast states/catches to relative error below `5.93e-14`.

The nested law of total variance separates uncertainty in posterior parameters
and the fitted state, the unmodelled 2022 catch, and subsequent process noise.
Finite inner-simulation variance is subtracted from the between-catch and
between-posterior estimates to avoid double counting. An exact finite-sample
ANOVA identity is checked independently (error below `9.84e-15`). Components must
be nonnegative and sum to the estimated total. These are Monte Carlo variance
estimates, not exact decompositions known without simulation. The separately
reported trajectories with mean terminal catch and unit process multipliers are
a diagnostic with no added future randomness; their spread is not equated to
variance of conditional posterior expectations in the nested decomposition.

Probability summaries report chain-aware mean ESS, R-hat and Monte Carlo standard
errors. All event-mean diagnostics pass R-hat below `1.01` and ESS above 500;
nested probability MCSE is below `0.01` in absolute probability units. Binary
event means use mean ESS rather than quantile tail ESS, which is undefined when
a tail quantile selects the entire binary sample. The original single-future and
new nested-future estimates agree within their numerical error, and all 40
cross-engine probability comparisons are within `1.77` combined MCSE. Error bars
show approximately 95% *numerical Monte Carlo error*, not credible bounds on
stock status. Shared posterior draws make the within-engine combined-MCSE check
conservative. Coupled innovations also mean cross-engine numerical-error bars
should not be interpreted as independent confidence statements.

`make record-projection-uncertainty` archives the checks and
[variance component figure](reference/projection_uncertainty/uncertainty_components.png)
and [probability figure](reference/projection_uncertainty/risk_probabilities.png).
For the illustrative 1x catch scenario in 2027, the Quadra variance estimates are
approximately 82.1% posterior parameter/state uncertainty, 17.7% future process
noise and 0.3% terminal-catch uncertainty. This describes the selected model and
projection convention; it does not include uncertainty across assessment
scenarios, alternative biological assumptions or forecast timing conventions.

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
