# Main Hawaiian Islands Deep 7 (2024)

This example establishes an original-backend reference for the public
[2024 Deep 7 base-case assessment](https://github.com/noaa-pifsc/Deep7-2024-WPSAR).
A converged original JAGS reference, native Quadra likelihood and derivatives,
and five-start native mode fitting are implemented and validated. Five-chain
native posterior sampling also passes comparison against the accepted JAGS
reference. Sensitivity ensembles and projection workflows remain future work.
This is not an official assessment or management product.

The public input bundle contains annual catch in pounds for 1949–2023, the FRS
commercial index, the BFISH survey index, log standard errors and base-case
settings. There are 75 catch years, 74 FRS observations and seven BFISH observations.
The model is a JABBA Bayesian Pella–Tomlinson production model with estimated
shape, rather than SS3 or the mako model's piecewise production function.

Run from this directory:

```sh
make fetch
make record-intake
```

`make fetch` downloads only the files listed in `reference/source_manifest.json`
and verifies SHA-256 checksums. Existing changed files are rejected. Cached
upstream sources remain ignored under `data/raw`. The assessment commit is
`83a22491ee89c069cebbdc8adec76a1ba068b17f`; the required JABBA `v2.2.9.1` tag and
`PIFSC-dev` branch both resolved to `750760eb2dc425db219e8479d900cfbb3b2f4a39` when
inspected. The tag is pinned by the assessment's Codespaces configuration.

Preparation executes the exact `build_jabba()` call extracted from the pinned
assessment script, using its unmodified input-builder and model-writer functions.
It converts catch to million pounds and preserves missing indices. It writes
`build/jbinput.rds`, the generated original `build/JABBA.jags`, processed CSVs and
prior parameters. Base R suffices for this stage; installing the full JABBA R
package is unnecessary. `reference/intake` records the processed observations,
prior centers/log standard deviations, input counts and generated-model hash.

The upstream model estimates catch error with log SD 0.13 in every year. FRS
receives additional observation variance; BFISH uses its supplied errors and the
small fixed floor. The model includes a 2024 one-step-ahead population state
using 2023 catch. Process means have the source floor of 0.001; population,
process SD, additional observation SD and K have the source's soft penalties.
Prior centers and scale transformations follow the actual upstream functions,
including the r input's use as log SD and the grid-based shape center 0.806.
Lognormal centers are reported as centers, not relabelled as arithmetic means.

To run the original model with an installed JAGS CLI:

```sh
make baseline JAGS=/path/to/jags
```

The default schedule preserves three chains, 50,000 burn-in iterations, 100,000
sampling iterations and thinning by 10 from the assessment script (150,000 total
iterations), plus an explicit 1,000-iteration adaptation phase. Initial values
use the source initialization distributions and R seed 123. Explicit JAGS seeds
are 1001–1003. This direct CLI workflow targets the original generated model but
does not claim identical random draws to the upstream R2jags frontend. Data
serialization uses the legacy JAGS `.Dim` format and checks the numeric roundtrip
to machine precision. Model equations are not rewritten for the reference run.

On macOS, `make runtime` can build JAGS 4.3.2 under `build/tools`, without changing
system installations or R libraries. It verifies the official source tarball hash
and uses Apple clang and Accelerate. The optional GLM module is omitted because
it needs a Fortran compiler; the unmodified default `basemod` and `bugs` modules
used by this model remain enabled. The Accelerate Fortran symbol convention is
specified explicitly. Runtime version, build configuration and executable/module
hashes are recorded in `build/runtime_manifest.json`. Other platforms should
supply a normally installed JAGS CLI. Base R plus `coda` and `posterior` are
required for reference summaries.

The original schedule completed but failed the stricter acceptance gates used
here: maximum rank-normalized R-hat was 1.0157, minimum bulk ESS 125.9 and
minimum tail ESS 191.0 across 313 monitored quantities. The 2,000-burn-in,
4,000-sampling pilot also failed. Neither is an accepted posterior reference.
The accepted longer run retains manageable output sizes without weakening those gates:

```sh
make record-baseline BURNIN=100000 ITERATIONS=1000000 THIN=100
```

Acceptance requires R-hat below 1.01 and bulk/tail ESS above 500 for every
monitored quantity. Failed attempts write diagnostics under `build` and return a
failure status. `record-baseline` archives only passing reference summaries,
settings, trace plots and hashes; large raw chains remain ignored. Final sampler
states are saved for potential future continuation. Original and pilot failure
diagnostics are retained separately when an accepted reference is recorded.

The accepted run uses 100,000 burn-in and 1,000,000 sampling iterations per
chain, thinning by 100, and retains 10,000 draws per chain. Across 313 monitored
quantities, maximum R-hat is `1.00088`, minimum bulk ESS `773.3` and minimum tail
ESS `1280.6`. It is a new reference run of the public generated model, not an
assertion that every summary exactly reproduces the report's random realization.
The failed pilot and original iteration schedule are archived under
`reference/baseline/attempts`. See the
[chain traces](reference/baseline/trace.png).

The native model uses 159 unconstrained log coordinates: K, r, psi, shape,
process precision, additional FRS observation precision, two catchabilities,
76 population states and 75 latent catches. Log-transform Jacobians are included.
The missing index observations and auxiliary posterior-predictive CPUE nodes
are integrated out; their stochastic realizations are not extra native parameters.
Uniform catchability bounds are retained as hard support checks. Other population,
K and variance limits retain their source soft penalties. AD graphs must be
rebuilt when parameter-dependent floors or penalty branches can change.

```sh
make native-check
make check-fit
make record-native
```

`native-check` verifies 636 automatic derivatives at four coordinate vectors,
including active floor/penalty branches and invalid catchability support. A
diagnostic JAGS model retains all original parent equations and evaluates
normalized `logdensity.*` terms at the same fixed parameters. It subtracts the
expected density inside JAGS before CODA output, preserving residual precision
beyond CODA's six-significant-digit output. The ordinary JAGS deviance is also
checked at its available precision. All four source residuals are below
`3.5e-10`, including the extreme low-K test. The generated diagnostic model is
reconstructible in `build`; its hash is archived instead of distributing another
copy of generated upstream code.

`check-fit` runs five deterministic starts and requires a fresh gradient norm at
most `1e-5`. L-BFGS alone reached the same objective but stalled above that gate.
The recorded solver therefore applies local Newton refinement using a symmetric
finite-difference Hessian of AD gradients (step `1e-5`). It requires positive
curvature, limits the step norm to 0.1, and accepts only a substantial gradient
reduction with objective change no larger than a `1e-9` numerical allowance.
All five runs require one refinement step and finish with gradient norms below
`1.3e-8`, reaching objective `-344.578646030708` with spread below `4e-13`.
The fitted points pass another 795 derivative checks and their JAGS density
residuals are below `8e-13`. L-BFGS-only failures are preserved separately.
This validates a joint mode in the chosen log coordinates; it is not a posterior
mean, coordinate-invariant mode, global-optimum proof or native posterior check.

`record-native` archives observations in the native schema, the coordinate map,
point/gradient comparisons and fit checkpoints under `reference/native`. It also
checks that the generated model matches the accepted original-backend reference.
After fetching and preparing once, the compiled programs require no R or JAGS
at runtime. They can also run directly on the archived native input:

```sh
make build/deep7 build/fit_deep7
./build/deep7 0 reference/native/model_input.txt
./build/fit_deep7 reference/native/model_input.txt
```

The first program invocation evaluates a test point and checks its derivatives; the second
fits all five starts. Both write scratch results under `build`. The native
schema currently supports this two-index base-case layout only. These commands
do not implement the assessment's full sensitivity suite or forecasting workflow.

Native posterior sampling uses the same 159 log coordinates and includes all
transformation Jacobians already validated above. It rebuilds AD graphs on every
evaluation because production floors and penalty branches depend on parameters.
The default NUTS run uses five chains, 4,000 warmup iterations and 4,000 retained
draws per chain, dense mass adaptation, target acceptance 0.995 and maximum tree
depth 15. Starts are jittered by SD 0.02 around the accepted native mode, using
initialization seed 65423 and sampler seed 99173. The workflow records actual
starting vectors, settings and chain diagnostics. These seeds and trajectories
are independent of the original JAGS reference run.

```sh
make posterior-check
make record-posterior
```

These targets require prepared upstream inputs and a JAGS CLI for the oracle
replay; use `JAGS=/path/to/jags` when necessary. The standalone sampler itself
needs only the archived native input and fitted coordinates:

```sh
make build/sample_deep7
./build/sample_deep7 4000 4000 build/posterior
```

`make sample` additionally verifies accepted input/fit fingerprints beforehand.
`WARMUP` and `SAMPLES` override iteration counts without changing acceptance gates.
`make compare-posterior` and `make replay-posterior` rerun analysis on existing
native draws without resampling. The committed original JAGS summaries suffice
for posterior comparisons; the large original JAGS chains need not be rerun.

The 1,000-warmup/1,000-sample pilot failed mixing checks (maximum R-hat 2.122,
minimum bulk ESS about 6.6, one chain with BFMI 0.250), despite zero divergences.
Its diagnostics are retained under `reference/posterior/attempts`. The accepted
longer run passes both raw-coordinate and 313-quantity posterior health checks.
Across physical parameters, latent states, latent catches and derived reference
quantities, maximum R-hat is 1.00475, minimum bulk ESS 954.8 and minimum tail ESS
1328.7. The raw-coordinate minima are 949.6 and 1323.5. Every chain has BFMI above
0.418, zero divergences, zero tree-depth hits and zero mass-update failures.

All 313 posterior means are within five combined Monte Carlo standard errors of
the accepted original JAGS estimates; the largest difference is 3.675. Every
relative SD difference is below 15% (largest 9.60%). Quantile differences are
also reported. These are numerical comparison gates, not proof of equality of
all posterior features. The JAGS reference has three chains and 30,000 retained
draws; Quadra has five chains and 20,000 retained draws. Their effective sample
sizes and Monte Carlo errors, rather than equal raw sample counts, enter the
comparison.

Twenty-five native posterior points, five per chain, are independently reevaluated
through the accepted JAGS density oracle. The largest density residual is
`1.28e-12`. All 3,975 automatic-gradient/finite-difference checks at those points
pass. The replay verifies that each probe corresponds to its recorded chain and
iteration and that its density matches the stored native draw. Oracle execution
uses scratch copies of the existing validation scripts, preserving mode-fit
artifacts. Input/output fingerprints reject stale comparison or replay evidence
before archiving. Full native draws and generated JAGS probe models remain
ignored under `build`.

See the [posterior intervals](reference/posterior/parameter_intervals.png),
[native traces](reference/posterior/native_traces.png) and
[relative trajectories](reference/posterior/relative_trajectories.png).
Intervals are 90% posterior intervals, not posterior-predictive observation bands.
The biomass trajectory includes the model's latent 2024 one-step-ahead state;
the harvest ratio is H/Hmsy, not the state-dependent H/HCR management diagnostic.
This validation covers the public base-case posterior, without an assessment
sensitivity ensemble, posterior-predictive checks or scenario projections.

Upstream assessment code is supplied under the NOAA notice in its `LICENSE.md`.
The JABBA package declares `License: EUPL` in its `DESCRIPTION`; its unmodified
sources and generated model remain in the ignored cache/build directories.
JAGS is separately distributed under GPL-2. See the pinned upstream repositories
for the original authorship and licensing notices.
