# North Pacific swordfish: Quadra + Julia

**Running this for the first time?** Start with the
[recipient quickstart](QUICKSTART.md). The handoff ZIP includes the local input;
`julia julia/examples/swordfish/run.jl` sets up dependencies and produces the
uncertainty report in one command.

A full-model, repository-only example with a seven-part assessment report and
an optional eighth uncertainty-audit section.
The Julia entry point compiles the existing `swordfish::SwordfishModel`, calls
`Quadra.evaluate` and `Quadra.fit`, and exports fresh biological reports and
management reference points through the assessment's C++ reporting functions.
It does not replace the seasonal model with a simplified Julia surrogate.

## Run

The commands below are the manual setup route. The launcher above automates
these steps and enables uncertainty by default; `assessment.jl` retains its
faster point-estimate default unless `--uncertainty true` is supplied.

To prepare a fresh local handoff ZIP (including current source changes, the
exact ignored input and optional completed reference reports):

```bash
python3 julia/examples/swordfish/package_handoff.py \
  --output output/handoff/QuadraSwordfish-for-Jon.zip \
  --reference output/swordfish-julia/assessment-uncertainty
```

Use a new ZIP filename on subsequent builds. This command prepares a file; it
does not send it or publish source. The focused bundle excludes Git history,
virtual environments, native binaries, raw SS3 files and unrelated run outputs.
`HANDOFF_MANIFEST.json` lists source-file hashes, the input identity and whether
local working-tree changes were included. A normal Git clone needs the example
changes committed/pushed separately and the ignored input supplied explicitly.

From the repository root, with Julia 1.10+ and a C++17 compiler:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
python3 -m venv .venv-swordfish-report
.venv-swordfish-report/bin/python -m pip install -r julia/examples/swordfish/requirements.txt
julia --project=. julia/examples/swordfish/assessment.jl \
  --input examples/NMFS/pifsc_swordfish/build/native/swordfish.json \
  --output output/swordfish-julia/my-assessment \
  --python .venv-swordfish-report/bin/python
```

Python 3.11+ renders charts/reports; it does not evaluate or optimize the model.
On Windows, use the virtual environment's `Scripts/python.exe`. Keep the
environment outside the repository if preferred. Each run requires a **new**
output directory; existing assessments are never overwritten by the Julia
driver. Report-only regeneration intentionally replaces report/chart files:

```bash
.venv-swordfish-report/bin/python julia/examples/swordfish/report.py \
  output/swordfish-julia/my-assessment
```

The default native JSON is a local, ignored input, not bundled in the Julia
package. If it is absent, follow the case's
[native-input guide](../../../examples/NMFS/pifsc_swordfish/docs/NATIVE_INPUT.md)
and [intake instructions](../../../examples/NMFS/pifsc_swordfish/README.md).
For example, from `examples/NMFS/pifsc_swordfish`, with the original local SS3
files available:

```bash
make pifsc_swordfish
./build/pifsc_swordfish --convert-ss3 \
  --data data/raw/swo2023_v004.dat \
  --control data/raw/swo2023_v007.ctl \
  --parameters data/raw/ss.par \
  --output build/native/my-swordfish.json
```

Supply that new JSON with `--input`. No network download or saved-output fallback
occurs in the example. This setup normally has 84 free coordinates; explicitly
set `--nparameters` if a supported input has a different estimation schema.
Use `--mode evaluate` to report an initial state without claiming convergence.
`--max-iterations` defaults to 200; `--tolerance` defaults to `1e-4` in the
infinity norm. A failed fit stops before exporting an assessment.

For a visible optimization demonstration from an already fitted input, add
`--start-offset 0.000001`. This adds a deterministic `0.000001*sin(i)` offset to each
independent bounded-logit coordinate before fitting and records it in the
manifest. The default offset is zero, preserving the supplied starts. Larger
offsets can be infeasible or need a higher iteration limit; no alternate start
is silently substituted.

## What you get

- `assessment.pdf`: a designed seven-part print report.
- `assessment.html`: a self-contained, offline report with embedded vector SVGs.
- `charts/*.svg` and `charts/*.png`: reusable publication-size figures.
- Native annual/seasonal trajectories, index fits, length-fit summaries,
  likelihood components, management reference points and assessment metadata.
- `objective_gradient.csv`, `run.toml`, `report_checks.json`, and the exact input
  JSON, including its SHA-256 identity and numerical verification results.

The native build cache lives in `output/swordfish-julia/native-cache`. Input JSON
bytes are runtime data, so changing observations or starts does not recompile
the wrapper. A thread-local immutable C++ model cache avoids repeatedly parsing
unchanged input. C++ bridge calls remain subject to the owning model's normal
lifetime/locking contract. The additional reporting exports are example-local;
they are not a new supported Quadra ABI.

## Confidence bands

Add `--uncertainty true` to a fit for fresh pointwise 95% local parameter
intervals: biomass/F ribbons, recruitment/deviation error bars, expected-index
and mean-length intervals, reference-point intervals, and a terminal joint
log-ratio confidence region.

```bash
julia --project=. julia/examples/swordfish/assessment.jl \
  --output output/swordfish-julia/my-uncertainty-assessment \
  --python .venv-swordfish-report/bin/python \
  --start-offset 0.000001 --uncertainty true
```

Uncertainty is opt-in (default `false`) and requires a converged `--mode fit`.
The existing C++ reference-point machinery forms the full joint Hessian by
centered differences of exact AD gradients at steps `1e-4` and `5e-5`. Symmetry,
step agreement, positive definiteness and parameter-SE stability must pass
before inversion. No ridge, eigenvalue clipping, diagonal approximation or
previous-run covariance is used. Fresh covariance and reference Jacobians are
returned in memory and reused for historical quantities, avoiding a second
Hessian calculation.

Historical quantities use the native annual-reporting helper. Two-step output
Jacobians retain profiled catchability and the main recruitment constraint.
Every covariance entry is retained in `J V J'`. SSB/SSB at MSY, F/F at MSY and
SSB/SSB0 differentiate both numerator and denominator. Positive quantities use
log-scale Wald endpoints; signed log recruitment deviations use identity-scale
endpoints. The terminal region is a bivariate 95% Wald contour in log-ratio
space, rather than a stock-status probability.

New outputs include `historical_uncertainty.csv`, both historical Jacobians,
`reference_coordinate_covariance.csv`, both Hessians/reference Jacobians,
reference-point intervals/covariance, `terminal_log_ratio_covariance.csv`, and
numerical validation summaries. The renderer independently reconstructs
variances, ratio derivatives, interval endpoints and fitted centers before
drawing bands. SE changes must be below `0.001`; historical SE comparisons use
a documented magnitude-relative `1e-7` denominator floor for nearly fixed
outputs. That floor changes no variance or confidence endpoint.

These are pointwise local parameter intervals, conditional on fixed biology,
fixed hyperparameters, supplied observations and the joint penalized-likelihood
model. They are not simultaneous bands or future-prediction intervals.
Expected-index intervals exclude new-observation noise. Future process,
bootstrap and model-selection uncertainty are not included. Input-conditioned
quantities can have negligible bands. Indefinite or unstable curvature stops
the calculation rather than being silently repaired.

## Interpretation

This preserves the case's **joint penalized likelihood**. Recruitment deviations
are optimized coordinates, including a dependent sum-zero final main deviation;
they are not Laplace-integrated random effects. Native bounded-logit coordinates
are optimization transforms, without an added density Jacobian. The example
uses the input's explicit starts, which may already be fitted, and does not
claim cold-start recovery or global optimality. Julia currently uses its joint
fit path (Optim BFGS with Quadra's exact C++ gradient), not the native mixed-effect
L-BFGS path. The full 84-coordinate Hessian is not constructed by default.

The supplied setup reconstructs 1975-2021 using the repository's 2023 PIFSC/ISC
model implementation. It is a research example, not an official assessment of
current stock status. Historical ratios use terminal-biology/fishing-pattern
MSY reference points. Without `--uncertainty true`, the report provides point
estimates only. Neither mode supplies stock-status probabilities, projections,
bootstrap or future process uncertainty. Index residuals and mean-length plots are screening
diagnostics, not calibrated goodness-of-fit tests or full composition checks.

Before rendering, the example checks a centered directional difference against
the exact gradient. The report builder verifies input identity, the gradient
norm, annual-year coverage, the main-deviation constraint, and likelihood totals
against the Julia run. These checks complement scientific model review.

The example is optional and is not part of the nine-example lightweight suite
or the installed package payload: it requires this repository's assessment
headers and local input. See the existing case documentation for licensing,
provenance, model equations and SS3 comparisons.
