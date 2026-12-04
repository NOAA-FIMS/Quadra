# PIFSC southwest Pacific striped marlin: SS3 port workspace

This independently implements the public 2025 southwest Pacific striped marlin
CAAL development model in Quadra. Seasonal biology, initialization, population
dynamics, hybrid/estimated fishing mortality, and every nonzero SS3 likelihood
component match the saved reference. A joint Quadra fit converges from the saved
SS3 parameter estimates. This is not an official assessment or management product.

The starting point is the meeting's documented
[`12-CAAL-old-growth-SD` model](https://github.com/N-DucharmeBarth-NOAA/2025-swpo-mls-meeting/tree/7817e307ab0ceb6471c2aa2e8ffa470586f8af22/models/stock-synthesis/12-CAAL-old-growth-SD),
pinned to commit `7817e307ab0ceb6471c2aa2e8ffa470586f8af22`. It adds conditional
age-at-length data and growth estimation to `07-catch-uncertainty`.
This is a development model, not a claim about the final assessment base case.
The repository also contains many later alternatives. Source selection follows
the [meeting instructions](https://n-ducharmebarth-noaa.github.io/2025-swpo-mls-meeting/assets/instructions.html)
and its `code/12-CAAL-old-growth-SD.r` workflow.

## Native conversion and execution

```bash
make -C examples/NMFS/pifsc_striped_marlin pifsc_striped_marlin
examples/NMFS/pifsc_striped_marlin/build/striped_marlin --convert-ss3 \
  --data /path/to/data.ss --control /path/to/control.ss \
  --parameters /path/to/ss3.par --output /path/to/marlin.native
examples/NMFS/pifsc_striped_marlin/build/striped_marlin \
  --input /path/to/marlin.native --output /path/to/evaluation --mode evaluate
```

Conversion and native execution use only the C++ executable and explicitly
named inputs. Python, SS3 reports and benchmark fixtures are not runtime
requirements. Saved parameters are optional; see [NATIVE_INPUT.md](NATIVE_INPUT.md)
for supported settings, literal-control starts, fitting and source provenance.

## Run the benchmark workflow

From the Quadra repository root:

```bash
make -C examples/NMFS/pifsc_striped_marlin fetch
make -C examples/NMFS/pifsc_striped_marlin test
make -C examples/NMFS/pifsc_striped_marlin fit
```

For the longer local uncertainty, alternate-start, reference-point, and
projection validation:

```bash
make -C examples/NMFS/pifsc_striped_marlin extended-validation
```

The recorded start screen does **not** pass the strict robustness gate: two
starts converged, one reached a line-search precision limit, and lower-objective
points were found. All checked management predictions changed by less than
0.01 reference standard errors. The saved uncertainty remains conditional on
the preserved SS3 reproduction fit. The final extension command saves all
results and returns nonzero for that failed robustness gate. See the [extension results](reference/extensions/README.md).

A follow-up refinement found a lower, tightly stationary fit: objective
**837.143888552**, raw gradient norm **1.13e-9**. Nineteen nuisance-optimized
selectivity profiles, fresh two-step curvature, and recruitment process
simulations are retained in the [preferred-fit results](reference/refinement/README.md).
Rebuild its covariance and local/predictive intervals with:

```bash
make -C examples/NMFS/pifsc_striped_marlin preferred-assessment
```

This command also requires base R. Its combined predictive bands use local log
parameter effects plus nonlinear recruitment simulation. See
[REFINEMENT.md](REFINEMENT.md) for methods, limitations, and the discovery sequence.

Requires Python 3 (standard library) and a C++17 compiler. The example uses
Quadra and its vendored dependencies. Downloading also uses `curl` if Python
cannot verify TLS with its local certificate store; TLS verification remains
enabled. Set `CXX` and `CXXFLAGS` to select another compiler/build configuration.

`make test` runs seven intake safeguards, rejects five malformed native inputs,
checks 23,176 comparisons to SS3 printed
precision, and centered finite-difference checks of all 223 independent Quadra
derivatives at a perturbed parameter vector. `make fit` performs joint penalized
maximum likelihood from the saved SS3 start, independently checks the final
gradient, and publishes fitted scratch outputs only when the requested gradient
norm tolerance of 1e-4 is met. A failed fit writes `build/fit_attempt.json` and
returns nonzero without replacing fitted CSVs.

The recorded accepted fit has objective **837.2249942273**, compared with
**837.2249956659** in the supplied SS3 parameter header. Its final coordinate
gradient norm is **8.00e-5**. The source reports 224 active entries; enforcing the
main recruitment deviation sum constraint leaves 223 independent coordinates.
These are common-start reproduction results. The follow-up local curvature,
alternate-start, reference-point and projection workflow is documented in
[EXTENSIONS.md](EXTENSIONS.md).

The retained [validation results](reference/validation/README.md) include
likelihood components, fitted annual history, estimated parameter values,
comparison counts, derivative-check errors, and source/code hashes.

Useful individual targets:

```bash
make -C examples/NMFS/pifsc_striped_marlin audit-biology
make -C examples/NMFS/pifsc_striped_marlin audit-population
make -C examples/NMFS/pifsc_striped_marlin audit-likelihood
make -C examples/NMFS/pifsc_striped_marlin gradient
```

See [MODEL.md](MODEL.md) for equations, SS3 conventions, input mapping, and scope.

## Input intake and generated files

`fetch` downloads 13 public files from the pinned revision, verifies SHA-256,
refuses to replace differing local sources, and prepares the intake. Downloads
require network access. For an existing source bundle, run:

```bash
python3 examples/NMFS/pifsc_striped_marlin/scripts/intake.py \
  --source /path/to/12-CAAL-old-growth-SD --output /tmp/striped-marlin-intake
```

`reference/source_manifest.json` records paths, byte sizes, SHA-256, and Git blob
identities checked against the pinned upstream tree. Raw files remain local in
`data/raw/`, excluded from git. Generated files go to `build/intake/`:

- `observations.json`: original data and data-side controls, with source lines.
- `uninterpreted_controls.json`: active control, starter, forecast, and saved
  parameter tokens retained by the intake layer for provenance.
- `ss3_*.csv`: upstream summary, likelihood, SSB, recruitment, and biology tables.
  These are predictions/benchmarks, **not observations for fitting**.
- `intake.json` and `source_manifest.json`: audited dimensions and provenance.

The parser consumes the whole data file and its final `999`, checks row widths,
finite values, bin ordering, sample sizes, fleet references, and benchmark
consistency. It rejects unsupported optional data sections. Source comments are
retained in raw files; parsing follows active tokens. Literal escaped CRLFs in
the upstream r4ss exports are decoded only in the working text, never in the
hash-checked originals. Signed years, initialization catches, fractional sample
sizes, fleet names and all composition values are retained without rescaling.

## Confirmed structure

| Component | Source setting / rows |
| --- | --- |
| Historical period | 1952–2022 |
| Timing | Four three-month seasons, two subseasons |
| Population | One area, one sex, ages 0–10+ |
| Fleets | 15 catch fleets and one survey fleet |
| Catch observations | 4,320, including initialization rows; catch unit code 2 |
| Index observations | 44 |
| Length compositions | 460; 311 have excluded/negative years |
| Conditional age compositions | 75; 11 age bins and one ageing-error definition |
| Weight compositions | 296; one method, 95 bins, kg scale |
| Population length grid | 5–335 cm in 1 cm increments |

Fleet names that contain region numbers do not define separate population areas.
The narrative guide describes an annual conversion in an earlier stage; the
selected data file explicitly defines four seasons and takes precedence.

## Reference output and limitations

The saved report uses SS3 **3.30.23.1**, compiled December 5, 2024, with ADMB 13.2.
Its run is dated April 15, 2025. The saved parameter header reports 224 parameters,
objective **837.224995665933**, and maximum gradient **0.000103101912161708**.
The rounded report and summary objective is 837.225; terminal SSB is 1087.54 in
source units. Intake checks these values across independent output files.

The report records **one iteration, no requested Hessian**, and initialization
from `SS.PAR`. The distributed starter instead selects control-file values.
The summary contains 191 warnings; the raw warning file is retained. Therefore
the report's printed zero gradient and CSV zero standard deviations do not
establish optimization convergence or zero uncertainty. Reproducing this saved
evaluation and obtaining a fresh fit are separate validation tasks.

## Model outputs and remaining work

`build/model_input.txt` holds the normalized observations, controls, parameter
metadata, and explicitly identified saved starting vector. The C++ programs
read this file without reading any SS3 files or prediction tables. The Python
preparation step verifies the pinned original files before generating it.
`build/parameter_mapping.csv` labels all 2,605 original entries and checks saved
parameter values against report labels, control bounds, and phases. Prediction
fixtures are in separate `build/reference_*.csv` files and are consumed only by
Python comparison checks.

The successful fit produces:

- `build/fit_attempt.json`: convergence, objective, final gradient norm, and
  independent coordinate count.
- `build/fitted_parameters.csv`: all native parameters, including dependent
  main deviation and analytically profiled catchability.
- `build/fitted_annual.csv`: spawning biomass, recruitment, beginning-year
  biomass, and integrated apical F (sum of quarterly fleet F rates times 0.25).
  This raw integrated F is distinct from SS3's reported F/Fmsy ratio.
- `build/fitted_likelihood.csv`: all nonzero likelihood components and total.

The model estimates growth with the full differentiable biology path. It uses
no report-derived population states, catches, recruitment predictions, or
selectivity curves as model inputs. Recruitment deviations are joint optimized
parameters; no Laplace marginalization or transformation Jacobian is added.

The [extension workflow](EXTENSIONS.md) adds local curvature and uncertainty,
three covariance-scaled alternate starts, source-configured reference points,
and five deterministic projection experiments. The [refinement workflow](REFINEMENT.md)
adds selectivity profiles, a preferred checkpoint, and recruitment process
uncertainty. Control-initialized fits, wider start exploration, full nonlinear
parameter/process propagation, and scientific review remain separate tasks. The saved benchmark's initialization discrepancy and missing
Hessian remain source provenance issues; the fresh Quadra fit has its own
independent convergence check. A common-start likelihood reproduction alone
does not establish uniqueness, parameter identifiability, or assessment advice.

Upstream code is identified as GPL in its workflow headers. Original code has
not been copied into Quadra; source inputs and outputs are fetched unchanged
with attribution and provenance.
