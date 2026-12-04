# PIFSC Hawaiʻi uku: 2024 assessment port

This independently implements the public 2024 Hawaiʻi uku (*Aprion virescens*)
Stock Synthesis base case in Quadra. The initial port reproduces the seasonal
biology, initial equilibrium, annual population states, catches, abundance
indices, weight compositions, and penalized likelihood. A joint Quadra fit
passes an independent gradient check.

The source is [NOAA PIFSC's 2024 Hawaiʻi Uku repository](https://github.com/noaa-pifsc/2024_Hawaii_Uku),
pinned to `f74e43be135f950eb3620e17c77012cf7cc4bda4`, directory
`01_SS final/01_base`. The model matches `09_CellCorrected` byte-for-byte in its
four SS3 inputs. The scientific specification is the
[2024 assessment report](https://www.fisheries.noaa.gov/resource/document/stock-assessment-uku-aprion-virescens-hawaii-2024-update).
The public repository is archived. Its pre-processing scripts are not executed
by this example; the already aggregated, public SS3 model inputs are used directly.

## Native conversion and execution

Build and convert directly in C++, without Python or SS3 reports:

```bash
make -C examples/NMFS/pifsc_uku pifsc_uku
examples/NMFS/pifsc_uku/build/uku --convert-ss3 \
  --data /path/to/data.ss --control /path/to/control.ss \
  --parameters /path/to/ss.par --output /path/to/uku.native
examples/NMFS/pifsc_uku/build/uku --input /path/to/uku.native \
  --output /path/to/evaluation --mode evaluate
```

The `.par` is optional; omitting it uses literal control starts and zero
recruitment deviations. The converter supports the implemented uku layout and
rejects unsupported settings. See [NATIVE_INPUT.md](NATIVE_INPUT.md) for fitting,
provenance, format, initialization and validation details.

## Run the benchmark workflow

From the Quadra repository root:

```bash
make -C examples/NMFS/pifsc_uku fetch
make -C examples/NMFS/pifsc_uku test
make -C examples/NMFS/pifsc_uku fit
```

Requires Python 3 (standard library), `curl` for fetching, and a C++17 compiler.
Quadra and its vendored Eigen/LBFGSpp dependencies are used. Routine tests and
fits do not need SS3 or R. Set `CXX` and `CXXFLAGS` for another compiler/configuration.
Raw downloads and generated build outputs are excluded from git.

`make test` runs eight intake safeguards, eight malformed-native-input checks,
12,733 comparisons to SS3's printed precision, and all 465 centered derivative
checks at a perturbed parameter vector. The native executable reads normalized
observations, controls and a labeled starting parameter vector; it never reads
SS3 reports or reference-prediction tables.

`make fit` initializes from the retained SS3 replay checkpoint, jointly optimizes
all 465 independent bounded coordinates, and writes fitted outputs only when
the optimizer converges and a fresh gradient norm is at most 1e-4.
`build/fit_attempt.json` records success or failure. Failed fits return nonzero
and preserve any previously published fitted CSVs.

The recorded fit has objective **359.196157504808** and coordinate gradient norm
**6.96e-5**. It gives terminal-2023 female spawning biomass **994.63 tonnes**, matching
the report's rounded value of 995 tonnes. See the
[retained validation results and chart](reference/validation/README.md).

To rerun the checks and save a new validation bundle (also requires base R):

```bash
make -C examples/NMFS/pifsc_uku record-validation
```

## Uncertainty, robustness and projections

```bash
make -C examples/NMFS/pifsc_uku extended-validation
```

This adds base R to the requirements. The complete workflow checks a full
465-coordinate covariance at two steps, three covariance-scaled starts,
source-configured reference points, and six 2024–2033 projection policies.
It retains local parameter intervals and 20,000 recruitment-process simulations
with separate process-only and approximate combined predictive bands.
See [the results and charts](reference/extensions/README.md) and
[EXTENSIONS.md](EXTENSIONS.md) for methods, gates and limitations.

## Source and reference provenance

`reference/source_manifest.json` records source paths, byte counts, SHA-256 hashes
and Git blob identities. Fetch refuses to overwrite differing local sources.
The whole supported data/control layout is consumed and unsupported settings
are rejected; fixed population dimensions and observation units are explicit.

The upstream starter requests initialization from `ss.par`, but that file and
the fitted reports are not distributed. A fresh replay therefore uses the
published SS3 **3.30.19.01** executable, changing only the working starter's
initialization flag from 1 to 0 to use the distributed control values.
Original source files remain unchanged. The replay ran without a Hessian and
reported a maximum-gradient warning (0.00495839). The warning is retained in
the benchmark provenance; convergence is checked independently for the Quadra fit.

`reference/ss3/` contains the full precise replay checkpoint, parameter metadata,
separate comparison fixtures, input/output hashes, and replay metadata.
`prepare_model.py` verifies those identities before building native runtime input.
These are newly generated SS3 reference outputs, not an archived official run.

For an optional reference replay, download the exact executable identified by
`reference/ss3_executable.json` and run from this example directory:

```bash
python3 scripts/ss3_reference.py --executable /path/to/ss_osx
```

This requires the recorded macOS Intel binary (Rosetta was used on Apple Silicon).
It creates a fresh `build/ss3_replay/`, checks input and executable hashes, and
imports new comparison fixtures into `build/reference_import/` without replacing
the retained benchmark. `--record` explicitly replaces the retained benchmark.
Other executable/platform comparisons require a separately identified reference.

## Scope

This is an initial assessment reproduction and fit, not an official assessment.
Fixed biological settings, steepness, sigmaR and data weighting are preserved.
The [extension workflow](EXTENSIONS.md) adds covariance, local perturbed starts,
validated reference points and experimental predictive uncertainty. Combined
bands use local log parameter effects plus nonlinear recruitment simulation;
full nonlinear parameter/process interactions remain outside this implementation.
The report's AGEPRO bootstrap projections are not reproduced. See [MODEL.md](MODEL.md) for
equations, indexing and SS3 conventions.
