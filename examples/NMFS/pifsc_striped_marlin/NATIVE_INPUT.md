# Native SS3 conversion and execution

Build the production converter without preparing benchmark inputs:

```bash
make -C examples/NMFS/pifsc_striped_marlin pifsc_striped_marlin
```

The executable is `build/striped_marlin`. It accepts the same conversion and
native execution flags as swordfish and uku:

```bash
/path/to/striped_marlin --convert-ss3 \
  --data /path/to/data.ss --control /path/to/control.ss \
  --parameters /path/to/ss3.par --output /path/to/marlin.native

/path/to/striped_marlin --input /path/to/marlin.native \
  --output /path/to/evaluation --mode evaluate

/path/to/striped_marlin --input /path/to/marlin.native \
  --output /path/to/fit --mode fit \
  --max-iterations 300 --gradient-tolerance 1e-4
```

`--help` documents options. Mode defaults to `fit`; `--mode gradient` evaluates
the coordinate AD gradient. The copied executable works outside the repository.
Conversion reads only the named SS3 data/control files and optional `.par`.
Native evaluation/fitting needs only the native file. No Python, R, SS3, reports,
reference fixtures or source manifests are read or invoked at runtime.

## Supported model

This converter supports the implemented SWPO striped-marlin layout: 1952–2022,
four quarterly seasons, one area/sex, ages 0–10+, 15 catch fleets and one survey,
the specified length/age grids, logistic/double-normal/mirrored size selection,
constant age selection, and the supported hybrid/estimated-F setup. Its current
observation counts are 4,320 catches, 44 indices, 460 length compositions,
75 conditional age compositions and 296 weight compositions. Filenames and
directories may vary; supported observation values and control starts may change.

Unsupported dimensions, units, likelihoods, active priors, time-varying options,
recruitment controls and observation structures are rejected. Weight translations
that exceed the model's supported one-boundary-per-length-bin split are rejected.
The converter consumes all active input rows and validates saved-vector labels,
dimensions, bounds, checksums and the main recruitment-deviation sum constraint.
It is not a universal SS3 importer.

The self-contained native format is **MARLIN_INPUT_V1 text**, the typed input
already consumed by the model. Swordfish retains its own JSON format; all three
ports expose matching CLI conventions. Native files do not contain comparison
predictions. Their parameter names come from the model schema, with annual F
entries generated from positive catches rather than a report.

## Initialization and outputs

With `--parameters`, all supported saved native entries are used, including
fixed biology, historical deviations, F and selection. Without it, literal
control starts and zero deviations are used; annual-F starts come from the
fleet controls. This does not reproduce SS3's preliminary initialization or
phased estimation, and conversion success does not guarantee fit convergence.
The base-case control-only objective is about 23.2 million, while the supplied
saved checkpoint evaluates near 837.225. Use the saved checkpoint to reproduce
the supplied assessment evaluation.

Conversion creates the native file plus a `.provenance.json` sidecar recording
source hashes, native SHA-256 and initialization choice. Existing outputs are
protected, and sources are unchanged. Evaluation/fitting writes
`PREFIX.result.json`, input provenance and accepted parameter/coordinate CSVs.
Gradient and fit modes also write coordinate gradients. The profiled survey
catchability is refreshed in exported parameters. Fit publication requires
optimizer convergence and a fresh gradient norm within tolerance; unsuccessful
fits do not publish parameter CSVs.

The legacy `--evaluate`, `--gradient`, `--test-gradient`, `--fit` modes and all
benchmark/extension targets remain available. Their historical evidence remains
separate from [native-conversion validation](reference/native_conversion/README.md).

## Tests

```bash
make -C examples/NMFS/pifsc_striped_marlin test-native-cli
```

This uses Python solely as a test/oracle harness. The production executable is
copied into an isolated directory with an empty PATH, given renamed source
files, then tested for full native parity, evaluation/gradient/fit agreement,
control-only starts, relocation, SHA-256 provenance, output protection,
unsupported options, malformed saved vectors and changed observations.
The original model regression suite remains `make test`.
