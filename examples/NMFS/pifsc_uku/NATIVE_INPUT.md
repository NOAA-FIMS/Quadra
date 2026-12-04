# Native SS3 conversion and execution

Build the C++ executable without running input preparation or downloading a
benchmark bundle:

```bash
make -C examples/NMFS/pifsc_uku pifsc_uku
```

From anywhere, using appropriate paths:

```bash
/path/to/uku --convert-ss3 \
  --data /path/to/data.ss --control /path/to/control.ss \
  --parameters /path/to/ss.par --output /path/to/uku.native

/path/to/uku --input /path/to/uku.native \
  --output /path/to/evaluation --mode evaluate

/path/to/uku --input /path/to/uku.native \
  --output /path/to/fit --mode fit \
  --max-iterations 1000 --gradient-tolerance 1e-4
```

The built program is `build/uku`. `--help` documents the interface;
`--mode gradient` evaluates the original-model AD gradient. Mode defaults to
`fit`. Conversion and execution require only the executable and their explicitly
named inputs. They do not invoke Python, R or SS3 and do not read reports,
reference fixtures, source manifests or the repository's working directories.

## Supported model

This is the converter for the implemented 2024 Hawaiʻi uku layout: 1948–2023,
one annual season/area, one modeled sex, ages 0–32+, seven fleets, fixed biology,
specified logistic/mirrored selection, 385 catch rows, 125 indices and 76 annual
32-bin weight compositions. The same observation values and control starts may
be supplied under arbitrary filenames and directories. Changed observation
values are converted from the supplied files; no pinned-data hash is required.

Unsupported dimensions, units, index/likelihood options, biology estimation,
active priors, time-varying controls or malformed data are rejected. This is
not a general-purpose converter for every Stock Synthesis model. The native
format is the model's self-contained, versioned **UKU1 text format**, rather
than swordfish's JSON schema. The CLI conventions are shared.

## Initialization

The optional `.par` file must contain the complete supported SS3 saved vector,
including fixed parameters, early/main/forecast recruitment deviations,
initial F, annual F, catchabilities and selection. Named blocks, checksums,
dimensions, bounds and the main deviation sum constraint are checked. Parameter
names are model-schema labels generated in SS3 order, not read from a report.

Without `--parameters`, the converter uses control INIT values, zero deviations,
and the literal overall annual-F start. This deliberately does not reproduce
SS3's preliminary catch-based F initialization or phased estimation. The
resulting objective can be much larger than the fitted objective, and fitting
from this start is a separate optimization experiment. In the public base case
the literal-control objective is about 146,345; the saved replay checkpoint is
about 359.196. A saved checkpoint is the tested reproduction path.

## Files and acceptance

Conversion creates the requested native file and a `.provenance.json` sidecar
with SHA-256 hashes of the data, control, optional saved parameters and native
output, plus the initialization choice. Source files are not changed.
An existing native file or sidecar is protected against replacement.

Native execution writes `PREFIX.result.json` and `PREFIX.provenance.json`,
then complete native parameter and coordinate CSVs for accepted runs. Gradient
and fit modes also write the coordinate-gradient CSV. Fit acceptance requires
optimizer convergence and a fresh AD gradient norm at or below the requested
tolerance; failed fits return nonzero and do not publish parameter CSVs.
Existing output files are protected. Source filenames and directories may vary;
native execution can be relocated with just the executable and native file.

The original positional CLI and `make test/fit/extended-validation` research
workflows remain available. Their historical fit/uncertainty evidence is kept
separate from the [native-conversion validation](reference/native_conversion/README.md).

## Tests

With the benchmark input bundle available, run:

```bash
make -C examples/NMFS/pifsc_uku test-native-cli
```

The Python test harness supplies an independent preparation oracle; the copied
C++ program runs in an isolated directory with an empty PATH, using renamed
sources and no reports. It checks full native parity, evaluation/gradients/fitting,
control starts, relocation, source hashes, output protection, unsupported options,
malformed saved vectors, changed observations and failed-fit publication guards.
Python is a testing dependency, not a conversion/runtime dependency.
