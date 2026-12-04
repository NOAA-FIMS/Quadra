# Native input preparation

## North Pacific swordfish

The production converter is part of the C++ `pifsc_swordfish` executable.
From the repository root, build once and convert:

```bash
make -C examples/NMFS/pifsc_swordfish pifsc_swordfish
examples/NMFS/pifsc_swordfish/build/pifsc_swordfish --convert-ss3 \
  --data examples/NMFS/pifsc_swordfish/data/raw/swo2023_v004.dat \
  --control examples/NMFS/pifsc_swordfish/data/raw/swo2023_v007.ctl \
  --parameters examples/NMFS/pifsc_swordfish/data/raw/ss.par \
  --output examples/NMFS/pifsc_swordfish/build/native/imported-swordfish.json
```

Only the supported North Pacific swordfish SS3 3.30.20 layout is accepted.
Source filenames and directories may vary. Runtime needs only the built binary;
no Python, `Report.sso`, forecast file or covariance is required.

The optional `--parameters` supplies initial values and historical deviations
from `.par`, including fixed biology, and records saved fit metadata in provenance.
Omitting it keeps literal control starts and zero deviations; those starts require
the separate catch-feasibility workflow before fitting.

Conversion writes self-contained JSON and a `.provenance.json` sidecar with
source hashes. Existing outputs are protected. Then evaluate or fit directly:

```bash
examples/NMFS/pifsc_swordfish/build/pifsc_swordfish \
  --input examples/NMFS/pifsc_swordfish/build/native/imported-swordfish.json \
  --output examples/NMFS/pifsc_swordfish/build/native/imported-evaluation \
  --mode evaluate
```

Omit `--mode evaluate` to fit; add `--uncertainty` for reference-point intervals.
Use new output paths for each run. See the case's
[native input guide](../examples/NMFS/pifsc_swordfish/docs/NATIVE_INPUT.md).

The former Python launcher in this directory has been removed. Independent
Python conversion logic lives in the case's `tests/support/` for parity testing;
research, SS3 comparison and release/reporting tools remain under `scripts/`.

## Striped marlin and Hawaiʻi uku

Both ports now include standalone C++ converters with the same CLI flags as
swordfish. Each accepts its supported SS3 data/control layout and an optional
saved parameter file, and produces self-contained native input plus a SHA-256
provenance sidecar. Conversion and execution do not require Python or reports.

| Port | Build target | Executable | Native format |
| --- | --- | --- | --- |
| SWPO striped marlin | `make -C examples/NMFS/pifsc_striped_marlin pifsc_striped_marlin` | `build/striped_marlin` | MARLIN_INPUT_V1 text |
| Hawaiʻi uku | `make -C examples/NMFS/pifsc_uku pifsc_uku` | `build/uku` | UKU1 text |

```bash
/path/to/executable --convert-ss3 \
  --data /path/to/data.ss --control /path/to/control.ss \
  --parameters /path/to/ss.par --output /path/to/model.native
/path/to/executable --input /path/to/model.native \
  --output /path/to/evaluation --mode evaluate
```

Omit `--parameters` for literal control starts and zero deviations; these do
not include SS3's preliminary catch-based F initialization or phased fitting.
Use a saved checkpoint for the validated reproduction path. Native run mode
defaults to `fit`; `gradient` and `evaluate` are also available. Outputs are
protected against replacement. A fit must pass a fresh gradient check before
parameter CSVs are published.

These are model-specific converters, not universal importers. Current model
years, fleets, dimensions and implemented likelihood/control options are
validated explicitly. Reports and archived reference outputs remain separate
comparison fixtures for the benchmark workflows. Details:

- [Striped-marlin native guide](../examples/NMFS/pifsc_striped_marlin/NATIVE_INPUT.md)
- [Uku native guide](../examples/NMFS/pifsc_uku/NATIVE_INPUT.md)

`ss3_reader.hpp` and `assessment_cli.hpp` provide the shared C++ reader, saved
block validation, hashes and CLI execution. `test_ss3_converters.py` is the
independent Python test/oracle harness, not a production conversion dependency.
