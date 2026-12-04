# Native conversion validation

The standalone C++ converter passed **31 CLI checks**. The original model
regression also passed **23,176 SS3 comparisons** and **223 centered
derivative checks**. Both executables were additionally built from source-only
temporary directories with no input/reference files and `PYTHON=/nonexistent`.

The CLI harness copies the executable into an isolated directory with an empty
PATH and renamed SS3 sources. It checks complete native parity against the
independent Python preparation, saved-checkpoint evaluation/gradients/fitting,
literal-control starts, source removal and native relocation, input/output hashes,
overwrite guards, malformed saved blocks, unsupported control settings, changed
observations, and rejected-fit publication. Source inputs remain unchanged.

Reproduce from the repository root with:

```bash
make -C examples/NMFS/pifsc_striped_marlin test test-native-cli
```

These tests need the complete benchmark bundle for their independent oracle.
The production converter and native evaluator do not need Python, SS3 reports,
reference fixtures, or the repository tree. See [NATIVE_INPUT.md](../../NATIVE_INPUT.md)
for the supported layout, native text schema and initialization semantics.

Prior fit, covariance and projection reports remain historical numerical evidence
for their recorded implementation versions. This directory records the new
conversion interface separately; mathematical model kernels are unchanged.
`provenance.json` binds the converter sources, model sources, original inputs,
compiled executable and this validation summary by SHA-256.
