# First common-start validation

These files retain a local validation of the independently implemented Quadra
striped marlin model using the pinned public SS3 inputs. The raw input bundle
is identified by `../source_manifest.json`; code and normalized-input hashes
are in `provenance.json`.

- `comparison.json`: 23,176 biological, selectivity, population, and likelihood
  comparisons; tolerances follow SS3's six significant printed digits plus
  the documented numerical allowance.
- `gradient_check.csv`: all 223 independent automatic derivatives checked at a
  deterministic perturbed parameter vector using centered differences.
- `fit_attempt.json`: accepted fit's full-precision objective, fresh final
  coordinate-gradient norm, and optimizer-reported iteration count.
- `estimated_parameters.csv`: 224 source active entries (including the
  dependent final main deviation) and one analytically profiled catchability.
  Fixed parameters remain in the hash-pinned original starting bundle.
- `fitted_annual.csv`: 71 historical annual rows. Biomass units are tonnes;
  recruitment is thousands of fish. Integrated apical F is the annual sum of
  fleet-season F times season duration, not the report's F/Fmsy ratio.
- `fitted_likelihood.csv`: complete nonzero component totals.

Reproduce without updating these retained files using `make test fit` in the
example directory. `make record-validation` reruns acceptance and refreshes
this record. Build products remain under `build/` and are excluded from git.

This establishes a local reproduction from supplied fitted parameter values.
It does not establish successful control-initialization, multiple-start
robustness, parameter identifiability, uncertainty, or projection validity.
