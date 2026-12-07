# NMFS Assessment Examples

This directory contains synthetic fisheries examples and ports of public stock-assessment
models implemented with Quadra. Each example documents its source and validation
scope; none is an official NMFS assessment or management product.

These examples are application-oriented and are separated from smaller framework
examples so that the repository clearly distinguishes between:

- core Quadra demonstrations
- fisheries assessment model applications
- validation and comparison studies

## Current examples

| Example | Primary command | Scope |
| --- | --- | --- |
| AFSC Walleye Pollock | `./examples/NMFS/afsc_walleye_pollock/run_walleye_pollock_example.sh` | Compact assessment and scaling diagnostics |
| SEFSC Red Snapper | `./examples/NMFS/sefsc_red_snapper/run_red_snapper_quadra_fit.sh` | Laplace fit and TMB comparison |
| PIFSC Opakapaka | `./examples/NMFS/pifsc_opakapaka/run_opakapaka_projection.sh` | Fit, uncertainty, and projections |
| PIFSC Hawaiʻi Uku | `make -C examples/NMFS/pifsc_uku fetch test fit` | Public 2024 SS3 base-case reproduction and joint Quadra fit |
| PIFSC Striped Marlin | `make -C examples/NMFS/pifsc_striped_marlin fetch test` | Seasonal SS3 reproduction, joint Quadra fit, and derivative checks |
| PIFSC Spatial Tuna | `make -C examples/NMFS/pifsc_spatial_tuna test-fast` | End-to-end spatial assessment |

## Prerequisites and conventions

The Quadra-only examples require Bash, a C++17 compiler, and the vendored
dependencies in `external/`. Run the commands from a complete repository
checkout. The shell runners locate the repository root automatically, so they
also work when invoked from their own example directory.

Set `CXX` to select a compiler, for example:

```bash
CXX=g++ ./examples/NMFS/pifsc_opakapaka/run_opakapaka_projection.sh
```

The optional TMB comparisons require R, the R package `TMB`, and a working R
C++ toolchain. Spatial Tuna reporting additionally requires `Rscript` and the R
packages documented in its README. Generated executables are placed under
`build/`; assessment products are written below each example's `outputs/` or
local `build/` directory.

The default commands below use synthetic inputs included in the repository.
Do not substitute confidential or controlled assessment data into a public
checkout.

## Quick smoke check

These commands cover the short public entry points:

```bash
./examples/NMFS/afsc_walleye_pollock/run_walleye_pollock_example.sh
./examples/NMFS/sefsc_red_snapper/run_red_snapper_level0.sh
./examples/NMFS/pifsc_opakapaka/run_opakapaka_projection.sh
make -C examples/NMFS/pifsc_spatial_tuna test-fast
```

The full fits and simulation-recovery workflows can take substantially longer;
use the per-example README before launching them.

### AFSC Walleye Pollock

Path: `examples/NMFS/afsc_walleye_pollock`

This example includes catch, index, and age-composition observations plus an
optional recruitment-deviation scaling diagnostic.

### SEFSC Red Snapper

Path: `examples/NMFS/sefsc_red_snapper`

This example includes:

- age-structured population dynamics
- recruitment deviations as random effects
- Laplace approximation
- exact gradient validation
- comparison against a TMB implementation

The Red Snapper example is currently treated as a completed validation model for
Quadra's exact Laplace machinery.

### PIFSC Opakapaka

Path: `examples/NMFS/pifsc_opakapaka`

This example includes:

- Pacific Islands assessment-style projection workflow
- synthetic data input
- uncertainty reporting
- derived quantities
- projection uncertainty outputs
- comparison against a TMB implementation

### Spatial Tuna Assessment

Path: `examples/NMFS/pifsc_spatial_tuna`

This synthetic, end-to-end assessment example includes:

- seasonal age-structured, multi-region, multi-fleet population dynamics
- recruitment deviations marginalized with Quadra's structure-aware Laplace machinery
- phased fitting, simulation recovery, diagnostics, and runtime configuration
- exact posterior sampling with pCN, AD-NUTS, and native nonlinear transport proposals
- conditional random-effect reconstruction, reference points, and projections
- a detailed mathematical and computational specification in `MODEL_AND_QUADRA.md`

### PIFSC / ISC North Pacific Swordfish

Path: [pifsc_swordfish](pifsc_swordfish/README.md)

This assessment implementation imports the supplied SS3 v3.30.20 inputs and
reproduces sex-specific seasonal dynamics, likelihoods, historical stock series,
and equilibrium reference points. It includes a converged joint Quadra fit,
local perturbed-start checks, parameter covariance, deterministic projection
scenarios, and local projection uncertainty. The legacy spawning-time convention
and unresolved differences from published bootstrap forecasts are explicit.

A clean isolated release workflow validates source/covariance provenance and
publishes a new bundle only after its acceptance gates pass. See the example's
[operations and API PDF](pifsc_swordfish/output/pdf/swordfish_operations_and_api_guide.pdf)
and [release contract](pifsc_swordfish/docs/RELEASE_READINESS.md). Original supplied
source files remain local and excluded from git; derived comparison summaries
are retained for review. Independent scientific review and hosted CI execution
remain separate from the recorded local acceptance results.

### PIFSC Southwest Pacific Striped Marlin

Path: [pifsc_striped_marlin](pifsc_striped_marlin/README.md)

Pinned public inputs from the 2025 SWPO meeting, seasonal single-sex dynamics,
CPUE, length/weight and conditional age-at-length likelihoods, and a converged
joint Quadra fit. Includes source hashes, 23,176 SS3 comparisons, and checks of
all 223 independent automatic derivatives. The extension workflow adds full local covariance, three local alternate
starts, source-configured reference points, and five deterministic projection
scenarios with local parameter intervals. A later profile search and numerical
polish found a lower preferred fit, with fresh covariance and recruitment
process projections. Combined predictive bands use a local parameter approximation;
wider starts and full nonlinear parameter/process propagation remain future work.

### PIFSC Hawaiʻi Uku

Path: [pifsc_uku](pifsc_uku/README.md)

Ports the public 2024 Hawaiʻi uku Stock Synthesis base case using pinned inputs.
Includes 12,733 SS3 comparisons, 465 derivative checks, guarded intake/native
loading, and a converged joint fit. Reference SS3 outputs are generated by a
recorded 3.30.19.01 replay; its gradient warning and the explicit initialization
override are documented. Extensions add full covariance, three local start checks,
validated reference points and recruitment-process projections with local
parameter uncertainty. Full nonlinear parameter/process propagation remains
future work.

The [2024 North Pacific shortfin mako](pifsc_shortfin_mako/README.md) example ports
the representative public Stan surplus-production model, checks its derivatives,
and validates fitting and five-chain posterior sampling against the original Stan
implementation. Source-convention reference quantities and assessment-vintage
projections are independently checked against the upstream postprocessor.
Nested forward simulations quantify probability precision and separate posterior,
terminal-catch and future-process uncertainty.

The [2024 Hawaii Deep 7](pifsc_deep7/README.md) example establishes public input
preparation, a converged original JABBA/JAGS reference, and native Quadra likelihood
and five-start mode fitting checks. Five-chain native NUTS sampling passes
convergence checks and comparison of 313 posterior quantities against the
accepted JAGS reference.
