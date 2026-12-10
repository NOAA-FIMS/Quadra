# Changelog

## 0.1.0 — planned initial Julia release

### Added

- NOAA/FIMS-aligned GPL-3.0-or-later licensing, government-work notice, and
  preserved third-party notices.

- Julia wrappers for C++ joint objective values, automatic-differentiation
  gradients, and dense Hessians.
- Runtime data vectors passed from Julia to C++ model constructors.
- Native Laplace objective evaluation, conditional random-effect modes, and
  solver diagnostics with explicit failure propagation.
- Seven deterministic statistical examples with independent numerical checks,
  fitting demonstrations, and inverse-Hessian/delta-method uncertainty.
- Compiler diagnostics, opt-in content-based native build caching, ABI checks,
  isolated library loading, and temporary-directory cleanup on close. Windows
  model DLLs statically link GCC/C++ runtimes to avoid Julia runtime conflicts.
- Fresh-depot installation verification and Julia CI for Linux, macOS, and
  Windows on Julia 1.10 and current stable.
- Registration and release instructions and a TagBot workflow.

### Scope

This is an experimental API. User models compile locally with a C++17 compiler.
Marginal AD derivatives, a package fitting API, general reporting, sampling, and
prebuilt native artifacts are not part of this release. Marginal fitting in the
examples uses finite differences of native Laplace values. Platform support is
conditional on the corresponding CI jobs passing before publication.
