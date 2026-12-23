# Changelog

## 0.1.0 — release candidate (unreleased)

### Julia interface

- Wrap compiled C++ joint objective values, automatic-differentiation gradients,
  and dense Hessians, with runtime data vectors and scalar-generic model formulas.
- Add persistent `LaplaceModel` objects with conditional random-effect modes,
  exact native marginal gradients, in-place evaluation, sparse random precision
  matrices/solves, diagnostics, reset, explicit retaping, and managed lifetimes.
- Add `Quadra.fit` and `FitResult`. Compiled mixed models use native exact Laplace
  gradients and L-BFGS; compiled joint objectives use native derivatives with
  Optim. Julia callables use ForwardDiff and Optim without C++ translation.
- Provide optional likelihood covariance/standard errors, parameter names,
  convergence diagnostics, and explanations when uncertainty is unavailable.
- Expose native Hdot worker controls, the explicit `quadratic_random` contract,
  primal backtracking, and work/phase counters. Keep exact gradients as default.
- Add normal, regression, latent-state, population-survival, and recruitment-
  deviation examples with independent numerical checks and optional plotting.

### Native correctness and reuse

- Refresh unary third-order replay weights for exp, log, sqrt, and reciprocal;
  reject nonfinite replay comparisons when stable direct values remain finite.
- Reuse primal/Hdot tapes, immutable topology, sparse symbolic factorizations,
  trace buffers, mode-sensitivity outputs, and sparse solve scratch. Defer mixed
  sweeps until exact gradients are requested at accepted modes.
- Reuse existing reverse trace/adjoint machinery for general-sparse gradients.
  Use selected inverses within a conservative storage budget, or bounded
  on-demand inverse columns, with record caps and exact directional fallback.
- Scale Newton damping with curvature, require usable positive pivots, screen
  later rejected trials with scalar values, and handle objective rounding near
  native optimizer convergence using independently improved gradients.
- Reuse native discovery modes during Julia cache initialization and explicit
  retaping instead of repeating cold mode solves; preserve original reset guesses.

### Installation and validation

- Provide content-based native build caching, compiler diagnostics, ABI checks,
  isolated library loading, and cleanup on close. Examples use a depot cache,
  configurable with `QUADRA_CACHE_DIR` and disabled with `QUADRA_CACHE=0`.
- Ship vendored native headers and an isolated local-git installation check with
  a fresh Julia depot. Windows GCC model DLLs statically link C++ runtimes.
- Add Julia 1.10/current-stable CI on Linux, macOS, and Windows, plus native
  regressions and numerical, lifecycle, concurrency, cache, and replay checks.
- Add nonlinear full-fit/reference benchmarks, native allocation/memory probes,
  and matched MixedModels comparisons with explicit measurement boundaries.
  Performance results are workload-specific; no fastest-engine claim is made.
- Preserve NOAA/FIMS GPL-3.0-or-later licensing, the government-work notice, and
  third-party notices. Prepare Registrator and TagBot workflows/instructions.

### Scope and limitations

This is an experimental API requiring a local C++17 compiler. Native formulas
remain in C++; generic Julia objectives use the separate ForwardDiff/Optim path.
Marginal Hessians and fitted covariance currently use numerical differences of
exact native marginal gradients. Automatic tape probes do not prove arbitrary
parameter-dependent branches safe; explicit retaping remains available.

General parameter transforms, a general reporting/sampling interface, and
prebuilt native artifacts are outside this release. Platform support is
conditional on the final release commit passing its CI matrix.

See [Julia documentation](julia/README.md), [performance evidence](julia/PERFORMANCE.md),
[native reuse audit](julia/NATIVE_REUSE_AUDIT.md), and [release gates](julia/RELEASING.md).
