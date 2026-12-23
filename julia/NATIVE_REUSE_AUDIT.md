# Julia native reuse audit

Reviewed December 21, 2026. This records source-level findings, separately from
timing evidence. The implementation is an evolving native integration, with
changes to shared C++ code as well as Julia bindings.

## Current call paths

Compiled mixed models follow:

```text
Julia LaplaceModel / fit(runtime)
  -> julia/native/runtime.hpp: JuliaLaplaceRuntime
  -> quadra::stats::ExactLaplaceEvaluator
       -> LaplaceEvaluator / ReusableRandomEffectTape
       -> native random-effect Newton solver
       -> PersistentStructuredLaplaceRuntime for logdet
       -> ReusableTotalHdotTape
            -> existing lazy implicit Hdot provider
            -> restricted reverse-Hessian trace contraction when applicable
       -> SparseHuuFactorization / selected inverse / streamed fallback
  -> quadra::stats::optimize_laplace_runtime for outer L-BFGS
```

The similarly named `quadra::laplace::ExactLaplaceGradientEngine` is a different
entry point; Julia does not call that class. Sharing its options type does not
mean that it is the active engine.

| Capability | Existing native implementation | Julia path / audit finding |
| --- | --- | --- |
| Random-effect recording and replay | `ReusableRandomEffectTape` | Used by the public stats evaluator; models and tapes persist across calls. |
| Inner mode solve | `optimize_random_effects_newton_with_evaluator` | Used. Diagonal/tridiagonal specialized steps are available; other steps use sparse LDLT. |
| Structured logdet | `PersistentStructuredLaplaceRuntime` and structure detector | Used. A reported banded logdet backend does not mean every gradient/mode phase uses a banded solver. |
| Exact marginal score | Public stats evaluator plus lazy implicit Hdot/reverse trace machinery | Used. Direct restricted contractions cover diagonal/tridiagonal and eligible single-worker sparse cases; directional Hdot and dense polarization remain fallback paths. |
| Native outer L-BFGS | Public stats optimizer | Used for `fit(::LaplaceModel)` and compiled random-effects fits. The optimizer loop was adapted to the persistent FFI owner. |
| Quadratic conditional-mode shortcut | Native Newton option | Bound as `quadratic_random=true`; requires an explicit whole-joint quadratic contract. |
| Sparse precision and solves | `SparseHuuFactorization` | Bound through `random_hessian` and `random_solve!`; sensitivity scratch now reuses the same native factors. |
| Hdot worker controls | Native tapes/providers | Bound through `hdot_workers`; one worker remains the default based on measurements. |
| Single-adjoint trace gradient | `SparseExactLaplaceIterationWorkspace`; shared `laplace_trace_adjoint.hpp` | Now used by the public stats path for eligible single-worker general-sparse gradients, through its validated tapes and existing factor. |
| Adaptive directional batches | `ExactGradientWorkspace` / adaptive batch helpers | Present, but not the current stats execution path; requires matched-objective and memory comparisons before selecting it. |
| Exact marginal curvature | `exact_laplace_directional_curvature` | Present as an explicitly expensive polarization reference. Julia currently differences exact marginal gradients for optional Hessians/covariance. |
| Profiled derived quantities / delta method | Native profiled-gradient and delta-method helpers | Not generally bound. This is a reporting/API gap, rather than evidence of a faster fit backend. |
| Generic Julia objective | ForwardDiff and Optim | A separate Julia execution path; no automatic C++ tape translation. Compiled joint-only fits use native derivatives with Optim. |

## Existing alternatives that need qualification

- `ExactLaplaceGradientEngine` owns discovery/configuration, but its context
  constructs a replay provider within each `gradient` call. Its name and
  production-facing comment alone do not establish better persistence than the
  current stats path. See `auto_replay_cached_laplace_gradient.hpp`.
- `PersistentLaplaceRuntime` delegates mode solving/evaluation to a supplied
  adapter and initializes a backend. It is not a drop-in replacement for the
  complete Julia runtime, exact-gradient lifecycle, and optimizer cache.
- `LaplaceExactObjectiveLBFGS` calls an older objective-gradient API that currently
  omits the logdet derivative. Requesting that derivative explicitly throws.
  It cannot replace the general exact marginal optimizer on the basis of its name.
- Pointwise active-direction discovery treats small observed Hdot norms as
  inactivity. Julia keeps every fixed direction active because a derivative zero
  at discovery does not prove structural inactivity. Approximate band limits and
  dropped Hdot entries remain disabled in its exact path.

## Additions made during the Julia work

The shared core has changed: unary third-order replay fixes, damping/replay
robustness, deferred mixed sweeps, factorization reuse, retained buffers, and
sparse trace storage changes are native modifications. Persistent FFI ownership,
locking, cache state, diagnostics, and build caching are integration work. These
should not be described collectively as a thin wrapper or a new independent AD
engine.

## Reused sparse path and measurement boundary

`native_reuse_audit.py` compares the current public stats gradient stage with the
existing sparse iteration workspace and its persistent Hdot pool. Both receive
identical solved modes, curvature, mixed derivatives, and envelope scores. All
fixed directions stay active, with one worker and no entry dropping. Every
moving-point gradient is compared between paths; the first and last timed points
are also checked against reoptimized marginal-value differences.

```sh
python3 julia/benchmarks/native_reuse_audit.py
```

This is a candidate probe. It excludes mode solving, mixed-derivative evaluation,
compilation/JIT, Julia overhead, and full optimization. The candidate includes
per-point workspace/factor construction while reusing its Hdot pool. The current
API also returns objective/mode diagnostics, whereas the candidate returns only
the gradient. Allocation counts exclude Eigen and direct malloc. Finite
differences use the current value solver and are not an independent model
implementation. CSV and source/measurement metadata go under
`build/julia-benchmarks/native_reuse_audit.*`.

The standalone sparse workspace builds a selected inverse before its fallback
without applying the stats evaluator's conservative selected-storage budget.
Consequently, the integration reuses its direct contraction and adjoint
calculation through the existing stats tapes/factor rather than instantiating
another workspace or provider pool. The adjoint calculation was promoted to
`laplace_trace_adjoint.hpp` and is called by both native entry points.

The production route retains the selected-fill storage estimate and a 64 MiB
restricted record-log cap. When the selected inverse exceeds its budget, it seeds
the same reverse contraction with bounded on-demand inverse-column solves instead
of storing the selected inverse. Unsupported selected entries or record-cap
exhaustion still use exact directional/streamed fallback. Diagonal/tridiagonal, dense, and multiworker
execution keep their existing paths. Tape validation still checks parameter
changes before direct replay. The native-only
`sparse_trace_memory_cap_bytes` option allows disabling this sparse route or
lowering its log cap; it is not a total-memory limit or a new Julia keyword.

### Local candidate measurements before integration

Apple M3, C++ `-O3`, 200 random effects, 31 changing-point samples per case:

| Binomial model | Fixed coordinates | Current gradient stage (ms) | Existing sparse workspace (ms) |
| --- | ---: | ---: | ---: |
| Independent effects | 2 | 0.1321 | 0.1262 |
| Independent effects | 13 | 0.1885 | 0.1654 |
| AR(1) | 2 | 0.1056 | 0.1217 |
| Wide sparse effects | 2 | 0.1292 | 0.0934 |
| Wide sparse effects | 13 | 1.1544 | 0.2189 |

The existing workspace is about 5.3 times faster in the final isolated gradient
case, while the current tridiagonal path is faster for AR(1). Every case built
its pooled Hdot tape once across all moving points. The maximum gradient
difference between paths was 1.8e-13, and the largest finite-difference discrepancy
was 1.1e-7. Operator-new allocations for the median final-case sample were
375 requests / 256,124 bytes for the current path and 245 / 46,140 for the
candidate; Eigen/direct malloc remain excluded.

The candidate performs a direct reverse trace contraction over a selected inverse
and one adjoint solve. Before integration, the stats general-sparse path extracted
directional Hdot matrices and restricted its direct reverse trace route to
diagonal/tridiagonal patterns. This identified the existing implementation now
reused. The timing does not isolate the adjoint solve's contribution and does not
establish a full-fit speedup.

Subsequent full-fit measurements of the integrated route are recorded in
[PERFORMANCE.md](PERFORMANCE.md). The audit benchmark still compares the two
native entry points at matched solved modes; rerunning it uses the current
integrated stats implementation. No alternate public backend selector was added.

The pre-integration audit completed 160 gradient-pair checks (including warm-ups) and 64
finite-difference coordinate checks across the five cases. A smaller sparse case
also passed AddressSanitizer. The integration adds separate native
cap/topology/recovery checks and independent Julia model references; see the
performance notes for final validation results.

## Policy for subsequent changes

1. Name the phase and existing native entry point first; check both its source
   and its actual call chain.
2. Try binding or composing that implementation before writing another solver,
   derivative engine, cache, or workspace.
3. Preserve exact-objective semantics and memory/failure behavior. Document any
   native candidate that cannot satisfy them yet.
4. Record changing-point accuracy, allocations with their allocator scope, setup
   costs, and full-fit timings. A kernel gain alone is not a package-wide gain.
5. Add new shared-core code only for a demonstrated missing capability, measured
   bottleneck, or correctness defect. Keep that decision separate from FFI work.
