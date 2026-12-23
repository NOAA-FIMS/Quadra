# Mixed-effects performance

Allocation counters in these notes measure C++ `new`/`new[]` requests. They
include Eigen sparse arrays that use those calls, but miss direct `malloc`,
including many Eigen dense buffers. Older "excludes Eigen" wording refers to
those malloc paths; it does not exclude every Eigen allocation. The values
reported by the hooks are unchanged. Eigen's no-malloc guard is a separate check.

`LaplaceModel` is the reusable native path for repeated marginal evaluations.
It exposes exact marginal gradients (including mode sensitivity and log-determinant
terms), native L-BFGS, mode warm starts, retained primal and Hdot tapes, structured
log-determinant backends, sparse random precision matrices, and precision solves.
`value_gradient!` accepts caller-owned Float64 buffers. `diagnostics` reports work
counters, tape rebuilds, backend selection, and phase timings. The `gradient_ms`
timing covers the exact-gradient phase after the objective/mode calculation.
`cumulative_timings` accumulates phase costs over the runtime's lifetime (including
failed trials), excluding evaluator discovery and construction. `gradient_symbolic_analyses`
and `gradient_numeric_factorizations` count work in the exact-gradient factor only;
they do not count mode-solver or separately requested solve factorizations.
`mixed_evaluations` counts fixed-gradient/mixed-Hessian sweeps, including evaluator
discovery. Value-only runtime calls skip these sweeps; an exact-gradient request
completes them at the solved mode without repeating Newton or logdet work.
Mixed-derivative completion is charged to the gradient phase in this path.
The gradient factor retains its ordering and symbolic analysis for an identical
compressed sparsity pattern. Numeric factors and selected inverses refresh on
every gradient point; changed patterns trigger new symbolic analysis.
Independent compiled libraries can run concurrently; each compiled model serializes its own calls.

For objectives quadratic in the complete random vector at each fixed point,
`quadratic_random=true` exposes the existing native Newton shortcut: conditional
curvature is reused through the Newton step instead of reevaluated at the proposed
mode. The general solver remains the default. This is an explicit model contract;
a Gaussian random-effect prior with a nonlinear or Poisson likelihood is not enough.
The fixed coordinates may enter nonlinearly, and exact marginal gradients retain
mode-sensitivity and Hdot terms. Both `LaplaceModel` and exact `fit(model; random=...)`
accept the keyword. The recruitment-deviation example qualifies and enables it.

The runtime defaults to one Hdot worker. Larger fixed-effect dimensions may benefit
from more workers; measure before enabling automatic workers with `hdot_workers=0`.
Approximate Hdot truncation and discovery-point numerical-zero direction pruning
are disabled. Stable tape structure is important: automatic topology probes are
heuristics. Use `retape!` for known branch changes, and prefer smooth expressions.

## What the measurements establish

The scripts in [benchmarks](benchmarks/README.md) check accuracy before reporting
time. Runtime comparisons use changing parameter vectors, excluding compilation
and JIT warm-up. Zero Julia allocations in the in-place call do **not** imply
zero native allocations or low process peak memory.

Matched Gaussian random-intercept fits currently favor MixedModels substantially.
Its specialized Gaussian fitting profiles nuisance parameters, whereas Quadra
optimizes all three fixed coordinates through general-purpose Laplace machinery.
Both fit the same marginal ML likelihood; matched likelihoods and parameter
estimates are asserted. This is useful evidence about this model, not a ranking
of nonlinear or non-Gaussian mixed-effects engines.

## Local baseline: December 10, 2026

Apple M3, macOS/aarch64, Julia 1.13.4, one Julia thread, one Hdot worker,
six configured BLAS threads. These are local measurements, not CI thresholds.
Eight timing batches were used for runtime calls; three full fits per route.

| Precision | Random effects | Exact value + gradient (ms) | Previous stateless numerical gradient (ms) | Speedup |
| --- | ---: | ---: | ---: | ---: |
| Diagonal | 100 | 0.204 | 1.768 | 8.7× |
| Diagonal | 1,000 | 2.089 | 23.967 | 11.5× |
| Tridiagonal | 100 | 0.117 | 0.833 | 7.1× |
| Tridiagonal | 1,000 | 1.121 | 8.438 | 7.5× |

All four changing-point in-place calls measured zero Julia-allocated bytes and
zero tape rebuilds. Compilation and runtime construction are excluded above.

Matched full fits against MixedModels 5.14.0:

| Groups | Quadra (ms) | MixedModels default (ms) | MixedModels analytic L-BFGS (ms) |
| --- | ---: | ---: | ---: |
| 100 | 3.740 | 0.256 | 0.948 |
| 1,000 | 54.212 | 0.517 | 1.299 |

Absolute fitted negative-log-likelihood differences were below 8e-10. Quadra met
an exact-gradient infinity-norm tolerance of 1e-6; parameter agreement was also
checked. The full-fit measurements include fresh runtime/model construction.
Machine-readable CSV and TOML files are generated under `build/julia-benchmarks/`.

## Factorization reuse and native phase profile

The paired C++ benchmark uses 1,000 random effects and identical changing numeric
matrices. Median fresh/reused factorization times were 0.092/0.026 ms for the
tridiagonal case (3.5×) and 0.305/0.137 ms for the sparse lag-70 case (2.2×).
Each reused factor performed one symbolic analysis and 52 numeric factorizations,
including construction. These are factorization speedups, not full-fit speedups.

The native Gaussian fit profile after deferred mixed-derivative completion
(excluding runtime construction and JIT) reports:

| Groups | Fit (ms) | Objective phase (ms) | Exact-gradient phase (ms) | Mixed sweeps | Value evaluations |
| --- | ---: | ---: | ---: | ---: | ---: |
| 100 | 2.551 | 0.971 | 1.515 | 13 | 13 |
| 1,000 | 42.255 | 20.328 | 21.649 | 17 | 29 |

The preceding local profile measured 2.568/45.829 ms for 100/1,000 groups;
the new profile measured 2.551/42.255 ms with identical fitted parameters,
gradient norms, and iteration counts. The larger case is about 8% faster in this
run; this is a sequential local comparison, not a controlled package-wide claim.
Some derivative work moves from the objective phase into the gradient phase;
total fit wall time is the relevant comparison.

A paired 51-trial benchmark independently compares identical changing parameters,
checks values/modes, and alternates timing order:

| Groups | Full trial (ms) | Value-only trial (ms) | Speedup | Mixed sweeps: full / value-only |
| --- | ---: | ---: | ---: | ---: |
| 100 | 0.178 | 0.112 | 1.59× | 51 / 0 |
| 1,000 | 1.130 | 0.708 | 1.60× | 51 / 0 |

Accepted points still need exact gradients; trial speedups do not translate
directly to fit speedups. The public C++ `evaluate_objective` retains its default
mixed derivatives; the optimizer explicitly selects the value-only form.
The latest 1,000-group fit profile spends about 48% in objective evaluation and
33% in Hdot work; deferred mixed derivatives are included in the gradient phase.
Factorization remains under 1% in that case. Gaussian full fits still trail
MixedModels substantially.

## Conditional quadratic shortcut and Hdot scaling: December 11, 2026

Five-fit medians on the same Apple M3/Julia 1.13.4 setup, excluding JIT,
compilation, and runtime construction. All configurations are checked against
independent balanced-Gaussian marginal ML estimates. The profile also checks
closed-form marginal likelihood values and ForwardDiff reference gradients.

| Groups | General, 1 worker (ms) | Quadratic, 1 worker (ms) | Quadratic, 2 workers (ms) | Quadratic, auto: 3 workers (ms) |
| --- | ---: | ---: | ---: | ---: |
| 100 | 2.592 | 2.336 | 3.777 | 3.958 |
| 1,000 | 40.251 | 38.834 | 46.259 | 63.749 |

The shortcut reduced local fit time by about 10% at 100 groups and 4% at
1,000 groups. In the larger case the quadratic path took 18 outer iterations
versus 16 for the general path, so these are full-fit comparisons rather than
fixed-iteration kernel ratios. Small floating-point changes in the marginal value
can change the line-search path. Both met the same 1e-6 exact-gradient tolerance
and matched the independent estimates.

Two and three Hdot workers were slower for this three-fixed-effect model. One
worker remains the default. These results do not determine the best worker count
for larger fixed-effect dimensions, different models, or other hardware. CSV and
TOML metadata are in `build/julia-benchmarks/quadratic_profile.csv*`.

## General nonlinear workloads: December 14, 2026

The suite now covers independent Poisson effects, binomial effects, nonlinear
abundance observations, AR(1), banded and wider sparse correlation, and a binomial
model with 13 fixed coordinates. All use the general solver, without the quadratic
shortcut. Independent dense Julia/ForwardDiff references check modes, curvature,
Laplace values, and finite-difference scores along changing parameters and at
fitted points. This checks derivatives of the Laplace approximation, not exact
integration for non-Gaussian models.

This suite exposed and now guards against three correctness/robustness issues:

- Replayed unary third-derivative weights were stale even though values and first
  two derivative orders were refreshed. Nonlinear Hdot trace gradients could drift
  after parameter changes. Replaying exp, log, sqrt, and reciprocal now refreshes
  those weights; repeated Poisson scores match an analytic reference.
- Negative curvature could exhaust the previous damping schedule before finding
  a usable shift. Damping now scales with a conservative Hessian bound after an
  undamped failure; sparse LDLT pivots must be finite and positive. The shift is
  used only for the Newton direction, not the final likelihood or Hessian.
- Nonfinite old replay values could pass relative comparisons involving infinity.
  A finite stable direct value now invalidates a nonfinite replay. An extreme
  binomial predictor sign-change test checks closed-form scores at ±1000.

Before the derivative fix, five of the six original full-fit cases failed to meet
convergence criteria despite correct likelihood values and modes. The expanded
suite now converges in all 100 timed repetitions (five repetitions per screening
configuration, seven cases at 80 effects and three selected cases at 200 effects).
Median fits also pass independent score checks; their largest reference infinity
norm was 6.6e-06. Outer native gradient tolerance is 1e-5.

Local Apple M3 / Julia 1.13.4 five-batch measurements at 80 random effects:

| Model | Backend | Hessian sweeps per difficult call, before → after | Difficult call (ms), before → after | Full fit with screening (ms) |
| --- | --- | ---: | ---: | ---: |
| Poisson | diagonal | 13 → 11 | 0.212 → 0.184 | 2.229 |
| Binomial | diagonal | 13 → 11 | 0.278 → 0.256 | 1.520 |
| Nonlinear abundance | diagonal | 101.2 → 71.2 | 1.605 → 1.258 | 1.889 |
| Poisson AR(1) | tridiagonal | 12 → 9 | 0.241 → 0.199 | 2.560 |
| Poisson lag 17 | banded | 14 → 10 | 0.403 → 0.374 | 3.663 |
| Poisson wide sparse | sparse_ldlt | 14 → 12 | 0.369 → 0.340 | 2.373 |
| Binomial, 13 fixed coordinates | diagonal | 13 → 11 | 0.693 → 0.643 | 12.035 |

Inner primal screening activates only after a first rejection. Ordinary accepted
Newton steps do no extra scalar screening, and accepted or roundoff-scale trials
still receive full derivative checks. Difficult-call timings include deliberate
mode resets and changing fixed parameters. Fractional sweep counts average those
points. The local difficult-call speedups were 1.08–1.28×; this is not a claim
about other engines or all model classes.

Full fits in these cases needed no scalar rejections, so their on/off timing
variation does not establish a general full-fit speedup from screening. Fits
include fresh runtime construction and exclude compiler/JIT time. The important
full-fit improvement here is reliable nonlinear gradient reuse and convergence.

At 200 effects, the selected Poisson, wider sparse Poisson, and 13-fixed-coordinate
binomial fits also converged in every timed repetition. In-place changing-point
calls measured zero Julia allocations in both sizes; native allocations remain.
Whole-process high-water RSS peaked around 939 MiB in the 80-effect harness and
1,197 MiB in the 200-effect harness, including JIT and dense reference validation.
These are harness resource measurements, not isolated native-heap usage or proof
of a memory reduction. The native probes below isolate selected allocation costs.

Reproduce with:

```sh
julia --project=. julia/benchmarks/nonlinear_suite.jl 80 5
julia --project=. julia/benchmarks/nonlinear_suite.jl 200 5 build/julia-benchmarks/nonlinear_200.csv poisson,poisson_sparse_wide,many_fixed
```

CSV and adjacent TOML files retain parameters, convergence counts, native work,
Julia allocation counts, process RSS, compiler/hardware settings, and source hashes.

## Native trace storage and external comparisons: December 15, 2026

Measurements below were collected locally on December 14, on the same Apple M3
and Julia 1.13.4. Each Hdot worker now retains its operation log, adjoint arrays,
input handles, result vector, and scalar trace terms. The direct contraction path
also borrows mode directions instead of copying them. Existing owned-result C++
APIs remain available. Julia's `diagnostics(model).trace_workspace_bytes` reports
retained trace capacity, released when the runtime is closed or retaped; it does
not include graphs, factors, or all native allocations.

For a changing-point contraction with 2,000 random effects and 12 fixed directions:

| Measurement | Fresh scratch | Reused scratch |
| --- | ---: | ---: |
| Median contraction time | 0.875 ms | 0.754 ms |
| C++ `operator new` calls | 6 | 0 |
| C++ `operator new` requested bytes | 5,648,520 | 0 |

The reused kernel also passes Eigen's no-malloc guard after warm-up. These checks
cover the contraction kernel, excluding primal replay and the rest of a marginal
gradient. C++ counters exclude direct `malloc` and Eigen allocations. Reuse retains
5.40 MiB of scratch in this case: fewer transient allocations trade against
persistent capacity. The record-log cap limits current log use, not all retained
memory.

General sparse gradients now compute one selected inverse per point, shared by
all fixed directions. A conservative fill-storage estimate limits that strategy
to the smaller of the old dense payload and 64 MiB. Heavy fill or entries outside
the selected pattern use exact streamed inverse columns shared across directions.
If every computed Hdot is zero, inverse trace work is skipped at that point.
These are exact contractions, without dropping small entries.

In a separate-process, low-fill sparse probe with 2,000 effects and 12 directions,
the old path materialized a 32,000,000-byte dense inverse-column array per
direction. Sharing a selected inverse avoids that payload. Process peak RSS fell
from 40.6 MiB to 9.8 MiB; trace time fell from 239.43 ms to 0.262 ms. This deliberately
isolates sparse trace linear algebra and is not a full-fit speedup. Selected-map
node allocations remain, and the C++ allocation counters exclude the old dense
Eigen payload. High-fill regressions separately exercise the streamed fallback.

Across the nonlinear suite, all 100 timed fit repetitions converged and fitted
parameters and objectives were identical to the preceding implementation. At 200
effects, the wide sparse Poisson full fit fell from 8.49 ms to 5.16 ms; its measured
gradient phase fell from 4.69 ms to 1.27 ms. Smaller full-fit changes were mixed,
with runtime construction contributing appreciable timing variation.

Matched independent-random-intercept GLMM fits also compare against
MixedModels 5.14 using one-point Laplace integration:

| Model | Random effects | Quadra fit (ms) | MixedModels fit (ms) |
| --- | ---: | ---: | ---: |
| Poisson | 80 | 1.595 | 1.329 |
| Poisson | 200 | 3.454 | 2.104 |
| Binomial | 80 | 1.658 | 1.244 |
| Binomial | 200 | 4.179 | 2.193 |

These are five-run medians including fresh runtime/model construction, excluding
compilation/JIT, covariance, and cleanup. Optimizers, starting values, and stopping
criteria differ; the harness records them. Objectives agree within 1e-6, fixed
estimates within 1e-4, and random-effect standard deviations within relative
1e-4. MixedModels is faster in all four cases and remains substantially faster
in the Gaussian comparison. These results do not establish Quadra as the fastest
Julia mixed-effects engine.

Reproduce the native probes and external GLMM comparisons with:

```sh
python3 julia/benchmarks/native_allocations.py
julia --project=julia/benchmarks/mixedmodels julia/benchmarks/mixedmodels/compare_glmm.jl
```

See the benchmark README for optional environment setup. CSV and metadata files
under `build/julia-benchmarks` record measurement scope and source hashes.

Validation: the final isolated `Pkg.test()` run passed all 602 checks. Eleven
targeted C++ programs passed, and the trace workspace/fallback regression,
including the zero-Hdot case, passed AddressSanitizer.

## Reusable mode sensitivities: December 21, 2026

Mode directions now retain their output vectors across evaluations. The new C++
`SparseHuuFactorization::solve_into(rhs, output, workspace)` accepts contiguous
vector/column views and supports RHS/output aliasing. It solves through separate
factor-order scratch, avoiding Eigen's allocated mask for the final in-place
permutation. The LDLT diagonal is cached once per numeric refresh because this
Eigen version's `vectorD()` returns an owned copy. Logdet and selected-inverse
construction use the same refreshed diagonal. Failed numeric factors remain
unusable. Streaming trace fallbacks also reuse their inverse-column solve storage.

A local 2,000-effect, 12-direction sparse solve-loop probe measured 0.164 ms for
the previous owned solves versus 0.116 ms for retained output/scratch. The warmed
retained loop passes Eigen's no-malloc guard and makes zero measured C++ `new`
calls. Each changing RHS is checked through an independent linear-system
residual. This excludes factorization and the rest of a gradient. It retains
192,000 bytes of direction payload plus 16,000 bytes of solve scratch; each sparse
factor also retains its own 16,000-byte diagonal in this example. These payload
counts exclude container overhead, factors, and other runtime state. The existing
`trace_workspace_bytes` diagnostic excludes these sensitivity buffers.

The new native setup/gradient profile shows why this is principally an allocation
improvement. At 200 effects, the sensitivity phase is around 1% or less of total
evaluation time in the tested binomial cases. Whole evaluations still request
99 C++ allocations in the independent cases and 369 in the wider sparse case,
excluding Eigen/direct malloc. The warmed solve-loop guard does not imply an
allocation-free whole gradient. Fresh evaluator discovery remains substantial:
the descriptive 13-fixed-coordinate sample took 8.48 ms and 14,704 C++ allocations,
versus a median 0.861 ms changing-point evaluation. Setup is a single sample here,
so these numbers locate costs rather than establish a setup timing improvement.

Five-repeat full fits at 200 effects give the following before/after medians,
including runtime construction and excluding compilation/JIT:

| Model | Before (ms) | After (ms) | Before setup (ms) | After setup (ms) |
| --- | ---: | ---: | ---: | ---: |
| Poisson | 3.340 | 4.439 | 1.101 | 2.196 |
| Wide sparse Poisson | 4.822 | 4.157 | 1.879 | 1.277 |
| Binomial, 13 fixed coordinates | 25.415 | 26.411 | 6.457 | 7.374 |

Setup values belong to each median full-fit sample. These mixed results do not
establish a general full-fit speedup: setup variation exceeds the expected small
sensitivity savings. All 30 timed fit repetitions across screening configurations
converged and passed independent score checks. Default-screening fitted parameter
differences were at most 1.6e-15 and objective differences at most 1.2e-13.

Reproduce the profiling and full-fit workloads with:

```sh
python3 julia/benchmarks/native_allocations.py --output build/julia-benchmarks/sensitivity-allocations
python3 julia/benchmarks/native_gradient_profile.py --label current
julia --project=. julia/benchmarks/nonlinear_suite.jl 200 5 build/julia-benchmarks/sensitivity_current_200.csv poisson,poisson_sparse_wide,many_fixed
```

The recorded `sensitivity_before_200.csv`, `sensitivity_after_200.csv`,
`native_gradient_before.csv`, and `native_gradient_after.csv` have adjacent
source/measurement metadata.
Reference checks cover the Laplace approximation rather than exact integration.

Final validation passed all 602 Julia checks, 12 targeted C++ programs, and two
AddressSanitizer runs. The sparse solve regression includes reused workspaces
across size/pattern changes, aliased RHS/output, column views, dimension rejection,
and recovery after failed numeric factorization.

## Integrated existing sparse contraction: December 21, 2026

The public stats evaluator used by Julia now reuses the existing sparse iteration
workspace's direct reverse contraction and single-adjoint calculation for
eligible one-worker general-sparse gradients. Both native entry points call the
shared `laplace_trace_adjoint.hpp` implementation. The integration uses the
current validated Hdot tapes and numeric factor rather than constructing a second
workspace/provider pool. It skips constructing all mode directions and sparse
Hdot matrices when that existing direct route succeeds.

Diagonal/tridiagonal, dense, and multiworker paths retain their existing behavior.
The selected-inverse fill estimate remains bounded by the smaller of the old
dense payload and 64 MiB. Restricted trace records retain a separate 64 MiB cap;
unsupported selected entries or cap exhaustion use exact directional Hdot and
selected/streamed trace fallback. These are strategy/record bounds, not a total
native-memory limit. The native `sparse_trace_memory_cap_bytes` option can lower
the direct sparse record cap or disable that route for validation.

Local Apple M3 / Julia 1.13.4 five-repeat full-fit medians at 200 random effects,
with default primal screening, include fresh runtime construction and exclude
compilation/JIT, closing, covariance, and independent reference validation:

| Model | Before full fit (ms) | After full fit (ms) | Before gradient phase (ms) | After gradient phase (ms) |
| --- | ---: | ---: | ---: | ---: |
| Poisson, independent | 4.164 | 3.472 | 0.896 | 0.925 |
| Poisson, wide sparse | 5.217 | 4.786 | 1.280 | 0.948 |
| Binomial, 13 fixed coordinates, independent | 24.544 | 26.322 | 8.570 | 8.443 |
| Binomial, 13 fixed coordinates, wide sparse | 48.482 | 25.531 | 31.580 | 7.794 |

The correlated 13-coordinate case improved about 1.90 times in full-fit wall time
and 4.05 times in its aggregate gradient phase. The wide sparse pattern in this
fixture couples ten pairs of effects (lag 190); it is not representative of all
sparse correlation/fill patterns. The independent cases do not establish a gain:
their gradient phase was essentially unchanged, while setup timing varied.

All 40 timed fits across the four cases and two screening configurations
converged. Median fitted objectives matched the baseline, and default-screening
parameter differences were below 1.6e-15. Independent dense Julia/ForwardDiff
references validate modes, curvature, Laplace values, and finite-difference
marginal scores. This validates the Laplace approximation, not exact integration.

The larger sparse case now retains 1,006,360 bytes (about 0.96 MiB) of direct trace
workspace, versus zero reported direct-trace workspace before this route was
enabled. That counter excludes graphs, factors and other storage; the speed gain
does not establish a reduction in total memory. Buffers are released when their
owner is closed or retaped.

Reproduce the expanded case with:

```sh
julia --project=. julia/benchmarks/nonlinear_suite.jl 200 5 build/julia-benchmarks/sparse_reuse_current_200.csv poisson,poisson_sparse_wide,many_fixed,many_fixed_sparse
```

`sparse_reuse_before_200.csv` and `sparse_reuse_after_200.csv` retain the reported
measurements and adjacent metadata. Native regression coverage compares the
direct route with disabled, forced-cap-fallback, and two-worker execution through
moving parameters and topology changes, including recovery after an extreme
trial. The nonlinear Julia suite now includes the correlated 13-coordinate case.

Integration validation passed 650 Julia checks, 13 targeted C++ programs, and
three AddressSanitizer runs, including the shared native workspace entry point.

## Connected and higher-fill validation before streamed reverse seeding: December 21, 2026

The benchmark models now also include fully connected latent precision graphs,
rather than only the ten coupled pairs in the preceding wide sparse example.
Their normalized Gaussian innovation prior has primary lag 1 with coefficient
0.4. The connected case adds lag `round(sqrt(n))` with coefficient 0.2; the
higher-fill case adds lags 3, 17 and 43 sharing total coefficient 0.2. The
innovation transform is unit lower-triangular, so no additional prior determinant
term is needed. Both cases use binomial observations and 13 fixed coordinates.

This comparison uses the same native public evaluator and optimizer, with the
general-sparse direct route disabled or enabled. Five-repeat medians alternate
route order after warm-up. Timings include native evaluator construction and
fitting; model/data construction, destruction, result checking, Julia/FFI,
compilation and JIT are excluded. These are native full fits rather than complete
Julia-call timings and are not directly comparable to the preceding table's
absolute times. Outer tolerance is 1e-5 and inner tolerance is 1e-10 for both routes.

| Model | Effects | Directional fit (ms) | Integrated fit (ms) | Selected estimate / budget (bytes) | Direct route eligible |
| --- | ---: | ---: | ---: | ---: | --- |
| Connected | 80 | 30.562 | 30.520 | 73,760 / 51,200 | No |
| Higher fill | 80 | 46.429 | 45.422 | 179,648 / 51,200 | No |
| Connected | 200 | 88.797 | 46.169 | 248,768 / 320,000 | Yes |
| Higher fill | 200 | 214.699 | 221.149 | 832,736 / 320,000 | No |

The connected 200-effect case improved about 1.92 times. The other three cases
correctly retain the exact memory-bounded fallback and do not establish a timing
gain. Their paired fitted estimates and objectives were identical. Across all
40 timed fits, every run converged; maximum paired parameter difference was
2.9e-15 and objective difference 3.5e-13. Median fitted scores also agree with
reoptimized native value differences. These fallback cases demonstrate the
memory policy, rather than a reason to relax it automatically.

The independent Julia/ForwardDiff innovation model checked all eight reported
fitted points. Its largest objective discrepancy was 3.9e-10, and its largest
finite-difference marginal score infinity norm was 7.5e-6. It uses separate dense
mode/curvature calculations and validates the same Laplace approximation.

The eligible connected case retains 1,147,264 bytes of direct trace scratch.
Ineligible cases retain zero reported direct trace scratch. These counters and
selected-storage estimates do not measure total or peak process memory. No new
production engine code was added for this validation extension.

Reproduce with:

```sh
python3 julia/benchmarks/native_connected_suite.py
julia --project=. julia/benchmarks/connected_reference.jl
```

`native_connected_suite.csv` and JSON metadata record fits, paired agreement,
memory strategy, source hashes, and timing scope. The independent checker writes
`native_connected_suite_reference.csv` and TOML metadata. Both connected models
are also included in the package's nonlinear mode/gradient and full-fit tests.

Final validation passed all 738 Julia checks. Four connected/higher-fill native
sanitizer runs passed, covering both sizes and both route outcomes; all eight
native fitted points passed the separate independent Julia checker.

## Streamed inverse seeds for higher fill: December 21, 2026

Profiling the 200-effect, 13-coordinate higher-fill case showed about 2.18 ms in
directional Hdot and 2.07 ms in trace work within a 5.72 ms changing-point native
value/gradient call. Quadra's existing banded backend supplies logdet calculations,
not an inverse-trace interface, so it is not a direct replacement for this phase.

The existing restricted reverse contraction now accepts streamed inverse seeds
when a selected inverse exceeds the unchanged storage estimate/budget. The
accessor composes the same unit-column `solve_into` operations used by existing
streaming trace contractions and retains only one column. The established
reverse contraction and single-adjoint helper are unchanged. Low-fill cases keep
their faster selected inverse; no new factorization or derivative algorithm was
introduced. The 64 MiB record cap and exact directional fallback remain active.

In a changing-point prototype, the higher-fill 13-coordinate gradient stage fell
from 4.557 ms to 2.489 ms, with maximum score difference below 5.2e-13. Inverse
column payload was 4,800 bytes at 200 effects: RHS, solution, and solve scratch.
For the connected low-fill case, streaming was slower (0.882 ms versus 0.414 ms),
supporting the decision to keep the selected inverse when it fits the budget.
This probe excludes mode solving and Julia/FFI and returns different result
payloads between entry points, as documented by its metadata.

Five-repeat matched native full fits, using the same measurement boundaries as
the preceding connected suite, now give:

| Model | Effects | Directional fit (ms) | Integrated fit (ms) | Inverse-seed strategy |
| --- | ---: | ---: | ---: | --- |
| Connected | 80 | 31.199 | 16.049 | One streamed column |
| Higher fill | 80 | 44.967 | 24.107 | One streamed column |
| Connected | 200 | 89.149 | 46.038 | Selected inverse |
| Higher fill | 200 | 214.376 | 142.282 | One streamed column |

All 40 timed fits converged and matched fitted points to within 2.1e-14, with
objective differences below 3.5e-13. The higher-fill 200-effect full fit improved
about 1.51 times against the matched directional route. Independent dense
Julia/ForwardDiff checks passed for every reported fit: maximum objective
discrepancy below 3.9e-10 and score infinity norm below 7.5e-6.

The higher-fill 200-effect case retains 1,321,736 bytes of reverse trace workspace.
The on-demand inverse accessor adds transient payload of three n-vectors, plus
object overhead; it stores no selected inverse. This preserves the selected-fill
budget but does not establish a total or peak memory reduction. For the direct
streamed route, `hdot_ms` includes inverse-column solves during seeding; the phase
breakdown must not be read as eliminating that solve work.

Reproduce with:

```sh
python3 julia/benchmarks/native_gradient_profile.py --high-fill --label highfill_current
python3 julia/benchmarks/native_reuse_audit.py --streamed-high-fill --output build/julia-benchmarks/streamed_trace_probe.csv
python3 julia/benchmarks/native_connected_suite.py --output build/julia-benchmarks/native_connected_streamed.csv
julia --project=. julia/benchmarks/connected_reference.jl build/julia-benchmarks/native_connected_streamed.csv
```

The accessor's regression checks cover numeric/pattern/dimension refreshes,
failed-factor rejection, repeated-column reuse, dense inverse agreement, and
Eigen's no-allocation guard after warm-up. Direct-route regressions compare
selected and higher-fill streaming cases with disabled, forced-cap, and two-worker
paths through topology changes and recovery after an extreme trial.

Final validation passed 738 Julia checks, 13 native C++ programs and three
AddressSanitizer runs. All eight fitted points also passed the independent Julia
checker. The warmed inverse accessor passes Eigen's no-malloc guard; this does
not imply allocation-free whole evaluations or per-call accessor construction.

## Inverse alternatives and 501-effect validation: December 22, 2026

Two bounded alternatives were investigated without changing production code.
Both use the current higher-fill model's solved curvature. Matrix RHS batches use
the existing `SparseHuuFactorization::solve(MatrixXd)` API; the storage prototype
applies the same Takahashi recurrence to CSC values with binary-search lookup.
The latter is benchmark-only and is not a second supported backend.

Fixed-curvature inverse-kernel medians, 11 samples, in fresh forward/reverse
width-order processes:

| Effects | Width order | Current one-column (ms) | Best matrix batch (width / ms) |
| --- | --- | ---: | ---: |
| 200 | Forward | 2.550 | 8 / 2.047 |
| 200 | Reverse | 2.058 | 8 / 2.080 |
| 501 | Forward | 15.980 | 8 / 17.049 |
| 501 | Reverse | 17.041 | 8 / 17.032 |

The apparent small-case benefit was order-sensitive and did not persist at 501
effects. Width-eight explicit buffer payload is 5.3 times the current accessor's
three-vector payload, excluding internal Eigen solve temporaries. This does not
justify a default batch or a full-fit speedup claim. Production keeps one column.

Changing-curvature selected-inverse constructor medians, with alternating
constructor order and separate excluded allocation samples:

| Effects | Hash storage (ms) | Compact prototype (ms) | Hash C++ new requests | Compact C++ new requests |
| --- | ---: | ---: | ---: | ---: |
| 200 | 0.978 | 3.516 | 9,946 | 5 |
| 501 | 3.168 | 13.144 | 30,135 | 5 |

The prototype matches the production selected entries exactly and also passes
dense-inverse checks at every scale. Despite much lower allocation traffic and a
smaller strategy estimate, its binary-search lookups make construction about
3.6–4.1 times slower. These are construction measurements, excluding numeric
factorization, the common input L copy, checking and destruction; they are not
full-fit or process-peak-memory comparisons. The existing hash/streamed strategy
is retained. No production memory bound was relaxed.

The unchanged engine was also checked with 501-effect connected and higher-fill
native full fits, five timed repetitions per route and case. All fits converged.
The connected directional/integrated medians were 313.304 / 169.488 ms, and the
higher-fill medians were 935.232 / 747.830 ms. These include native evaluator
setup and fitting, exclude Julia/FFI and model construction, and use the same
initialization and stopping criteria as the preceding native suite. They extend
validation coverage rather than establish a new optimization in this pass.

Independent dense Julia/ForwardDiff checks passed for both routes at all reported
501-effect fitted points. Maximum objective discrepancy was below 4.0e-9 and
fitted score infinity norm below 3.7e-6. Numerical references and native paired
fits also passed at 200 effects in that run. Both exploratory C++ probes passed
AddressSanitizer at a non-multiple batch size of 83. Production core/header
hashes were unchanged, so the full package suite was not rerun for these
benchmark/documentation additions; the preceding 738-check run remains the
production validation baseline.

Reproduce the probes and larger fitted-point checks with:

```sh
python3 julia/benchmarks/native_inverse_probes.py
python3 julia/benchmarks/native_connected_suite.py --sizes 200,501 --output build/julia-benchmarks/native_before_compact.csv
julia --project=. julia/benchmarks/connected_reference.jl build/julia-benchmarks/native_before_compact.csv
```

`inverse_probes/batches.csv`, `storage.csv`, and `metadata.json` record kernel
boundaries, counters and source hashes. The fitted-point checker records its
separate independent results and input hash. Allocation scope is C++ allocator
entry points: Eigen sparse `new[]` is counted, while direct/Eigen malloc is not.

## Reuse discovery modes during Julia setup: December 22, 2026

The native `ExactLaplaceEvaluator` constructor already solves the conditional
mode for structural discovery and exposes it through `random_mode()`. The Julia
runtime was then initializing its value cache from the caller's original guess,
repeating that cold solve. It now reuses the existing discovered mode for that
cache evaluation. Explicit `retape!` also adopts its replacement evaluator's
discovered mode before initializing the new cache. No solver, derivative
algorithm, new persistent cache, Julia keyword or ABI change was introduced.

The value-cache evaluation still verifies mode convergence and curvature. The
caller's original initial-random vector is retained for `reset!`; discovery
failure and nonfinite-state checks still propagate through the existing path.

Seven-repeat local Julia-facing measurements at 80 effects, with zero and distant
(-5) initial random guesses, show the tracked second pass dropping to one Hessian
sweep in every case. Discovery work is not in that counter but remains included
in setup wall time; the claim is removal of repeated cold work, not a one-sweep
total constructor.

| Model | Initial guess | Second-pass Hessians, before → after | Setup (ms), before → after | Complete fit (ms), before → after |
| --- | ---: | ---: | ---: | ---: |
| Poisson | 0 | 6 → 1 | 0.477 → 0.415 | 1.388 → 1.384 |
| Poisson | -5 | 8 → 1 | 0.505 → 0.606 | 1.433 → 1.501 |
| Binomial | 0 | 5 → 1 | 0.858 → 1.316 | 1.844 → 1.585 |
| Binomial | -5 | 10 → 1 | 0.691 → 0.531 | 1.607 → 1.387 |
| Nonlinear abundance | 0 | 9 → 1 | 1.793 → 0.523 | 2.872 → 1.547 |
| Nonlinear abundance | -5 | 18 → 1 | 2.022 → 1.499 | 2.835 → 2.701 |
| Higher fill, 13 fixed coordinates | 0 | 5 → 1 | 4.202 → 4.131 | 25.205 → 26.045 |
| Higher fill, 13 fixed coordinates | -5 | 7 → 1 | 5.009 → 4.637 | 25.964 → 24.869 |

Setup and complete-fit medians come from separate samples, so they must not be
subtracted to estimate optimizer cost. Timings include fresh runtime creation,
with compilation/JIT, closing, diagnostic reads and independent checking excluded.
All 56 timed fits per version converged; median fitted parameters and objectives
were identical between versions. Independent Julia/ForwardDiff checks validate
initial values/modes and median fitted values/scores. The stable result is less
repeated work; the mixed wall times do not establish a universal speedup.

```sh
julia --project=. julia/benchmarks/runtime_setup.jl 80 7 build/julia-benchmarks/runtime_setup_current.csv
```

`runtime_setup_before.csv` and `runtime_setup_after.csv` plus adjacent metadata
retain the measurements, counters and source hashes. Native discovery remains
necessary, and the initial cache still performs one validation evaluation.

Final validation passed all 744 Julia checks, including constructor work and
explicit retape/reset/score regressions. Existing independent initial-mode and
full-fit checks passed for all benchmark cases. The native solver core was not
modified in this change; both optimizations reuse its existing mode getter.

## Remaining performance work

- Follow the [native reuse audit](NATIVE_REUSE_AUDIT.md) before adding engine code.
  Extend the connected/high-fill comparisons to larger models, measured peak
  native memory and multiple platforms; profile remaining inverse-column solve
  costs and record-cap-triggered fallback.
- Reduce remaining whole-gradient allocations in sparse Hdot containers,
  selected-inverse map nodes, and objective/result ownership. Use the separate
  setup profile to investigate graph discovery and runtime construction costs.
- Investigate Gaussian elimination and profiling beyond the exposed conditional
  quadratic shortcut, and measure remaining mode-solve costs for nonlinear models.
- Extend external comparisons to correlated nonlinear effects and larger models,
  retaining matched objectives and explicit initialization/stopping differences.
- Measure process peak memory, scaling, worker counts, and compilation costs on
  multiple platforms; retain hardware and source metadata with results.
- Add persistent joint evaluation if joint-only workloads justify it.

Arbitrary Julia objectives use ForwardDiff and Optim; they are not translated into
Quadra's C++ tape. Marginal Hessians and optional fitted covariance currently use
central differences of exact marginal gradients. General parameter transforms,
reporting, and sampling remain outside this wrapper's current interface.
