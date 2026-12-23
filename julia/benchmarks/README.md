# Reproducible benchmarks

Allocation scope throughout these probes is the allocator entry point: C++
`new`/`new[]` hooks include Eigen sparse arrays allocated through those calls.
Direct `malloc` and Eigen dense buffers allocated through malloc are not counted.
Older metadata's shorthand "excludes Eigen" means those untracked Eigen malloc
paths, not every Eigen allocation. Eigen's no-malloc guard is a separate check.

For the mapping between Julia and existing native implementations, see the
[native reuse audit](../NATIVE_REUSE_AUDIT.md). Before adding engine code, compare
the existing entry points at matched objectives and evaluation boundaries.

```sh
python3 julia/benchmarks/native_reuse_audit.py
```

This optional native-only probe compares the public stats gradient stage used by
Julia against the existing sparse iteration workspace with a persistent Hdot
pool. It alternates execution order after warm-up at identical solved modes;
checks every gradient pair and finite-difference marginal scores at two moving
points; and records compiler/source metadata. It excludes mode solving, mixed
derivatives, Julia, compilation/JIT, and full fitting. The candidate returns only
a gradient, while the public stats call also returns objective/mode diagnostics.
C++ allocation counts exclude Eigen/direct malloc. The audit probe itself does
not change production backend selection or establish a full-fit speedup. The
subsequent production integration and full-fit measurements are described in
[PERFORMANCE.md](../PERFORMANCE.md).

To probe the bounded inverse-column seeding composition on higher fill:

```sh
python3 julia/benchmarks/native_reuse_audit.py --streamed-high-fill --output build/julia-benchmarks/streamed_trace_probe.csv
python3 julia/benchmarks/native_gradient_profile.py --high-fill --label highfill_current
```

The streamed candidate uses existing unit-column solves, reverse contraction and
adjoint helper. Its inverse payload is three n-vectors, excluding factors, graphs
and trace records. `candidate` identifies the path in the CSV; the historical
`existing_workspace_ms` column contains candidate timing for either mode.
Production preserves the selected-fill budget: when it does not fit, the reverse
contraction can use one streamed column instead. Record-cap or unsupported-entry
failures still use exact directional fallback. In the direct streamed route,
Hdot phase time includes its inverse-column solves.

From the repository root, with Julia dependencies instantiated:

```sh
julia --project=. julia/benchmarks/laplace_runtime.jl 100,1000 8
```

This compares persistent exact value/gradient calls against numerical gradients
of persistent and stateless marginal values, for diagonal and tridiagonal random
precision models. Every timing batch changes parameters. Accuracy, tape reuse,
and backend selection are checked. Compilation/setup are reported separately;
Julia warm-up is excluded. Allocation counts cover Julia, not the C++ heap.

For the optional external comparison, create a separate environment:

```sh
julia --project=julia/benchmarks/mixedmodels -e 'using Pkg; Pkg.develop(path=pwd()); Pkg.instantiate()'
julia --project=julia/benchmarks/mixedmodels julia/benchmarks/mixedmodels/compare.jl
```

This fits the same balanced Gaussian random-intercept marginal ML model with
Quadra and MixedModels. MixedModels is measured with its default optimizer and
with analytic-gradient L-BFGS. Fresh runtime/model construction and complete fits
are timed; C++ compilation, Julia JIT, and covariance calculations are excluded.
Quadra uses all three fixed coordinates; MixedModels profiles Gaussian parameters.
Starts and stopping rules follow the explicit script settings. Objective and
parameter agreement are asserted, not inferred from solver status alone.

CSV results and adjacent TOML environment metadata go to
`build/julia-benchmarks/`. Both scripts accept sizes, repetition count, and an
output CSV path as positional arguments. Run timing scripts sequentially on an
otherwise idle system. Comparisons cover these specific models and settings;
they do not establish a package-wide speed ranking.

## Native phase profile and factorization reuse

```sh
julia --project=. julia/benchmarks/profile_native.jl 100,1000 3
c++ -std=c++17 -O3 -I. -Iexternal/eigen julia/benchmarks/factorization_reuse.cpp -o /tmp/quadra-factorization-benchmark
/tmp/quadra-factorization-benchmark > build/julia-benchmarks/factorization_reuse.csv
```

The native profile compares general mode solving against `quadratic_random=true`
with one, two, and automatically chosen Hdot workers. It records requested and
actual worker counts. The native profile checks balanced Gaussian ML estimates against a closed-form
reference. It reports the median fit's wall time and matching cumulative phase
timings, excluding runtime construction and compilation. Factorization,
sensitivity, Hdot, and trace timings are components of the gradient timing;
do not add them a second time. Deferred mixed-derivative completion is included
in the gradient phase. The profile asserts one mixed sweep per requested exact
gradient, with no mixed sweeps for value-only trials after discovery. Native
phase timers do not measure allocations.

The C++ microbenchmark alternates fresh and reused factorization timing order on
the same changing numeric matrices. It compares log determinants outside timed
regions and reports 51-sample medians for a tridiagonal and a sparse lag-70 case.
It isolates factorization cost, not full mixed-model fitting. Record compiler,
hardware, and source metadata when comparing results across runs. Run these
commands sequentially after other tests and benchmarks have stopped.

## Value-only line-search trials

```sh
c++ -std=c++17 -O3 -pthread -I. -Iexternal/eigen -Iexternal/had -Iexternal/LBFGSpp/include julia/benchmarks/line_search_trials.cpp -o /tmp/quadra-line-search-benchmark
/tmp/quadra-line-search-benchmark > build/julia-benchmarks/line_search_trials.csv
```

This alternates full and value-only trial evaluation order for identical changing
parameters in two independent persistent evaluators. It checks marginal values,
modes, and mixed-sweep counts, with setup excluded and 51-sample medians. It
measures trial evaluation, not full fitting. Accepted points still require exact
gradients; the native fit profile captures that cost.

## General nonlinear mixed models

```sh
julia --project=. julia/benchmarks/nonlinear_suite.jl 80 3
# A larger run, or a fresh process for one model:
julia --project=. julia/benchmarks/nonlinear_suite.jl 200 3 build/julia-benchmarks/nonlinear_200.csv
julia --project=. julia/benchmarks/nonlinear_suite.jl 80 3 build/julia-benchmarks/poisson.csv poisson
```

The suite includes Poisson and binomial effects, nonlinear abundance observations,
AR(1) effects, banded and wider sparse correlation, and 13 fixed coordinates.
It compares inner primal screening on/off at the same accuracy, with no quadratic
shortcut. Each case measures changing-point warm evaluations, deliberately reset
difficult modes, and complete fits including runtime construction. Compilation,
JIT warm-up, and independent reference checking are excluded from timing. Difficult
mode timings include reset; Julia allocation counts exclude reset and measure
only the in-place value/gradient call.

Independent dense Julia/ForwardDiff mode, Hessian, and finite-difference
Laplace-gradient checks precede timing. These validate the Laplace approximation
and its derivatives; they do not establish exact non-Gaussian integration. Converged fits must also match independent marginal values
and reference scores at the fitted parameters. Moving-parameter regression tests
check tape reuse. All timed-fit successes are counted, alongside the median sample. Outer exact-gradient tolerance is 1e-5 (300 iteration limit),
and fitted independent finite-difference scores must be below 2e-4. Failed fits
are recorded rather than ranked as successful speedups.

CSV records include gradient norms, parameters, backend selection, inner work
counts, Julia allocation bytes, and process high-water RSS bytes. RSS includes
Julia JIT and dense references and increases across a multi-case process; it is
**not** an isolated native-heap measurement or evidence of a memory reduction.
Use separate per-model invocations for process-level investigations. Adjacent
TOML metadata records measurement boundaries and source hashes. Screened/rejected
trial counts explain kernel gains; full-fit timings determine practical impact.

## Native allocations and trace workspace reuse

Connected precision patterns and higher fill are covered by:

```sh
python3 julia/benchmarks/native_connected_suite.py
julia --project=. julia/benchmarks/connected_reference.jl
```

These compare matched native full fits with the general-sparse direct route
disabled/enabled, alternating order after warm-up at 80 and 200 effects. Both
models have 13 fixed coordinates and a normalized multi-lag innovation prior
whose lag-1 edges connect every effect. The runner records selected-storage
estimates/budgets and retained trace scratch. It includes native evaluator setup
and fitting, excluding model/data creation, closing, Julia/FFI and compilation.
It checks every fit's convergence and paired agreement; the separate Julia
checker validates every median fitted point against an independent dense
ForwardDiff model. Its CSV parser expects the runner's numeric/semicolon format.
Both fixtures are also available as `many_fixed_connected` and `many_fixed_fill`
in `nonlinear_suite.jl` and package regression tests. Higher fill can rule out a
stored selected inverse; the current route then uses bounded inverse-column
seeds. Record-cap or unsupported-entry failures retain exact directional fallback.

The nonlinear suite also accepts `many_fixed_sparse`, a binomial model with
13 fixed coordinates and the wider sparse correlation pattern. It is included
in the default case list and independent Julia accuracy/full-fit checks:

```sh
julia --project=. julia/benchmarks/nonlinear_suite.jl 200 5 build/julia-benchmarks/sparse_reuse_current_200.csv poisson,poisson_sparse_wide,many_fixed,many_fixed_sparse
```

```sh
python3 julia/benchmarks/native_allocations.py
# Optional dimensions / output:
python3 julia/benchmarks/native_allocations.py --n 2000 --fixed 12 --output build/julia-benchmarks/native-allocations
```

This builds an optional native-only probe; Python is not a runtime dependency of
Quadra.jl. Each probe mode runs in a fresh C++ process without Julia or reference
AD/JIT memory. The changing-point direct contraction benchmark alternates fresh
and retained workspace timing order and checks against analytic partial trace
gradients. Allocation counting is performed separately from timing.

The `sensitivity` mode alternates the former owned per-direction solves with a
retained-output loop using `SparseHuuFactorization::solve_into`. It changes mixed
derivative columns, checks the linear-system residuals, and forbids Eigen malloc
and C++ `new` during a warmed retained loop. Factorization is excluded. Reported
direction/scratch bytes exclude factors; each factor additionally caches its LDLT
diagonal. The guard covers this solve loop, not a whole marginal gradient.

`cpp_new_calls` and `cpp_new_bytes` count requested C++ operator-new allocations;
they exclude direct malloc/Eigen allocation. The warmed retained kernel also runs
with Eigen allocation forbidden (assertions enabled). Passing both checks does
not imply the whole marginal-gradient call is allocation-free. The trace probe's
RSS includes both fresh and retained variants and is not a paired memory comparison.

The sparse modes compare the legacy dense inverse-column trace with one selected
inverse per point, using the same sparse factor and changing diagonal derivatives
across fixed directions. They check against an independent AR-chain inverse.
Each mode has its own process, so peak RSS includes its complete native setup but
excludes Julia/JIT. RSS is reported on macOS/Linux; zero means unavailable on
other platforms. Dense payload bytes report the old Eigen matrix allocation,
which operator-new counting does not capture. Selected-inverse map allocations
are still expected and depend on fill, even though the dense matrix is avoided.
The production gradient uses a conservative storage estimate: at most the smaller
of the old dense payload and a 64 MiB estimate for selected storage. High fill or
unsupported derivative entries use exact streamed columns, sharing each solve
across active directions; the estimate is not a strict allocator memory limit.

The default modes write CSVs plus `metadata.json` under
`build/julia-benchmarks/native-allocations/`. Metadata records compiler flags,
measurement boundaries, hardware, and source hashes. The kernel memory cap limits
used operation-log bytes; a retained workspace may keep capacity from an earlier
larger call. Native C++ callers can release an explicit workspace; Julia runtime
owners release their buffers on close or retape.

To separate fresh evaluator setup from changing-point gradients, run:

```sh
python3 julia/benchmarks/native_gradient_profile.py --label current
```

This profiles binomial models with two and 13 fixed coordinates and a wider sparse
precision. CSV rows contain one setup measurement and the median evaluation's
phase/counter values. Setup is descriptive, without repeated timing. Counters
exclude Eigen/direct malloc; result destruction and model construction are outside
timing, while allocation hooks remain enabled during evaluation. JSON metadata
records these boundaries, compiler flags and source hashes. Use a fresh label for
before/after runs to preserve results. Full-fit accuracy/timing still comes from
`nonlinear_suite.jl`.

## Matched Poisson and binomial GLMM comparison

```sh
julia --project=julia/benchmarks/mixedmodels julia/benchmarks/mixedmodels/compare_glmm.jl
```

Use the optional environment setup above. This compares independent random
intercepts against MixedModels at the same Laplace likelihood (`nAGQ=1`,
`fast=false`), with explicit binomial trial weights. It checks full likelihood,
intercept, and random SD agreement. Timings include fresh runtime/model creation
and fitting, exclude compilation/JIT/cleanup/covariance, and use default package
starts as documented in TOML metadata. Stopping criteria differ and are recorded.
The cases have one observation per group and two fixed coordinates in Quadra;
they do not cover correlated effects or establish a package-wide ranking.

## Runtime initialization reuse

```sh
julia --project=. julia/benchmarks/runtime_setup.jl 80 7 build/julia-benchmarks/runtime_setup_current.csv
```

This measures separate fresh-runtime setup and complete fresh-runtime-plus-fit
medians for Poisson, binomial, nonlinear abundance and higher-fill models, using
zero and distant random starts. Setup counters describe the tracked cache
initialization evaluation; native discovery work is excluded from those counters
but included in wall time. Setup/full-fit medians are selected independently and
must not be subtracted as a phase breakdown. Compilation/JIT, closing, counter
reads and independent reference checks are excluded. Every fit must converge;
initial modes/values and fitted scores use the independent Julia reference.

## Inverse solve and storage audit probes

```sh
python3 julia/benchmarks/native_inverse_probes.py
```

This runs two benchmark-only investigations at 200 and 501 effects. The batch
probe compares the current one-column accessor with existing matrix RHS solves
at widths 1, 2, 4, 8 and 16, in separate forward/reverse width-order processes.
It checks inverse entries and matrix-solve residuals; setup, factorization and
checking are excluded from timing. Reported buffer payload omits Eigen internal
temporaries and allocator overhead.

The storage probe compares the production hash-based selected inverse with a
benchmark-only CSC/binary-search representation of the same Takahashi recurrence.
Both are checked against each other and a dense inverse through changing scalar
precision scales. Constructor order alternates; allocation counting is a separate
excluded sample. Shared input factors/L copies, reference checks and destruction
are excluded. C++ `new` counters include Eigen sparse arrays using `new[]`, while
malloc buffers remain untracked. Both variants may coexist during validation, so
this is not a peak-memory comparison.

CSV and compiler/source/scope metadata are written under
`build/julia-benchmarks/inverse_probes`. Neither experiment selects a production
backend or changes the package API. The compact prototype remains confined to
the benchmark directory because reduced allocation counts did not produce a
construction-time improvement. Kernel ratios are not full-fit speedups.
