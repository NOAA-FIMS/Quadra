# Quadra.jl

A Julia package wrapping Quadra's C++ automatic differentiation engine. It
provides joint objective derivatives, persistent exact Laplace marginal gradients,
conditional random-effect modes, sparse precision solves, and native mixed-effects
fitting. Native model formulas remain in C++; Julia controls compilation, data,
parameters, and numerical outputs. Julia callables can also be fitted using
ForwardDiff and Optim.

## Local installation

Requires Julia 1.10 or later and a C++17 compiler (`c++` by default). The checked
out repository includes the native headers and dependencies. From this directory:

```sh
julia --project=. julia/examples/normal.jl
julia --project=. julia/examples/run_all.jl
julia --project=. -e 'using Pkg; Pkg.test()'
```

To use this checkout from another Julia environment:

```julia
using Pkg
Pkg.develop(path="/path/to/Quadra")
using Quadra
```

After these package changes are merged, installation directly from GitHub is:

```julia
using Pkg
Pkg.add(url="https://github.com/NOAA-FIMS/Quadra.git")
using Quadra
```

The package is not yet registered in General, so `Pkg.add("Quadra")` is a
post-registration instruction. There are no prebuilt native artifacts. A local
C++17 compiler is required; the package ships its vendored native headers.
On macOS, use the Xcode command-line tools. On Linux, use GCC or Clang. The
Windows CI configuration uses MSYS2 UCRT64 GCC; put its `bin` directory on PATH
so the compiler and runtime DLLs can be found. The generated DLL statically links
the GCC and C++ runtimes to avoid collisions with runtimes already loaded by Julia. MSVC is not currently supported
by the compiler command builder. `CXX` must name one compiler executable;
pass extra compiler arguments through `flags`.

If Juliaup installed Julia but Bash cannot find it, run
`"$HOME/.juliaup/bin/julia"` or add `$HOME/.juliaup/bin` to PATH.

## Defining a model

A model header must define `QuadraJuliaModel` with this evaluation interface
and either a default constructor or a constructor taking a data vector:

```cpp
#include <vector>
struct QuadraJuliaModel {
  template <class T>
  T evaluate(const std::vector<T>& p) const {
    const T residual = p.at(0) - T(2.0);
    return T(0.5) * residual * residual;
  }
};
```

The bridge includes Quadra's AD headers before the model. Evaluation must work
for both `double` and `quadra::AD`. Validate parameter counts before indexing.
Pass data from Julia with `compile_model(...; data=values)` and accept it through
`QuadraJuliaModel(const std::vector<double>& data)`. The finite Float64 data
vector is copied into the handle. Default-constructed models remain supported
when no data is supplied. Joint evaluation constructs a fresh model and tape; `LaplaceModel` retains its model and tapes.
Models requiring Quadra's context interface can expose this simpler method
through a small C++ adapter.

```julia
model = compile_model("my_model.hpp"; nparameters=1)
try
    value(model, [3.0])       # 0.5
    gradient(model, [3.0])    # [1.0]
    hessian(model, [3.0])     # 1 × 1 Matrix
    evaluate(model, [3.0])    # named tuple with all three
finally
    close(model)
end
```

`evaluate(...; order=0)` skips differentiation; `order=1` computes first-order
adjoints only; `order=2` computes the Hessian. Unrequested fields are `nothing`.
Input vectors are copied to contiguous Float64 storage. Hessians use Julia's
column-major matrix layout. C++ exceptions are translated into Julia errors.
Calls and library closing share a lock for each compiled model to protect its native AD tape.

`compile_model` accepts `cxx` (one executable path, also configurable via `CXX`)
and a vector of additional compiler `flags`. Each build has a unique temporary
library path so recompilation does not overwrite a loaded library. `close` is
idempotent, unloads the library, and removes its temporary build directory;
Julia's process-exit cleanup retries files that an OS keeps locked. A finalizer
also releases the library, but deterministic cleanup should use `try/finally`.
Using a closed model throws an error. Missing compilers and compiler failures
produce actionable errors, including native compiler diagnostics.

The example scripts enable persistent caching by default; see the
[example caching controls](examples/README.md#native-build-caching). Direct calls
to `compile_model` remain uncached unless a cache directory is supplied. Use a
writable cache outside the package tree:

```julia
cache = joinpath(tempdir(), "quadra-native-cache")
model = compile_model("my_model.hpp"; nparameters=1, cache_dir=cache)
```

The key includes preprocessed code (including transitive headers), compiler
identity, and flags. Each cache hit is loaded through a private library copy;
models never share native global state just because their binaries match.
Preprocessing is still required to validate a cache hit. Data and parameter
counts are runtime inputs and do not change the binary. Cached entries persist
until that cache directory is removed.

The public API consists of the exported `CompiledModel`, `compile_model`,
`evaluate`, `value`, `gradient`, `hessian`, `laplace`, `fit`, and `FitResult`,
as well as the persistent runtime APIs described below,
plus `close` and
`isopen` methods on models. Struct fields and native symbols are implementation
details. Parameters are ordered by the C++ model contract; no parameter-name
mapping is provided. Native calls share a lock within each compiled model.
Independently compiled model libraries can run concurrently. Multiple runtimes
from the same compiled model serialize their calls.

## Persistent mixed-effects runtime

```julia
runtime = LaplaceModel(model, full_initial; random=random_indices, hdot_workers=1)
try
    θ = full_initial[setdiff(eachindex(full_initial), random_indices)]
    g = similar(θ)
    objective = value_gradient!(g, runtime, θ)
    result = fit(runtime, θ)
    value(runtime, result.parameters)
    u = random_mode(runtime)
    Huu = random_hessian(runtime, result.parameters) # sparse precision
    solution = similar(u)
    random_solve!(solution, runtime, ones(length(u)), result.parameters)
    println(diagnostics(runtime))
finally
    close(runtime)
end
```

For an objective that is quadratic in the random coordinates at every fixed
parameter value, enable the native conditional-Hessian shortcut:

```julia
result = fit(model, full_initial; random=random_indices, quadratic_random=true)
# Or retain a runtime:
runtime = LaplaceModel(model, full_initial; random=random_indices,
                       quadratic_random=true, hdot_workers=1)
try
    result = fit(runtime)
finally
    close(runtime)
end
```

This is an explicit mathematical contract. It applies to Gaussian linear random
effects and the recruitment example's lognormal observation formulation. A
Gaussian prior with Poisson observations or nonlinear dependence on random effects
does not qualify. The default is `false`. Fixed-effect dependence can remain
nonlinear; exact marginal gradients still include its Hdot and mode-sensitivity
terms. Choose Hdot worker counts by measurement; `0` selects native automatic
parallelism and is not guaranteed faster.

The general solver enables `primal_backtracking=true`. After the first rejected
inner Newton step, it can reject later trials with scalar objective evaluations.
Accepted and roundoff-scale candidates still receive native gradient/Hessian
checks. Full Newton steps that succeed immediately do no extra scalar screening.
Disable it on `LaplaceModel` or exact `fit(model; random=...)` for comparison.
`diagnostics` exposes `inner_hessian_evaluations`, `inner_value_evaluations`, and
`inner_rejected_value_trials` to show the saved work.

Runtime creation and explicit retaping reuse the conditional mode already solved
by native discovery when initializing the value cache. That cache evaluation
still checks mode convergence and curvature; `reset!` retains the caller's
original initial guess.

The runtime retains AD tapes, mode warm starts, structured log-determinant state,
and exact Hdot workspaces. Direct contractions reuse operation logs and adjoint
buffers per native worker. Eligible single-worker general-sparse gradients reuse
Quadra's existing reverse trace contraction and one adjoint solve, with bounded
selected-inverse/log storage and exact fallback. `diagnostics(runtime).trace_workspace_bytes` reports
that retained storage; mode-direction outputs, sparse solve scratch, and factors
are retained separately and excluded from this counter. Capacity is released when its
owner is retaped or closed. `value_gradient!` supports allocation-free Julia calls
with Float64 vector buffers; native allocations still occur. `hdot_workers=0`
selects native automatic parallelism; benchmark worker counts for your model.
Close dependent runtimes before their parent model.

`reset!` changes the mode warm start and clears cached results. `retape!(runtime, θ)`
explicitly rerecords tapes after known parameter-dependent control-flow changes.
Automatic probes detect some topology changes but cannot prove arbitrary branches
safe. Prefer smooth, scalar-generic models with stable execution structure.
No approximate gradient truncation is enabled. `hessian(runtime, θ)` uses central
differences of exact marginal gradients, not an analytic marginal Hessian.

See [performance and benchmark scope](PERFORMANCE.md) for measured costs and
remaining work.

## Fitting a Julia objective

```julia
using Quadra
result = Quadra.fit(θ -> (θ[1]-2)^2 + (θ[2]+1)^2, [0.0, 0.0];
                   parameter_names=["a", "b"])
println(summary(result))
```

Julia callables use ForwardDiff for AD and Optim's BFGS optimizer. This path
runs entirely in Julia and does not compile a C++ template. Keep the objective
generic over scalar types so ForwardDiff dual numbers can propagate. A
`fit(model::CompiledModel, initial)` call instead uses Quadra's native joint
AD gradient. To integrate selected random effects, use
`fit(model, full_initial; random=indices)`. That path fits the remaining fixed
coordinates with exact native marginal gradients and native L-BFGS. Its result
reports `derivative_backend == :quadra_exact_laplace`. The default gradient
tolerance is 1e-8. Parameter names and returned estimates refer to fixed
coordinates in their original order. Explicit `derivatives=:finite_difference`
retains the numerical-gradient route for comparison. See the
[recruitment deviations example](examples/population/RECRUITMENT.md).

`result.parameters`, `objective`, `gradient_norm`, `iterations`, `converged`,
and `message` report the fit. `derivative_backend` states which engine was used.
Convergence requires the final gradient infinity norm to be below `tolerance`;
check it before interpreting estimates. `max_iterations=0` can evaluate and
report the starting point without taking steps.

For a negative log-likelihood, `likelihood=true` requests observed-Hessian
covariance and standard errors. Generic losses receive no automatic statistical
SEs. Failed convergence or nonpositive/singular curvature yields `nothing` for
uncertainty and an explanation in `result.uncertainty_message`. SEs are on the
fitted parameter scale; transform them with the delta method as demonstrated in
the [population example](examples/population/README.md).

## Example suite and random effects

The [example suite](examples/README.md) covers normal and linear models,
Poisson and binomial regression, Gaussian random intercepts, latent random walks,
a non-Gaussian mixed model, a Julia-defined population model, and cohort
recruitment deviations. Scripts include
fitting, derivative checks, uncertainty calculations, and comparisons against
independent reference results.

For a full assessment with designed PDF/HTML reports and reusable charts, see
the optional repository-only [PIFSC swordfish example](examples/swordfish/README.md).
It wraps the existing seasonal C++ model and preserves its joint penalized
likelihood; local native JSON input and Python rendering tools are required.

`laplace(model, full_parameters; random=indices)` integrates the selected random
effects using the native engine. Indices are one-based; all other parameters
stay fixed. It returns a marginal objective and conditional modes, with solver
diagnostics. Failed solves throw. See the example guide for normalization and
parameter ordering.

## Current scope

This version exposes joint AD derivatives, persistent exact Laplace marginal
gradients, conditional modes, sparse random-effect precision matrices and solves,
and native L-BFGS mixed-effects fitting. Optional marginal covariance currently
uses a Hessian computed by differences of exact gradients. General reporting,
automatic parameter transforms, and sampling are not yet exposed. C++ models are trusted native
code and run inside the Julia process. macOS has been tested locally. CI is
configured for Julia 1.10/current on Linux, macOS, and Windows; those remote jobs
must pass before declaring the corresponding release platforms supported.

## Maintainer checks and releases

```sh
julia --startup-file=no --threads=2 julia/check_install.jl
```

This verifies git-based installation into a fresh depot, precompilation, native
compilation, and all tests away from the development checkout. It requires Git
and a C++ compiler, uses temporary files, and does not publish anything.
See [release gates and registration](RELEASING.md), the
[changelog](../CHANGELOG.md), and [third-party notices](../THIRD_PARTY_NOTICE.md).

## License

Quadra follows NOAA/FIMS licensing: [GPL-3.0-or-later](../LICENSE) for
copyrightable first-party contributions, with the
[NOAA government-work notice](../NOAA_NOTICE.md). Third-party dependencies retain
their licenses; see [third-party notices](../THIRD_PARTY_NOTICE.md).
