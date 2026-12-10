# Quadra.jl

A Julia package wrapping Quadra's C++ automatic differentiation engine. This
initial interface evaluates user-defined C++ objectives and returns objective
values, gradients, and dense Hessians. It also exposes native Laplace evaluation
and conditional random-effect modes. Model formulas remain in C++; Julia
controls compilation, data inputs, parameter inputs, and numerical outputs.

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
when no data is supplied. Each evaluation constructs a fresh model and tape.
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
Calls and library closing are serialized to protect the native AD tape.

`compile_model` accepts `cxx` (one executable path, also configurable via `CXX`)
and a vector of additional compiler `flags`. Each build has a unique temporary
library path so recompilation does not overwrite a loaded library. `close` is
idempotent, unloads the library, and removes its temporary build directory;
Julia's process-exit cleanup retries files that an OS keeps locked. A finalizer
also releases the library, but deterministic cleanup should use `try/finally`.
Using a closed model throws an error. Missing compilers and compiler failures
produce actionable errors, including native compiler diagnostics.

Native compilation is uncached by default. For repeated builds, opt in with a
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
`evaluate`, `value`, `gradient`, `hessian`, and `laplace`, plus `close` and
`isopen` methods on models. Struct fields and native symbols are implementation
details. Parameters are ordered by the C++ model contract; no parameter-name
mapping is provided. All native calls are serialized, including calls on
separate models, because the underlying tape is global.

## Example suite and random effects

The [seven-example suite](examples/README.md) covers normal and linear models,
Poisson and binomial regression, Gaussian random intercepts, latent random walks,
and a non-Gaussian mixed model. Scripts include fitting, derivative checks,
uncertainty calculations, and comparisons against independent reference results.

`laplace(model, full_parameters; random=indices)` integrates the selected random
effects using the native engine. Indices are one-based; all other parameters
stay fixed. It returns a marginal objective and conditional modes, with solver
diagnostics. Failed solves throw. See the example guide for normalization and
parameter ordering.

## Current scope

This version exposes joint AD derivatives and native Laplace values/modes.
Marginal AD derivatives, a package fitting API, general reporting, parameter
transforms, and sampling are not yet exposed. The example optimizer and delta
method calculations live in example support code. C++ models are trusted native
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
