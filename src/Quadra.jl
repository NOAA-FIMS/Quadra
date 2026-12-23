module Quadra

using Libdl
using SHA

export CompiledModel, compile_model, value, gradient, hessian, evaluate, laplace, fit, FitResult
export LaplaceModel, value_gradient!, gradient!, random_mode, random_hessian, random_solve!, diagnostics, reset!, retape!

const ROOT = normpath(joinpath(@__DIR__, ".."))

include("compilation.jl")

"""A compiled C++ objective. Release its library with `close(model)` when finished."""
mutable struct CompiledModel
    path::String
    nparameters::Int
    data::Vector{Float64}
    handle::Ptr{Cvoid}
    evaluate_ptr::Ptr{Cvoid}
    error_ptr::Ptr{Cvoid}
    laplace_ptr::Ptr{Cvoid}
    gate::ReentrantLock
    dependents::Int
end

"""
    compile_model(header; nparameters, cxx=get(ENV, "CXX", "c++"), flags=String[], data=Float64[], cache_dir=nothing)

Compile a C++ header defining `QuadraJuliaModel` with
`template<class T> T evaluate(const std::vector<T>&)`. The header must support
both `double` and `quadra::AD`. An optional `data` vector is copied into the
handle and passed to a constructor taking `const std::vector<double>&` on each
evaluation. Without that constructor, the model must be default-constructible
and `data` must be empty. Returns a loaded `CompiledModel`.
Builds use a unique temporary directory; compiler failures include diagnostics.
Set `cache_dir` to a writable directory to reuse native builds. Cache keys include
preprocessed transitive headers, compiler identity, and flags; data and parameter
counts do not require recompilation. Cached binaries are copied to private paths
before loading, so every model retains isolated native state.
`cxx` is a single executable path; supply additional arguments through `flags`.
"""
function compile_model(header::AbstractString; nparameters::Integer,
                       cxx::AbstractString=get(ENV, "CXX", "c++"),
                       flags::AbstractVector{<:AbstractString}=String[],
                       data::AbstractVector{<:Real}=Float64[],
                       cache_dir::Union{Nothing,AbstractString}=nothing)
    0 < nparameters <= typemax(Cint) || throw(ArgumentError("nparameters must fit a positive Cint"))
    length(data) <= typemax(Cint) || throw(ArgumentError("data vector is too large"))
    model_data = Vector{Float64}(data)
    all(isfinite, model_data) || throw(ArgumentError("data must be finite"))
    source = abspath(header)
    isfile(source) || throw(ArgumentError("model header does not exist: $source"))
    build = mktempdir(prefix="quadra-jl-")
    handle = C_NULL
    try
        library = build_library(source, cxx, flags, build, cache_dir)
        handle = Libdl.dlopen(library, Libdl.RTLD_NOW | Libdl.RTLD_LOCAL)
        abi_version = ccall(Libdl.dlsym(handle, :quadra_jl_abi_version), Cint, ())
        abi_version == 7 || error("Unsupported Quadra native ABI version: $abi_version")
        model = CompiledModel(library, Int(nparameters), model_data, handle,
                              Libdl.dlsym(handle, :quadra_jl_evaluate),
                              Libdl.dlsym(handle, :quadra_jl_error),
                              Libdl.dlsym(handle, :quadra_jl_laplace),
                              ReentrantLock(), 0)
        finalizer(finalize_compiled, model)
        return model
    catch
        handle == C_NULL || Libdl.dlclose(handle)
        remove_build_directory(build)
        rethrow()
    end
end

Base.isopen(model::CompiledModel) = model.handle != C_NULL
function Base.close(model::CompiledModel)
    lock(model.gate) do
        if isopen(model)
            model.dependents == 0 || throw(ArgumentError("close dependent LaplaceModel objects before closing this model"))
            Libdl.dlclose(model.handle)
            model.handle = C_NULL
            model.evaluate_ptr = C_NULL
            model.error_ptr = C_NULL
            model.laplace_ptr = C_NULL
            remove_build_directory(dirname(model.path))
        end
    end
    nothing
end

# Finalizers must not block on another task's model lock. Retry on a later GC.
function finalize_compiled(model::CompiledModel)
    if trylock(model.gate)
        try
            if model.dependents == 0
                close(model)
            else
                finalizer(finalize_compiled, model)
            end
        finally
            unlock(model.gate)
        end
    else
        finalizer(finalize_compiled, model)
    end
    nothing
end

"""
    evaluate(model, parameters; order=2)

Return `(value, gradient, hessian)` using Quadra's native automatic differentiation.
Unrequested derivatives are `nothing`. Parameters must be finite and match the
model dimension. Native exceptions become Julia errors. Calls on one compiled model are serialized.
"""
function evaluate(model::CompiledModel, parameters::AbstractVector{<:Real}; order::Integer=2)
    order in 0:2 || throw(ArgumentError("order must be 0, 1, or 2"))
    length(parameters) == model.nparameters || throw(DimensionMismatch("expected $(model.nparameters) parameters"))
    p = Vector{Float64}(parameters)
    all(isfinite, p) || throw(ArgumentError("parameters must be finite"))
    n = length(p)
    v = Ref{Cdouble}(0)
    g = order >= 1 ? Vector{Float64}(undef, n) : Float64[]
    h = order == 2 ? Matrix{Float64}(undef, n, n) : Matrix{Float64}(undef, 0, 0)
    lock(model.gate) do
        isopen(model) || throw(ArgumentError("model is closed"))
        GC.@preserve model begin
            status = ccall(model.evaluate_ptr, Cint,
                       (Ptr{Cdouble}, Cint, Cint, Ptr{Cdouble}, Cint, Ref{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}),
                       p, n, order, model.data, length(model.data), v, g, h)
            if status != 0
                message = unsafe_string(ccall(model.error_ptr, Cstring, ()))
                error("Quadra evaluation failed: $message")
            end
        end
    end
    return (value=v[], gradient=order >= 1 ? g : nothing, hessian=order == 2 ? h : nothing)
end

"""Evaluate the native objective without building derivatives."""
value(model::CompiledModel, p::AbstractVector{<:Real}) = evaluate(model, p; order=0).value
"""Return the objective's native AD gradient."""
gradient(model::CompiledModel, p::AbstractVector{<:Real}) = evaluate(model, p; order=1).gradient
"""Return the objective's native AD Hessian."""
hessian(model::CompiledModel, p::AbstractVector{<:Real}) = evaluate(model, p; order=2).hessian


"""
    laplace(model, parameters; random, include_constant=true,
            max_iterations=100, tolerance=1e-8)

Integrate random effects with the native Laplace engine. `parameters` is the full
joint parameter vector; `random` contains unique one-based indices. Other entries
are held fixed. Random entries supply the initial mode guess. Returns the marginal
objective, conditional mode (in `random` order), joint objective, random Hessian
log determinant, random gradient norm, and iteration count. Failed mode solves or
nonpositive Hessians throw. No marginal derivatives are returned: `gradient` and
`hessian` continue to differentiate the joint objective.

Includes `-length(random)/2 * log(2π)` by default. Models should include density
normalization constants for absolute marginal likelihood comparisons.
"""
function laplace(model::CompiledModel, parameters::AbstractVector{<:Real};
                 random::AbstractVector{<:Integer}, include_constant::Bool=true,
                 max_iterations::Integer=100, tolerance::Real=1e-8)
    length(parameters) == model.nparameters || throw(DimensionMismatch("incorrect parameter count"))
    p = Vector{Float64}(parameters)
    all(isfinite, p) || throw(ArgumentError("parameters must be finite"))
    !isempty(random) || throw(ArgumentError("random indices must not be empty"))
    all(i -> 1 <= i <= length(p), random) || throw(ArgumentError("random index out of range"))
    length(unique(random)) == length(random) || throw(ArgumentError("duplicate random indices"))
    0 < max_iterations <= typemax(Cint) || throw(ArgumentError("max_iterations must fit a positive Cint"))
    tol = Float64(tolerance)
    isfinite(tol) && tol > 0 || throw(ArgumentError("tolerance must be positive and finite"))
    indices = [Cint(i-1) for i in random]
    metrics = zeros(4)
    mode = zeros(length(random))
    iterations = Ref{Cint}(0)
    lock(model.gate) do
        isopen(model) || throw(ArgumentError("model is closed"))
        GC.@preserve model begin
            status = ccall(model.laplace_ptr, Cint,
                       (Ptr{Cdouble}, Cint, Ptr{Cdouble}, Cint, Ptr{Cint}, Cint,
                        Cint, Cint, Cdouble, Ptr{Cdouble}, Ptr{Cdouble}, Ref{Cint}),
                       p, length(p), model.data, length(model.data), indices, length(indices),
                       include_constant, max_iterations, tol, metrics, mode, iterations)
            if status != 0
                message = unsafe_string(ccall(model.error_ptr, Cstring, ()))
                error("Quadra evaluation failed: $message")
            end
        end
    end
    return (value=metrics[1], random_mode=mode, joint_value=metrics[2],
            logdet=metrics[3], gradient_norm=metrics[4], iterations=Int(iterations[]))
end

include("laplace_runtime.jl")
include("fit.jl")

end
