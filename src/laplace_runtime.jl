using SparseArrays

const RUNTIME_FUNCTION_NAMES = (:create,:destroy,:evaluate,:reset,:diagnostics,:backend,
    :structure,:hessian,:solve,:optimize,:mode,:optimizer_message,:retape)
const RuntimeFunctions = NamedTuple{RUNTIME_FUNCTION_NAMES,
    NTuple{length(RUNTIME_FUNCTION_NAMES),Ptr{Cvoid}}}

"""
    LaplaceModel(model, full_initial; random, include_constant=true,
                 max_iterations=100, tolerance=1e-8, hdot_workers=1, quadratic_random=false, primal_backtracking=true)

Persistent native mixed-effects objective. Records and reuses Quadra's primal
and exact marginal-gradient tapes, warm-starts random effects, and dispatches
structured Hessian/logdet/selected-inverse routines. No numerical marginal
gradients or approximate Hdot truncation are enabled. `hdot_workers=0` selects
native automatic parallelism; one worker is usually best for small objectives.

`quadratic_random=true` declares that the entire joint objective is quadratic in
random coordinates for every fixed parameter value. It reuses the conditional
Hessian through the Newton step. This is an explicit model contract, not automatic
detection; a Gaussian prior alone does not satisfy it for a nonlinear likelihood.

`primal_backtracking=true` screens subsequent inner line-search trials after the
first rejection using scalar values. Candidate acceptance and roundoff checks
still use full derivatives; ordinary full Newton steps do no extra scalar work.
Set false to compare with the previous full-Hessian trial strategy.

Fixed inputs use original joint coordinate order with `random` omitted; modes
follow `random` order. Data are captured at creation and must be treated as
immutable. Close the runtime before closing its parent compiled model. Models
must be scalar generic and deterministic; threaded Hdot requires thread-safe
model evaluation. `reset!` replaces the warm-start mode and clears memoization.
"""
mutable struct LaplaceModel
    model::CompiledModel
    fixed_indices::Vector{Int}
    random_indices::Vector{Int}
    initial_fixed::Vector{Float64}
    initial_random::Vector{Float64}
    context::Ptr{Cvoid}
    functions::RuntimeFunctions
    value_buffer::Base.RefValue{Cdouble}
end

function native_status(model, status)
    if status != 0
        message = unsafe_string(ccall(model.error_ptr, Cstring, ()))
        error("Quadra evaluation failed: $message")
    end
    nothing
end

function LaplaceModel(model::CompiledModel, initial::AbstractVector{<:Real};
                      random::AbstractVector{<:Integer}, include_constant::Bool=true,
                      max_iterations::Integer=100, tolerance::Real=1e-8,
                      hdot_workers::Integer=1, quadratic_random::Bool=false, primal_backtracking::Bool=true)
    length(initial) == model.nparameters || throw(DimensionMismatch("initial must contain all joint parameters"))
    p = Vector{Float64}(initial)
    all(isfinite,p) || throw(ArgumentError("initial parameters must be finite"))
    !isempty(random) || throw(ArgumentError("random indices must not be empty"))
    all(i -> 1 <= i <= length(p),random) || throw(ArgumentError("random index out of range"))
    length(unique(random)) == length(random) || throw(ArgumentError("duplicate random indices"))
    indices = [Int(i) for i in random]
    fixed = setdiff(collect(1:length(p)),indices)
    isempty(fixed) && throw(ArgumentError("at least one fixed parameter is required"))
    0 < max_iterations <= typemax(Cint) || throw(ArgumentError("max_iterations must fit a positive Cint"))
    0 <= hdot_workers <= typemax(Cint) || throw(ArgumentError("hdot_workers must fit a nonnegative Cint"))
    tol = Float64(tolerance)
    isfinite(tol) && tol > 0 || throw(ArgumentError("tolerance must be positive and finite"))
    cindices = Cint.(indices .- 1)
    lock(model.gate) do
        isopen(model) || throw(ArgumentError("model is closed"))
        functions = RuntimeFunctions(Tuple(Libdl.dlsym(model.handle,Symbol("quadra_jl_runtime_",name))
                                           for name in RUNTIME_FUNCTION_NAMES))
        context = Ref{Ptr{Cvoid}}(C_NULL)
        GC.@preserve model begin
            status = ccall(functions.create,Cint,
                (Ptr{Cdouble},Cint,Ptr{Cdouble},Cint,Ptr{Cint},Cint,Cint,Cint,Cdouble,Cint,Cint,Cint,Ref{Ptr{Cvoid}}),
                p,length(p),model.data,length(model.data),cindices,length(indices),include_constant,
                max_iterations,tol,hdot_workers,quadratic_random,primal_backtracking,context)
            native_status(model,status)
        end
        try
            runtime = LaplaceModel(model,fixed,indices,p[fixed],p[indices],context[],functions,Ref(0.0))
            finalizer(finalize_laplace,runtime)
            model.dependents += 1
            return runtime
        catch
            ccall(functions.destroy,Cvoid,(Ptr{Cvoid},),context[])
            rethrow()
        end
    end
end

Base.isopen(runtime::LaplaceModel) = runtime.context != C_NULL
function Base.close(runtime::LaplaceModel)
    lock(runtime.model.gate) do
        if isopen(runtime)
            GC.@preserve runtime ccall(runtime.functions.destroy,Cvoid,(Ptr{Cvoid},),runtime.context)
            runtime.context = C_NULL
            runtime.model.dependents -= 1
        end
    end
    nothing
end
function finalize_laplace(runtime::LaplaceModel)
    if trylock(runtime.model.gate)
        try
            close(runtime)
        finally
            unlock(runtime.model.gate)
        end
    else
        finalizer(finalize_laplace,runtime)
    end
    nothing
end

function fixed_parameters(runtime, p)
    length(p) == length(runtime.fixed_indices) || throw(DimensionMismatch("incorrect fixed parameter count"))
    parameters = p isa Vector{Float64} ? p : Vector{Float64}(p)
    all(isfinite,parameters) || throw(ArgumentError("parameters must be finite"))
    return parameters
end
function runtime_evaluate!(runtime, parameters, order, g, mode)
    isopen(runtime) || throw(ArgumentError("LaplaceModel is closed"))
    GC.@preserve runtime begin
        status = ccall(runtime.functions.evaluate,Cint,
            (Ptr{Cvoid},Ptr{Cdouble},Cint,Cint,Ref{Cdouble},Ptr{Cdouble},Ptr{Cdouble}),
            runtime.context,parameters,length(parameters),order,runtime.value_buffer,g,mode)
        native_status(runtime.model,status)
    end
    return runtime.value_buffer[]
end

"""Write an exact native marginal gradient into `g` and return the objective value."""
function value_gradient!(g::Vector{Float64}, runtime::LaplaceModel, p::AbstractVector{<:Real})
    parameters = fixed_parameters(runtime,p)
    length(g) == length(parameters) || throw(DimensionMismatch("gradient buffer size mismatch"))
    g === parameters && throw(ArgumentError("gradient output must not alias parameters"))
    lock(runtime.model.gate) do
        runtime_evaluate!(runtime,parameters,1,g,C_NULL)
    end
end
"""Write the exact marginal gradient into an existing Float64 vector."""
function gradient!(g::Vector{Float64}, runtime::LaplaceModel, p::AbstractVector{<:Real})
    value_gradient!(g,runtime,p)
    return g
end
function value(runtime::LaplaceModel,p::AbstractVector{<:Real})
    parameters = fixed_parameters(runtime,p)
    lock(runtime.model.gate) do
        runtime_evaluate!(runtime,parameters,0,C_NULL,C_NULL)
    end
end
function gradient(runtime::LaplaceModel,p::AbstractVector{<:Real})
    g = Vector{Float64}(undef,length(runtime.fixed_indices))
    gradient!(g,runtime,p)
end
function evaluate(runtime::LaplaceModel,p::AbstractVector{<:Real};order::Integer=1)
    order in 0:2 || throw(ArgumentError("order must be 0, 1, or 2"))
    parameters = fixed_parameters(runtime,p)
    H = order == 2 ? hessian(runtime,p) : nothing
    g = order >= 1 ? Vector{Float64}(undef,length(parameters)) : nothing
    mode = Vector{Float64}(undef,length(runtime.random_indices))
    objective = lock(runtime.model.gate) do
        runtime_evaluate!(runtime,parameters,min(order,1),g === nothing ? C_NULL : g,mode)
    end
    return (value=objective,gradient=g,hessian=H,random_mode=mode)
end

"""Return a copy of the current warm-start mode (initial guess immediately after reset!)."""
function random_mode(runtime::LaplaceModel)
    mode = Vector{Float64}(undef,length(runtime.random_indices))
    lock(runtime.model.gate) do
        isopen(runtime) || throw(ArgumentError("LaplaceModel is closed"))
        GC.@preserve runtime native_status(runtime.model,
            ccall(runtime.functions.mode,Cint,(Ptr{Cvoid},Ptr{Cdouble}),runtime.context,mode))
    end
    return mode
end
"""Replace the random-effect warm start and invalidate cached values/gradients; retain tapes."""
function reset!(runtime::LaplaceModel; random_initial=runtime.initial_random)
    length(random_initial) == length(runtime.random_indices) || throw(DimensionMismatch("incorrect random parameter count"))
    mode = Vector{Float64}(random_initial)
    all(isfinite,mode) || throw(ArgumentError("random parameters must be finite"))
    lock(runtime.model.gate) do
        isopen(runtime) || throw(ArgumentError("LaplaceModel is closed"))
        GC.@preserve runtime native_status(runtime.model,
            ccall(runtime.functions.reset,Cint,(Ptr{Cvoid},Ptr{Cdouble},Cint),runtime.context,mode,length(mode)))
    end
    return runtime
end

"""Native work counters, retained trace_workspace_bytes, backend selection, last phase timings, and cumulative
phase costs in milliseconds. Cumulative timings exclude evaluator construction;
gradient subphases are included in gradient_ms. Factorization counts refer to the
exact-gradient factor only. Inner counters count Hessian sweeps, scalar trial
screens, and scalar rejections for tracked marginal evaluations (including the
runtime constructor objective, excluding evaluator discovery). reset! retains
lifetime counters and timings. trace_workspace_bytes is current retained direct
contraction scratch/input/trace-term capacity summed across native workers; it
excludes graphs, factors, and other native allocations. Retaping or closing the
runtime releases its old scratch buffers.
"""
function diagnostics(runtime::LaplaceModel)
    counts = zeros(Int64,19)
    times = zeros(14)
    lock(runtime.model.gate) do
        isopen(runtime) || throw(ArgumentError("LaplaceModel is closed"))
        GC.@preserve runtime begin
            native_status(runtime.model,ccall(runtime.functions.diagnostics,Cint,
                (Ptr{Cvoid},Ptr{Int64},Ptr{Cdouble}),runtime.context,counts,times))
            backend = Symbol(unsafe_string(ccall(runtime.functions.backend,Cstring,(Ptr{Cvoid},),runtime.context)))
            structure = Symbol(unsafe_string(ccall(runtime.functions.structure,Cstring,(Ptr{Cvoid},),runtime.context)))
            return (value_evaluations=counts[1],gradient_evaluations=counts[2],cache_hits=counts[3],
                objective_tape_rebuilds=counts[4],hdot_tape_rebuilds=counts[5],hdot_workers=counts[6],
                nrandom=counts[7],nfixed=counts[8],hessian_nnz=counts[9],bandwidth=counts[10],
                newton_iterations=counts[11],runtime_rebuilds=counts[12],
                gradient_symbolic_analyses=counts[13],gradient_numeric_factorizations=counts[14],mixed_evaluations=counts[15],
                inner_hessian_evaluations=counts[16],inner_value_evaluations=counts[17],
                inner_rejected_value_trials=counts[18],trace_workspace_bytes=counts[19],backend,structure,
                timings=(mode_ms=times[1],logdet_ms=times[2],factorization_ms=times[3],
                    sensitivity_ms=times[4],hdot_ms=times[5],trace_ms=times[6],gradient_ms=times[7]),
                random_gradient_norm=times[8],
                cumulative_timings=(objective_ms=times[9],gradient_ms=times[10],
                    factorization_ms=times[11],sensitivity_ms=times[12],
                    hdot_ms=times[13],trace_ms=times[14]))
        end
    end
end

"""Return the sparse conditional random-effect precision H_uu in random-index order."""
function random_hessian(runtime::LaplaceModel,p::AbstractVector{<:Real})
    lock(runtime.model.gate) do
        value(runtime,p)
        d = diagnostics(runtime)
        outer = Vector{Cint}(undef,d.nrandom+1)
        inner = Vector{Cint}(undef,d.hessian_nnz)
        values = Vector{Float64}(undef,d.hessian_nnz)
        GC.@preserve runtime native_status(runtime.model,
            ccall(runtime.functions.hessian,Cint,(Ptr{Cvoid},Cint,Ptr{Cint},Ptr{Cint},Ptr{Cdouble}),
                runtime.context,d.hessian_nnz,outer,inner,values))
        return SparseMatrixCSC(Int(d.nrandom),Int(d.nrandom),Int.(outer).+1,Int.(inner).+1,values)
    end
end
"""Solve H_uu * x = rhs into `out`, reusing a native factorization at the current point."""
function random_solve!(out::Vector{Float64},runtime::LaplaceModel,rhs::AbstractVector{<:Real},p::AbstractVector{<:Real})
    length(out) == length(rhs) == length(runtime.random_indices) || throw(DimensionMismatch("random solve dimension mismatch"))
    b = rhs isa Vector{Float64} ? rhs : Vector{Float64}(rhs)
    all(isfinite,b) || throw(ArgumentError("rhs must be finite"))
    lock(runtime.model.gate) do
        value(runtime,p)
        GC.@preserve runtime native_status(runtime.model,
            ccall(runtime.functions.solve,Cint,(Ptr{Cvoid},Ptr{Cdouble},Cint,Ptr{Cdouble}),
                runtime.context,b,length(b),out))
    end
    return out
end

"""Numerical fixed-effect marginal Hessian, differencing exact native gradients.
This is optional uncertainty work, not an analytic marginal Hessian. No dense
random-effect inverse is formed. The original evaluation point is restored.
"""
function hessian(runtime::LaplaceModel,p::AbstractVector{<:Real};relative_step::Real=cbrt(eps(Float64)))
    parameters = copy(fixed_parameters(runtime,p))
    step = Float64(relative_step)
    isfinite(step) && step > 0 || throw(ArgumentError("relative_step must be positive and finite"))
    n = length(parameters)
    H = Matrix{Float64}(undef,n,n)
    plus, minus = copy(parameters),copy(parameters)
    gp, gm = zeros(n),zeros(n)
    lock(runtime.model.gate) do
        try
            for j in 1:n
                delta = step*max(1.0,abs(parameters[j]))
                plus[j] = parameters[j]+delta
                minus[j] = parameters[j]-delta
                gradient!(gp,runtime,plus)
                gradient!(gm,runtime,minus)
                H[:,j] = (gp-gm)/(2delta)
                plus[j] = minus[j] = parameters[j]
            end
        finally
            value_gradient!(gp,runtime,parameters)
        end
    end
    return (H+H')/2
end

"""Explicitly re-record all native tapes at a fixed-effect point. Use for known
parameter-dependent control-flow regime changes; reset! alone retains tapes.
"""
function retape!(runtime::LaplaceModel,p::AbstractVector{<:Real})
    parameters=fixed_parameters(runtime,p)
    lock(runtime.model.gate) do
        isopen(runtime) || throw(ArgumentError("LaplaceModel is closed"))
        GC.@preserve runtime native_status(runtime.model,
            ccall(runtime.functions.retape,Cint,(Ptr{Cvoid},Ptr{Cdouble},Cint),
                runtime.context,parameters,length(parameters)))
    end
    return runtime
end
