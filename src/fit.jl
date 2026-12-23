import ForwardDiff
import Optim
using LinearAlgebra
using Printf

"""A fitted objective with convergence diagnostics and optional likelihood uncertainty."""
struct FitResult
    parameters::Vector{Float64}
    objective::Float64
    gradient_norm::Float64
    iterations::Int
    converged::Bool
    message::String
    derivative_backend::Symbol
    optimizer::Symbol
    parameter_names::Vector{String}
    covariance::Union{Nothing,Matrix{Float64}}
    standard_errors::Union{Nothing,Vector{Float64}}
    uncertainty_message::String
end

function fit_impl(objective, gradient!, objective_hessian, initial;
                  parameter_names=nothing, max_iterations::Integer=1000,
                  tolerance::Real=1e-8, likelihood::Bool=false,
                  derivative_backend::Symbol)
    p = Vector{Float64}(initial)
    isempty(p) && throw(ArgumentError("initial parameters must not be empty"))
    all(isfinite, p) || throw(ArgumentError("initial parameters must be finite"))
    tol = Float64(tolerance)
    isfinite(tol) && tol > 0 || throw(ArgumentError("tolerance must be positive and finite"))
    0 <= max_iterations <= typemax(Int) || throw(ArgumentError("max_iterations must be nonnegative and fit Int"))
    names = parameter_names === nothing ? ["θ$i" for i in eachindex(p)] : String.(parameter_names)
    length(names) == length(p) || throw(DimensionMismatch("parameter_names must match initial parameters"))
    length(unique(names)) == length(names) || throw(ArgumentError("parameter_names must be unique"))
    initial_value = objective(p)
    initial_value isa Real && isfinite(initial_value) || throw(ArgumentError("initial objective must be a finite real scalar"))
    g = similar(p)
    gradient!(g, p)
    all(isfinite, g) || throw(ArgumentError("initial gradient must be finite"))

    options = Optim.Options(iterations=Int(max_iterations), g_tol=tol, show_trace=false)
    # Marginal objectives may have widely different coordinate scales. Avoid
    # a raw unit-inverse-Hessian first step into extreme variance parameters.
    optimizer = derivative_backend == :laplace_finite_difference ?
                Optim.BFGS(initial_stepnorm=0.1) : Optim.BFGS()
    optimum = Optim.optimize(objective, gradient!, p, optimizer, options)
    parameters = Vector{Float64}(Optim.minimizer(optimum))
    objective_value = Float64(Optim.minimum(optimum))
    gradient!(g, parameters)
    gradient_norm = norm(g, Inf)
    converged = isfinite(objective_value) && isfinite(gradient_norm) && gradient_norm <= tol
    message = converged ? "gradient tolerance satisfied" :
              Optim.iterations(optimum) >= max_iterations ? "iteration limit reached" :
              "optimizer stopped before satisfying gradient tolerance"

    covariance = nothing
    standard_errors = nothing
    uncertainty_message = "Not requested; set likelihood=true only for a negative log-likelihood."
    if likelihood
        uncertainty_message = "Unavailable because the fit did not converge."
        if converged
            H = Matrix{Float64}(objective_hessian(parameters))
            uncertainty_message = "Unavailable: Hessian is nonfinite, not positive definite, or numerically singular."
            if all(isfinite, H)
                curvature = eigvals(Symmetric(H))
                # Reject numerical rank deficiency rather than invent finite SEs.
                threshold = maximum(curvature) * eps(Float64) * length(p) * 10
                if minimum(curvature) > max(0.0, threshold)
                    covariance = Matrix(inv(cholesky(Symmetric(H))))
                    standard_errors = sqrt.(diag(covariance))
                    uncertainty_message = "Observed likelihood curvature; SEs are on the fitted parameter scale."
                end
            end
        end
    end
    return FitResult(parameters, objective_value, gradient_norm, Optim.iterations(optimum),
                     converged, message, derivative_backend, :bfgs, names, covariance,
                     standard_errors, uncertainty_message)
end

"""
    fit(objective, initial; parameter_names=nothing, max_iterations=1000,
        tolerance=1e-8, likelihood=false)
    fit(model::CompiledModel, initial; random=nothing, kwargs...)

Minimize a scalar objective with Optim's BFGS optimizer. Julia callables use
ForwardDiff gradients and (if requested) Hessians. They must support generic real
scalars, including ForwardDiff dual numbers. A `CompiledModel` uses Quadra's native
joint AD derivatives instead. With `random=indices`, its initial vector contains
all joint parameters, the indicated one-based coordinates are integrated by native
Laplace evaluation, and only the remaining coordinates are fitted. Result parameters
and `parameter_names` use the fixed coordinates in their original order. The
mixed-effects default uses persistent exact marginal AD gradients and native
L-BFGS (`:quadra_exact_laplace`). Optional uncertainty uses central differences
of those exact gradients. `derivatives=:finite_difference` explicitly selects
the older numerical marginal-gradient route. Native mode-solve failures propagate. `quadratic_random=true` exposes the native
conditional-Hessian shortcut for joint objectives quadratic in all random
coordinates at every fixed point; it is supported only by the exact random path.

Returns `FitResult`. Convergence requires the final gradient infinity norm to be
at most `tolerance`; check `result.converged` before using estimates. Positive or
bounded parameters should be transformed inside the objective.

Set `likelihood=true` only when minimizing a negative log-likelihood. This requests
inverse-observed-Hessian covariance and standard errors after convergence. Singular
or nonpositive curvature yields `nothing` for uncertainty with an explanation in
`uncertainty_message`. Generic losses do not receive automatic statistical SEs.
`println(summary(result))` prints estimates and diagnostics.
"""
function fit(objective, initial::AbstractVector{<:Real}; kwargs...)
    gradient! = (g, p) -> ForwardDiff.gradient!(g, objective, p)
    return fit_impl(objective, gradient!, p -> ForwardDiff.hessian(objective, p),
                    initial; derivative_backend=:forwarddiff, kwargs...)
end

function marginal_gradient!(g, objective, p)
    for i in eachindex(p)
        step = cbrt(eps(Float64)) * max(1.0, abs(p[i]))
        plus, minus = copy(p), copy(p)
        plus[i] += step
        minus[i] -= step
        g[i] = (objective(plus)-objective(minus))/(2step)
    end
    return g
end

function marginal_hessian(objective, p)
    n = length(p)
    H = zeros(n, n)
    f0 = objective(p)
    steps = eps(Float64)^(1/4) .* max.(1.0, abs.(p))
    for i in 1:n
        hi = steps[i]
        plus, minus = copy(p), copy(p)
        plus[i] += hi
        minus[i] -= hi
        H[i,i] = (objective(plus)-2 * f0+objective(minus))/hi^2
        for j in 1:i-1
            hj = steps[j]
            pp, pm, mp, mm = copy(p), copy(p), copy(p), copy(p)
            pp[i] += hi; pp[j] += hj
            pm[i] += hi; pm[j] -= hj
            mp[i] -= hi; mp[j] += hj
            mm[i] -= hi; mm[j] -= hj
            H[i,j] = H[j,i] = (objective(pp)-objective(pm)-objective(mp)+objective(mm))/(4hi*hj)
        end
    end
    return H
end

function fit(model::CompiledModel, initial::AbstractVector{<:Real};
             random::Union{Nothing,AbstractVector{<:Integer}}=nothing,
             tolerance::Real=1e-8, inner_tolerance::Real=1e-8,
             inner_max_iterations::Integer=100, hdot_workers::Integer=1,
             quadratic_random::Bool=false, primal_backtracking::Bool=true,
             derivatives::Symbol=:exact, kwargs...)
    if random === nothing
        quadratic_random && throw(ArgumentError("quadratic_random requires random effects"))
        derivatives == :exact || throw(ArgumentError("joint fitting uses exact native derivatives"))
        gradient! = (g, p) -> copyto!(g, gradient(model, p))
        return fit_impl(p -> value(model, p), gradient!, p -> hessian(model, p),
                        initial; derivative_backend=:quadra_cpp, tolerance, kwargs...)
    end
    derivatives in (:exact,:finite_difference) || throw(ArgumentError("derivatives must be :exact or :finite_difference"))
    if derivatives == :exact
        runtime = LaplaceModel(model,initial; random,tolerance=inner_tolerance,
                               max_iterations=inner_max_iterations,hdot_workers,quadratic_random,primal_backtracking)
        try
            return fit(runtime,runtime.initial_fixed; tolerance,kwargs...)
        finally
            close(runtime)
        end
    end
    quadratic_random && throw(ArgumentError("quadratic_random requires derivatives=:exact"))
    # Explicit reference/fallback path. Never selected automatically.
    length(initial) == model.nparameters || throw(DimensionMismatch("initial must contain all joint parameters"))
    !isempty(random) || throw(ArgumentError("random indices must not be empty"))
    all(i -> 1 <= i <= length(initial), random) || throw(ArgumentError("random index out of range"))
    length(unique(random)) == length(random) || throw(ArgumentError("duplicate random indices"))
    random_indices = [Int(i) for i in random]
    fixed_indices = setdiff(collect(1:length(initial)), random_indices)
    isempty(fixed_indices) && throw(ArgumentError("at least one fixed parameter is required for fitting"))
    full_initial = Vector{Float64}(initial)
    all(isfinite, full_initial) || throw(ArgumentError("initial parameters must be finite"))
    objective = fixed -> begin
        full = copy(full_initial)
        full[fixed_indices] = fixed
        laplace(model, full; random=random_indices,tolerance=inner_tolerance,
                max_iterations=inner_max_iterations).value
    end
    gradient! = (g, p) -> marginal_gradient!(g, objective, p)
    return fit_impl(objective, gradient!, p -> marginal_hessian(objective, p),
                    full_initial[fixed_indices]; derivative_backend=:laplace_finite_difference,
                    tolerance, kwargs...)
end

"""
    fit(runtime::LaplaceModel, initial=runtime.initial_fixed; memory=7,
        max_iterations=1000, tolerance=1e-8, likelihood=false,
        maximum_direction_norm=1.0, parameter_names=nothing)

Run Quadra's native exact-gradient L-BFGS optimizer in a single FFI call. Reuses
mode, tapes, and the structured runtime; line searches evaluate values only and
accepted gradients reuse those objectives. Optional fixed-effect covariance is
computed afterward by numerical differentiation of exact marginal gradients.
The caller retains the runtime and may inspect its modes and diagnostics.
"""
function fit(runtime::LaplaceModel,initial::AbstractVector{<:Real}=runtime.initial_fixed;
             parameter_names=nothing,max_iterations::Integer=1000,tolerance::Real=1e-8,
             likelihood::Bool=false,memory::Integer=7,maximum_direction_norm::Real=1.0)
    p = fixed_parameters(runtime,initial)
    tol = Float64(tolerance)
    isfinite(tol) && tol > 0 || throw(ArgumentError("tolerance must be positive and finite"))
    0 <= max_iterations <= typemax(Cint) || throw(ArgumentError("max_iterations must fit a nonnegative Cint"))
    0 < memory <= typemax(Cint) || throw(ArgumentError("memory must fit a positive Cint"))
    direction_norm = Float64(maximum_direction_norm)
    isfinite(direction_norm) && direction_norm > 0 || throw(ArgumentError("maximum_direction_norm must be positive and finite"))
    names = parameter_names === nothing ? ["θ$i" for i in eachindex(p)] : [string(name) for name in parameter_names]
    length(names) == length(p) || throw(DimensionMismatch("parameter_names must match fixed parameters"))
    length(unique(names)) == length(names) || throw(ArgumentError("parameter_names must be unique"))
    parameters,g = similar(p),similar(p)
    objective = Ref(0.0)
    iterations,converged_flag = Ref{Cint}(0),Ref{Cint}(0)
    lock(runtime.model.gate) do
        isopen(runtime) || throw(ArgumentError("LaplaceModel is closed"))
        GC.@preserve runtime native_status(runtime.model,
            ccall(runtime.functions.optimize,Cint,
                (Ptr{Cvoid},Ptr{Cdouble},Cint,Cint,Cint,Cdouble,Cdouble,Ptr{Cdouble},Ptr{Cdouble},Ref{Cdouble},Ref{Cint},Ref{Cint}),
                runtime.context,p,length(p),max_iterations,memory,tol,direction_norm,
                parameters,g,objective,iterations,converged_flag))
        gradient_norm = norm(g,Inf)
        converged = isfinite(gradient_norm) && gradient_norm <= tol
        message = converged ? "gradient tolerance satisfied" :
            unsafe_string(ccall(runtime.functions.optimizer_message,Cstring,(Ptr{Cvoid},),runtime.context))
        covariance = nothing
        standard_errors = nothing
        uncertainty_message = "Not requested; set likelihood=true only for a negative log-likelihood."
        if likelihood
            uncertainty_message = "Unavailable because the fit did not converge."
            if converged
                H = hessian(runtime,parameters)
                uncertainty_message = "Unavailable: marginal Hessian is not positive definite or is numerically singular."
                if all(isfinite,H)
                    curvature = eigvals(Symmetric(H))
                    threshold = maximum(curvature)*eps(Float64)*length(p)*10
                    if minimum(curvature) > max(0.0,threshold)
                        covariance = Matrix(inv(cholesky(Symmetric(H))))
                        standard_errors = sqrt.(diag(covariance))
                        uncertainty_message = "Numerical Hessian of exact marginal gradients; SEs on fitted parameter scale."
                    end
                end
            end
        end
        return FitResult(parameters,objective[],gradient_norm,Int(iterations[]),converged,
                         message,:quadra_exact_laplace,:native_lbfgs,names,covariance,
                         standard_errors,uncertainty_message)
    end
end

function Base.summary(io::IO, result::FitResult)
    println(io, "Quadra fit (", result.optimizer, "; derivatives: ", result.derivative_backend, ")")
    println(io, "Converged: ", result.converged, " — ", result.message)
    @printf(io, "Objective: %.8g | gradient norm: %.3g | iterations: %d\n",
            result.objective, result.gradient_norm, result.iterations)
    width = max(12, maximum(textwidth, result.parameter_names)) + 2
    println(io, rpad("Parameter", width), lpad("Estimate", 14), lpad("Std. error", 14))
    for i in eachindex(result.parameters)
        print(io, rpad(result.parameter_names[i], width))
        @printf(io, "%14.6g", result.parameters[i])
        if result.standard_errors === nothing
            print(io, lpad("—", 14))
        else
            @printf(io, "%14.6g", result.standard_errors[i])
        end
        println(io)
    end
    print(io, result.uncertainty_message)
end

Base.summary(result::FitResult) = sprint(summary, result)
Base.show(io::IO, ::MIME"text/plain", result::FitResult) = summary(io, result)
