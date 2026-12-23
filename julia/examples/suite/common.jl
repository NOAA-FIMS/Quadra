module QuadraExampleTools
using Quadra
using LinearAlgebra
using Test
include(joinpath(@__DIR__, "..", "cache.jl"))
using .QuadraExampleCache

export with_model, check_derivatives, fit_model, fit_objective, finite_gradient,
       finite_hessian, uncertainty, gaussian_nll, announce

function with_model(f, name; nparameters, data)
    model = compile_model(joinpath(@__DIR__, name * ".hpp"); nparameters, data,
                          cache_dir=example_cache_dir())
    try
        return f(model)
    finally
        close(model)
    end
end

function finite_gradient(f, p; step=1e-5)
    g = zeros(length(p))
    for i in eachindex(p)
        delta = step * max(1.0, abs(p[i]))
        plus, minus = copy(p), copy(p)
        plus[i] += delta
        minus[i] -= delta
        g[i] = (f(plus) - f(minus)) / (2delta)
    end
    g
end

function finite_hessian(f, p; step=2e-4)
    n = length(p)
    H = zeros(n, n)
    f0 = f(p)
    for i in 1:n
        hi = step * max(1.0, abs(p[i]))
        plus, minus = copy(p), copy(p)
        plus[i] += hi
        minus[i] -= hi
        H[i,i] = (f(plus) - 2 * f0 + f(minus)) / hi^2
        for j in 1:i-1
            hj = step * max(1.0, abs(p[j]))
            pp, pm, mp, mm = copy(p), copy(p), copy(p), copy(p)
            pp[i] += hi; pp[j] += hj
            pm[i] += hi; pm[j] -= hj
            mp[i] -= hi; mp[j] += hj
            mm[i] -= hi; mm[j] -= hj
            H[i,j] = H[j,i] = (f(pp)-f(pm)-f(mp)+f(mm))/(4hi*hj)
        end
    end
    H
end

function check_derivatives(model, p; rtol=2e-5)
    result = evaluate(model, p)
    f = q -> value(model, q)
    numerical_g = finite_gradient(f, p)
    # Differentiate AD gradients independently of native second-order sweeps.
    numerical_h = zeros(length(p), length(p))
    for j in eachindex(p)
        step = 1e-5 * max(1.0, abs(p[j]))
        plus, minus = copy(p), copy(p)
        plus[j] += step; minus[j] -= step
        numerical_h[:,j] = (gradient(model, plus)-gradient(model, minus))/(2step)
    end
    @test isapprox(result.gradient, numerical_g; rtol, atol=1e-7)
    @test isapprox(result.hessian, numerical_h; rtol, atol=1e-7)
    @test isapprox(result.hessian, result.hessian'; atol=1e-10)
    return (gradient_error=maximum(abs.(result.gradient-numerical_g)),
            hessian_error=maximum(abs.(result.hessian-numerical_h)))
end

# Small teaching optimizer: damped Newton, positive-definite regularization,
# Armijo line search, explicit convergence/failure result. Not a package fitting API.
function fit_objective(f, g, h, initial; tolerance=1e-7, max_iterations=100)
    p = Float64.(initial)
    objective = f(p)
    isfinite(objective) || error("initial objective is not finite")
    for iteration in 0:max_iterations
        grad = g(p)
        all(isfinite, grad) || error("gradient is not finite")
        gradnorm = norm(grad, Inf)
        if gradnorm <= tolerance
            return (parameters=p, objective, gradient_norm=gradnorm,
                    iterations=iteration, converged=true, message="gradient tolerance satisfied")
        end
        iteration == max_iterations && break
        H = Symmetric(h(p))
        ridge = max(0.0, 1e-6-eigmin(H))
        direction = (H + ridge*I) \ grad
        slope = dot(grad, direction)
        alpha = 1.0
        accepted = false
        for _ in 1:45
            candidate = p - alpha*direction
            candidate_value = f(candidate)
            if isfinite(candidate_value) && candidate_value <= objective-1e-4*alpha*slope
                p, objective = candidate, candidate_value
                accepted = true
                break
            end
            alpha *= 0.5
        end
        if !accepted
            return (parameters=p, objective, gradient_norm=gradnorm,
                    iterations=iteration, converged=false, message="line search failed")
        end
    end
    return (parameters=p, objective, gradient_norm=norm(g(p), Inf),
            iterations=max_iterations, converged=false, message="iteration limit reached")
end

fit_model(model, initial; kwargs...) = fit_objective(
    p -> value(model,p), p -> gradient(model,p), p -> hessian(model,p), initial; kwargs...)

function uncertainty(H)
    covariance = inv(cholesky(Symmetric(H)))
    (covariance=covariance, standard_errors=sqrt.(diag(covariance)))
end

function gaussian_nll(residual, covariance)
    factor = cholesky(Symmetric(covariance))
    0.5 * (length(residual)*log(2π) + 2sum(log, diag(factor.L)) + dot(residual, factor \ residual))
end

function announce(name, fit; standard_errors=nothing)
    println("\n$name")
    println("  estimates: ", round.(fit.parameters; digits=6))
    println("  objective: ", round(fit.objective; digits=8),
            "; gradient norm: ", fit.gradient_norm, "; iterations: ", fit.iterations)
    println("  converged: ", fit.converged, " (", fit.message, ")")
    standard_errors === nothing || println("  standard errors: ", round.(standard_errors; digits=6))
end
end
