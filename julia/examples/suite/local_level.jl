if !isdefined(@__MODULE__, :QuadraExampleTools)
    include("common.jl")
end
using .QuadraExampleTools
using Quadra, Test, LinearAlgebra

# Independent scalar Kalman likelihood for the model's N(0,1) initial state.
function local_level_kalman(y, drift, process_sd, observation_sd)
    mean, variance, nll = 0.0, 1.0, 0.0
    for (i, observation) in enumerate(y)
        if i > 1
            mean += drift
            variance += process_sd^2
        end
        innovation = observation-mean
        innovation_variance = variance+observation_sd^2
        nll += 0.5*(log(2π*innovation_variance)+innovation^2/innovation_variance)
        gain = variance/innovation_variance
        mean += gain*innovation
        variance *= 1-gain
    end
    nll
end

function run_local_level()
    y = [0.2, 0.35, 0.1, 0.6, 0.55, 0.9, 0.7, 1.1, 0.95, 1.3, 1.15, 1.5]
    n = length(y)
    process_sd, observation_sd = 0.2, 0.15
    random = collect(4:3+n)
    @testset "Local-level state space: Laplace versus Kalman" begin
        return with_model("local_level"; nparameters=3+n, data=y) do model
            full = vcat(0.1, log(process_sd), log(observation_sd), zeros(n))
            check_derivatives(model, full)
            result = laplace(model, full; random)
            exact = local_level_kalman(y, full[1], process_sd, observation_sd)
            @test result.value ≈ exact atol=1e-8
            @test result.gradient_norm < 1e-7
            # Independent Gaussian conditioning gives the smoothed state means.
            C = [1.0 + (min(i,j)-1)*process_sd^2 for i in 1:n, j in 1:n]
            prior_mean = collect(0:n-1)*full[1]
            expected_states = prior_mean + C*((C+observation_sd^2*I) \ (y-prior_mean))
            @test result.random_mode ≈ expected_states atol=1e-8
            # Fit drift, keeping both noise SDs known; validate against Kalman fit.
            objective = theta -> laplace(model, vcat(theta[1], full[2:3], zeros(n)); random).value
            fit = fit_objective(objective, p -> finite_gradient(objective,p),
                                p -> finite_hessian(objective,p), [0.0]; tolerance=2e-5)
            kalman = p -> local_level_kalman(y, p[1], process_sd, observation_sd)
            reference = fit_objective(kalman, p -> finite_gradient(kalman,p),
                                      p -> finite_hessian(kalman,p), [0.0]; tolerance=2e-5)
            @test fit.converged && reference.converged
            @test fit.parameters ≈ reference.parameters atol=1e-6
            report = uncertainty(finite_hessian(objective, fit.parameters))
            announce("Local-level marginal fit (drift; noise SDs held known)", fit;
                     standard_errors=report.standard_errors)
            fitted = laplace(model, vcat(fit.parameters[1], full[2:3], zeros(n)); random)
            println("  smoothed states: ", round.(fitted.random_mode; digits=3))
            println("  Laplace versus Kalman error: ", abs(result.value-exact))
            return fit
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_local_level()
end
