if !isdefined(@__MODULE__, :QuadraExampleTools)
    include("common.jl")
end
using .QuadraExampleTools
using Quadra, Test, LinearAlgebra

function run_random_intercept()
    # Four groups of three observations. Observation SD held known at 0.25.
    y = [0.1, 0.4, 0.2, 0.9, 1.2, 1.0, 1.8, 2.0, 1.7, 2.4, 2.6, 2.3]
    groups, m, sigma = 4, 3, 0.25
    @testset "Random intercept: Laplace equals Gaussian marginal" begin
        return with_model("random_intercept"; nparameters=3+groups,
                          data=vcat(Float64(groups), y)) do model
            full = vcat(1.0, log(sigma), log(0.8), zeros(groups))
            random = collect(4:3+groups)
            check_derivatives(model, full)
            result = laplace(model, full; random)
            tau = exp(full[3])
            covariance = sigma^2*Matrix{Float64}(I,m,m) + tau^2*ones(m,m)
            exact = sum(gaussian_nll(y[(g-1)*m+1:g*m] .- full[1], covariance) for g in 1:groups)
            @test result.value ≈ exact atol=1e-9
            expected_modes = [sum(y[(g-1)*m+1:g*m] .- full[1])/(m+sigma^2/tau^2) for g in 1:groups]
            @test result.random_mode ≈ expected_modes atol=1e-8
            @test result.gradient_norm < 1e-7
            no_constant = laplace(model, full; random, include_constant=false)
            @test no_constant.value-result.value ≈ groups/2*log(2π)
            # Julia's arbitrary one-based index ordering is preserved in mode output.
            reversed = laplace(model, full; random=reverse(random))
            @test reversed.value ≈ result.value atol=1e-9
            @test reversed.random_mode ≈ reverse(result.random_mode) atol=1e-8
            @test_throws ArgumentError laplace(model, full; random=[4,4])
            @test_throws ArgumentError laplace(model, full; random=[0])
            @test_throws ArgumentError laplace(model, full; random=Int[])
            @test_throws ArgumentError laplace(model, full; random, tolerance=0.0)
            @test_throws ArgumentError laplace(model, full; random, max_iterations=0)

            # Fit mu and log(tau) to the marginal likelihood. Derivatives here are
            # finite differences of native Laplace values, not joint AD gradients.
            objective = theta -> laplace(model, vcat(theta[1], log(sigma), theta[2], zeros(groups)); random).value
            fit = fit_objective(objective, p -> finite_gradient(objective,p),
                                p -> finite_hessian(objective,p), [1.0, log(0.8)]; tolerance=2e-5)
            @test fit.converged
            group_means = [sum(y[(g-1)*m+1:g*m])/m for g in 1:groups]
            mu = sum(group_means)/groups
            tau_squared = sum((group_means .- mu).^2)/groups - sigma^2/m
            @test fit.parameters ≈ [mu, 0.5log(tau_squared)] atol=2e-5
            report = uncertainty(finite_hessian(objective, fit.parameters))
            announce("Random intercept marginal MLE (mu, log_random_sd)", fit;
                     standard_errors=report.standard_errors)
            println("  Laplace versus exact marginal error: ", abs(result.value-exact))
            return fit
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_random_intercept()
end
