if !isdefined(@__MODULE__, :QuadraExampleTools)
    include("common.jl")
end
using .QuadraExampleTools
using Quadra, Test, LinearAlgebra

function run_logistic_regression()
    x = collect(-2.0:0.5:2.0)
    trials = fill(20.0, length(x))
    successes = Float64[2, 3, 5, 7, 9, 12, 14, 17, 18]
    @testset "Binomial logistic regression" begin
        return with_model("logistic_regression"; nparameters=2,
                          data=vcat(x, successes, trials)) do model
            check_derivatives(model, [-0.1, 0.5])
            fit = fit_model(model, [0.0, 0.0])
            @test fit.converged
            X = hcat(ones(length(x)), x)
            probabilities = 1 ./ (1 .+ exp.(-X*fit.parameters))
            @test norm(X'*(trials.*probabilities-successes), Inf) < 1e-6
            @test all(0 .< probabilities .< 1)
            W = trials.*probabilities.*(1 .- probabilities)
            @test hessian(model, fit.parameters) ≈ X'*Diagonal(W)*X
            # Extreme logits exercise overflow-safe softplus.
            @test isfinite(value(model, [1000.0, 0.0]))
            @test all(isfinite, gradient(model, [-1000.0, 0.0]))
            report = uncertainty(hessian(model, fit.parameters))
            announce("Binomial logistic regression (intercept, slope)", fit;
                     standard_errors=report.standard_errors)
            return fit
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_logistic_regression()
end
