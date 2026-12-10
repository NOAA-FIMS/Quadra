if !isdefined(@__MODULE__, :QuadraExampleTools)
    include("common.jl")
end
using .QuadraExampleTools
using Quadra, Test, LinearAlgebra

function run_linear_regression()
    x = collect(range(-2.0, 2.0; length=12))
    noise = [0.2, -0.3, 0.1, 0.4, -0.2, -0.1, 0.3, -0.4, 0.2, 0.1, -0.2, 0.3]
    y = 1.2 .+ 0.7x .+ noise
    @testset "Gaussian linear regression versus OLS" begin
        return with_model("linear_regression"; nparameters=3, data=vcat(x,y)) do model
            check_derivatives(model, [0.4, 0.2, -0.3])
            fit = fit_model(model, [0.0, 0.0, 0.0])
            @test fit.converged
            X = hcat(ones(length(x)), x)
            beta = X \ y
            variance = sum(abs2, y-X*beta)/length(y)
            @test fit.parameters ≈ vcat(beta, 0.5log(variance)) atol=1e-6
            report = uncertainty(hessian(model, fit.parameters))
            @test report.covariance[1:2,1:2] ≈ variance*inv(X'X) rtol=1e-5
            predictions = fit.parameters[1] .+ fit.parameters[2]x
            @test predictions ≈ X*beta atol=1e-6
            announce("Linear regression (intercept, slope, log_sd)", fit;
                     standard_errors=report.standard_errors)
            return fit
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_linear_regression()
end
