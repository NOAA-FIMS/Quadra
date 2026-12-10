if !isdefined(@__MODULE__, :QuadraExampleTools)
    include("common.jl")
end
using .QuadraExampleTools
using Quadra, Test, LinearAlgebra

function run_poisson_regression()
    x = collect(-2.0:0.5:2.0)
    y = Float64[1, 0, 2, 1, 3, 2, 4, 5, 7]
    @testset "Poisson regression and Fisher information" begin
        return with_model("poisson_regression"; nparameters=2, data=vcat(x,y)) do model
            check_derivatives(model, [0.2, 0.1])
            fit = fit_model(model, [0.0, 0.0])
            @test fit.converged
            X = hcat(ones(length(x)), x)
            rates = exp.(X*fit.parameters)
            @test norm(X'*(rates-y), Inf) < 1e-6
            @test sum(rates) ≈ sum(y) atol=1e-6
            @test hessian(model, fit.parameters) ≈ X'*Diagonal(rates)*X
            report = uncertainty(hessian(model, fit.parameters))
            announce("Poisson regression (intercept, slope)", fit; standard_errors=report.standard_errors)
            println("  fitted rates: ", round.(rates; digits=3))
            return fit
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_poisson_regression()
end
