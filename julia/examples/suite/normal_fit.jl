if !isdefined(@__MODULE__, :QuadraExampleTools)
    include("common.jl")
end
using .QuadraExampleTools
using Quadra, Test, LinearAlgebra

function run_normal_fit()
    y = [1.2, 0.8, 1.5, 1.1, 0.9, 1.7, 1.3, 0.7]
    @testset "Normal mean, scale, and delta method" begin
        supplied_data = copy(y)
        return with_model("normal_fit"; nparameters=2, data=supplied_data) do model
            supplied_data[1] = 999.0 # compilation snapshots the input data

            check_derivatives(model, [0.5, -0.2])
            fit = fit_model(model, [0.0, 0.0])
            @test fit.converged
            mu = sum(y)/length(y)
            sigma = sqrt(sum((y .- mu).^2)/length(y))
            @test fit.parameters ≈ [mu, log(sigma)] atol=1e-6
            report = uncertainty(hessian(model, fit.parameters))
            @test report.standard_errors[1] ≈ sigma/sqrt(length(y)) rtol=1e-5
            # Delta method: sd = exp(log_sd), Jacobian = sd.
            sd_se = exp(fit.parameters[2])*report.standard_errors[2]
            @test sd_se ≈ sigma/sqrt(2length(y)) rtol=1e-5
            announce("Normal MLE (mean, log_sd)", fit; standard_errors=report.standard_errors)
            println("  sd: ", exp(fit.parameters[2]), "; delta-method SE: ", sd_se)
            return fit
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_normal_fit()
end
