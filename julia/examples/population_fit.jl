using Quadra
using LinearAlgebra
using Test

struct PopulationModel{T}
    ages::Vector{Int}
    Z::T
    R₀::T
end

abundance(model::PopulationModel) = [model.R₀ * exp(-model.Z * (a-1)) for a in model.ages]

function population_objective(θ, ages, observed; log_sd=0.12)
    length(θ) == 2 || throw(DimensionMismatch("expected [log_Z, log_R0]"))
    length(ages) == length(observed) || throw(DimensionMismatch("ages and observations must match"))
    all(y -> isfinite(y) && y > 0, observed) || throw(ArgumentError("observations must be finite and positive"))
    isfinite(log_sd) && log_sd > 0 || throw(ArgumentError("log_sd must be positive"))
    Z, log_R₀ = exp(θ[1]), θ[2]
    # Compute log abundance directly: no log(0) from underflow at old ages.
    log_predicted = [log_R₀ - Z*(a-1) for a in ages]
    residual = (log.(observed) .- log_predicted) ./ log_sd
    # Full lognormal NLL, including the observation-scale Jacobian.
    return 0.5sum(abs2, residual) + length(observed)*log(log_sd*sqrt(2π)) + sum(log, observed)
end

function run_population_fit()
    ages = collect(1:12)
    truth = PopulationModel(ages, 0.32, 10_000.0)
    log_sd = 0.12 # Known log-scale observation SD for this introductory example.
    log_errors = [0.05, -0.08, 0.10, -0.06, 0.02, -0.04, 0.08, -0.07, 0.03, -0.02, 0.04, -0.05]
    observed = abundance(truth) .* exp.(log_errors)

    result = Quadra.fit(θ -> population_objective(θ, ages, observed; log_sd),
                       [log(0.2), log(8_000.0)];
                       parameter_names=["log_Z", "log_R0"], likelihood=true,
                       tolerance=1e-6)
    println(summary(result))
    model = PopulationModel(ages, exp(result.parameters[1]), exp(result.parameters[2]))
    @testset "Julia population fit versus log-linear solution" begin
        @test result.converged
        @test result.derivative_backend == :forwarddiff
        # Independent OLS solution for log(observed) = log(R0) - Z*(age-1).
        X = hcat(ones(length(ages)), -(ages .- 1))
        reference = X \ log.(observed)
        @test [log(model.R₀), model.Z] ≈ reference atol=1e-7
        @test result.standard_errors !== nothing
        if result.covariance !== nothing
            # Delta method back to physical Z and R0 coordinates.
            J = Diagonal([model.Z, model.R₀])
            physical_covariance = J * result.covariance * J'
            reference_covariance = log_sd^2 * inv(X'X)
            @test physical_covariance[1,1] ≈ reference_covariance[2,2] rtol=1e-5
            @test physical_covariance[2,2] ≈ model.R₀^2*reference_covariance[1,1] rtol=1e-5
            println("\nTotal mortality Z: ", model.Z, " ± ", sqrt(physical_covariance[1,1]), " (SE)")
            println("Recruitment R₀: ", model.R₀, " ± ", sqrt(physical_covariance[2,2]), " (SE)")
        end
    end
    return (; result, model, truth, ages, observed, predicted=abundance(model), log_sd)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_population_fit()
end
