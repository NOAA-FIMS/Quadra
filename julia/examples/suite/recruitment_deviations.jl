if !isdefined(@__MODULE__, :QuadraExampleTools)
    include("common.jl")
end
using .QuadraExampleTools
using Quadra, Test, LinearAlgebra

# Independent exact marginal density after integrating Gaussian cohort effects.
function recruitment_marginal_nll(θ, observed, observation_log_sd)
    cohorts, nages = size(observed)
    Z, mean_recruitment, recruitment_sd = exp.(θ)
    mean_log_recruitment = log(mean_recruitment)-recruitment_sd^2/2
    covariance = observation_log_sd^2*Matrix{eltype(θ)}(I,nages,nages) +
                 recruitment_sd^2*ones(nages,nages)
    factor = cholesky(Symmetric(covariance))
    logdet = 2sum(log, diag(factor.L))
    nll = zero(eltype(θ))
    for c in 1:cohorts
        log_y = log.(observed[c,:])
        residual = log_y .- mean_log_recruitment .+ Z.*collect(0:nages-1)
        nll += (nages*log(2π)+logdet+dot(residual, factor \ residual))/2 + sum(log_y)
    end
    nll
end

function run_recruitment_deviations()
    years = collect(2001:2012)
    ages = collect(1:6)
    cohorts, nages = length(years), length(ages)
    observation_log_sd = 0.12 # Held known to isolate recruitment variability.
    truth = (Z=0.28, mean_recruitment=10_000.0, recruitment_sd=0.35)
    true_deviations = [-0.42, 0.12, 0.38, -0.18, 0.55, -0.31, 0.04, 0.27, -0.47, 0.16, -0.02, 0.33]
    true_recruitment = truth.mean_recruitment .* exp.(true_deviations .- truth.recruitment_sd^2/2)
    log_errors = [observation_log_sd * (0.8sin(1.7c+0.9a)+0.4cos(0.6c-1.3a))
                  for c in 1:cohorts, a in 1:nages]
    observed = [true_recruitment[c]*exp(-truth.Z*(a-1)+log_errors[c,a])
                for c in 1:cohorts, a in ages]
    data = vcat(Float64(cohorts), Float64(nages), observation_log_sd,
                vec(permutedims(observed)))
    initial = vcat(log(0.2), log(9_000.0), log(0.3), zeros(cohorts))
    random = 4:3+cohorts
    @testset "Recruitment deviations: integrated likelihood and shrinkage" begin
        return with_model("recruitment_deviations"; nparameters=length(initial), data) do model
            check_derivatives(model, initial)
            initial_laplace = laplace(model, initial; random)
            @test initial_laplace.value ≈ recruitment_marginal_nll(initial[1:3], observed, observation_log_sd) atol=1e-8
            result = Quadra.fit(model, initial; random, likelihood=true, quadratic_random=true,
                               parameter_names=["log_Z", "log_Rbar", "log_sigma_R"],
                               tolerance=3e-5)
            @test result.converged
            @test result.derivative_backend == :quadra_exact_laplace
            @test length(result.parameters) == 3
            Z, mean_recruitment, recruitment_sd = exp.(result.parameters)
            fitted = laplace(model, vcat(result.parameters, zeros(cohorts)); random)
            @test fitted.gradient_norm < 1e-7
            exact = recruitment_marginal_nll(result.parameters, observed, observation_log_sd)
            @test fitted.value ≈ exact atol=1e-8

            # Closed-form marginal MLE for this balanced log-Gaussian design.
            x = Float64.(ages .- 1)
            centered_x = x .- sum(x)/nages
            log_y = log.(observed)
            Z_reference = -sum(log_y .* reshape(centered_x,1,:))/(cohorts*sum(abs2,centered_x))
            cohort_log_recruitment = vec(sum(log_y .+ Z_reference.*reshape(x,1,:); dims=2))/nages
            mu_reference = sum(cohort_log_recruitment)/cohorts
            variance_reference = sum((cohort_log_recruitment .- mu_reference).^2)/cohorts - observation_log_sd^2/nages
            @test variance_reference > 0
            reference = [log(Z_reference), mu_reference+variance_reference/2, 0.5log(variance_reference)]
            @test result.parameters ≈ reference atol=2e-5

            # Reference covariance from AD of the independently integrated density.
            reference_fit = Quadra.fit(θ -> recruitment_marginal_nll(θ, observed, observation_log_sd),
                                      reference; likelihood=true, tolerance=1e-6)
            @test reference_fit.converged
            @test result.covariance !== nothing
            @test result.covariance ≈ reference_fit.covariance rtol=5e-4

            mu = log(mean_recruitment)-recruitment_sd^2/2
            raw_deviations = vec(sum(log_y .+ Z.*reshape(x,1,:); dims=2))/nages .- mu
            shrinkage = recruitment_sd^2/(recruitment_sd^2+observation_log_sd^2/nages)
            @test 0 < shrinkage < 1
            @test fitted.random_mode ≈ shrinkage.*raw_deviations atol=1e-7
            conditional_sd = sqrt(1/(1/recruitment_sd^2+nages/observation_log_sd^2))
            recruitment = exp.(mu .+ fitted.random_mode .+ conditional_sd^2/2)
            lower = exp.(mu .+ fitted.random_mode .- 1.96conditional_sd)
            upper = exp.(mu .+ fitted.random_mode .+ 1.96conditional_sd)
            @test all(lower .< recruitment .< upper)
            @test_throws ArgumentError Quadra.fit(model, initial; random=Int[])
            @test_throws ArgumentError Quadra.fit(model, initial; random=[4,4])
            @test_throws ArgumentError Quadra.fit(model, initial; random=[0])
            @test_throws ArgumentError Quadra.fit(model, initial; random=collect(eachindex(initial)))

            println("\n", summary(result))
            println("\nZ = ", Z, "; mean recruitment = ", mean_recruitment,
                    "; recruitment log SD = ", recruitment_sd)
            println("Conditional mode shrinkage factor: ", shrinkage)
            println("Native Laplace versus exact marginal error: ", abs(fitted.value-exact))
            println("Recruitment intervals condition on fitted fixed parameters.")
            return (; result, years, ages, observed, truth, true_deviations, true_recruitment,
                    deviations=fitted.random_mode, raw_deviations, conditional_sd, shrinkage,
                    recruitment, lower, upper, Z, mean_recruitment, recruitment_sd)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_recruitment_deviations()
end
