@testset "Julia callable fitting" begin
    quadratic = p -> (2(p[1]-3)^2 + 8(p[2]+2)^2)/2
    result = fit(quadratic, [0.0, 0.0]; parameter_names=["a", "b"], likelihood=true)
    @test result isa FitResult
    @test result.converged
    @test result.parameters ≈ [3.0, -2.0] atol=1e-7
    @test result.objective ≈ 0.0 atol=1e-12
    @test result.derivative_backend == :forwarddiff
    @test result.covariance ≈ [0.5 0.0; 0.0 0.125]
    @test result.standard_errors ≈ sqrt.([0.5, 0.125])
    @test occursin("forwarddiff", summary(result))
    @test occursin("Std. error", sprint(show, MIME"text/plain"(), result))

    loss = fit(quadratic, [0.0, 0.0])
    @test loss.converged
    @test loss.standard_errors === nothing
    @test loss.covariance === nothing
    @test occursin("Not requested", loss.uncertainty_message)

    stopped = fit(quadratic, [0.0, 0.0]; max_iterations=0, likelihood=true)
    @test !stopped.converged
    @test stopped.iterations == 0
    @test stopped.standard_errors === nothing
    @test occursin("iteration limit", stopped.message)

    rank_deficient = fit(p -> (p[1]+p[2]-3)^2/2, [0.0, 0.0]; likelihood=true)
    @test rank_deficient.converged
    @test sum(rank_deficient.parameters) ≈ 3.0
    @test rank_deficient.covariance === nothing
    @test occursin("singular", rank_deficient.uncertainty_message)
    negative_curvature = fit(p -> -p[1]^2, [0.0]; likelihood=true)
    @test negative_curvature.covariance === nothing

    @test_throws ArgumentError fit(quadratic, Float64[])
    @test_throws ArgumentError fit(quadratic, [NaN, 0.0])
    @test_throws ArgumentError fit(quadratic, [0.0, 0.0]; tolerance=0.0)
    @test_throws ArgumentError fit(quadratic, [0.0, 0.0]; max_iterations=-1)
    @test_throws DimensionMismatch fit(quadratic, [0.0, 0.0]; parameter_names=["a"])
    @test_throws ArgumentError fit(quadratic, [0.0, 0.0]; parameter_names=["a", "a"])
    @test_throws ArgumentError fit(p -> Inf, [0.0])
    @test_throws ArgumentError fit(p -> [p[1]], [0.0])
end
