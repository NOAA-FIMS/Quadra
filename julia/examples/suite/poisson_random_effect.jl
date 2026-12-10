if !isdefined(@__MODULE__, :QuadraExampleTools)
    include("common.jl")
end
using .QuadraExampleTools
using Quadra, Test, LinearAlgebra

function run_poisson_random_effect()
    y = Float64[1, 3, 2, 4, 2, 1, 3, 2]
    @testset "Non-Gaussian random effect: Laplace versus quadrature" begin
        return with_model("poisson_random_effect"; nparameters=3, data=y) do model
            full = [log(2.0), log(0.35), 0.0]
            check_derivatives(model, full)
            result = laplace(model, full; random=[3])
            # Independent composite Simpson integration over [-8*sd, 8*sd].
            # Shift by the mode's objective to keep integrand magnitudes safe.
            sigma = exp(full[2])
            function quadrature(intervals)
                lo, hi = -8sigma, 8sigma
                step = (hi-lo)/intervals
                total = 0.0
                for k in 0:intervals
                    u = lo+k*step
                    weight = (k==0 || k==intervals) ? 1 : isodd(k) ? 4 : 2
                    total += weight*exp(-(value(model, [full[1], full[2], u])-result.joint_value))
                end
                result.joint_value-log(total*step/3)
            end
            numerical = quadrature(2000)
            refined = quadrature(4000)
            @test abs(numerical-refined) < 1e-8
            @test abs(result.value-refined) < 0.02
            @test result.gradient_norm < 1e-7
            mode = result.random_mode[1]
            @test abs(mode/sigma^2 + length(y)*exp(full[1]+mode)-sum(y)) < 1e-7
            @test_throws ErrorException laplace(model, [full[1], full[2], 3.0]; random=[3], max_iterations=1)
            println("\nPoisson shared random intercept (fixed log_rate and log_random_sd)")
            println("  conditional mode: ", mode)
            println("  Laplace NLL: ", result.value, "; quadrature NLL: ", refined)
            println("  approximation error: ", result.value-refined)
            return result
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_poisson_random_effect()
end
