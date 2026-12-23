using Quadra
using Test

@testset "C++ model bridge" begin
    header = joinpath(@__DIR__, "..", "julia", "examples", "normal.hpp")
    @test_throws ArgumentError compile_model(header; nparameters=0)
    @test_throws ArgumentError compile_model(header; nparameters=2, data=[NaN])
    @test_throws ArgumentError compile_model(header * ".missing"; nparameters=2)
    model = compile_model(header; nparameters=2)
    try
        # Independently derived normal likelihood derivatives, including a mixed term.
        p = [1.0, log(0.5)]
        y = [1.2, 0.8, 1.5, 1.1, 0.9]
        invvar = exp(-2p[2])
        residual_sum = sum(p[1] .- y)
        squares = sum((p[1] .- y).^2)
        expected_g = [residual_sum * invvar, 5 - squares * invvar]
        expected_h = [5invvar -2residual_sum*invvar;
                      -2residual_sum*invvar 2squares*invvar]
        result = evaluate(model, p)
        @test result.value ≈ 0.5squares * invvar + 5p[2]
        @test result.gradient ≈ expected_g
        @test result.hessian ≈ expected_h
        @test value(model, p) ≈ result.value
        @test gradient(model, p) ≈ expected_g
        @test hessian(model, p) ≈ expected_h
        @test evaluate(model, p; order=0).gradient === nothing
        @test evaluate(model, p; order=1).hessian === nothing
        @test_throws DimensionMismatch value(model, [1.0])
        @test_throws ArgumentError value(model, [NaN, 0.0])
        @test_throws ArgumentError evaluate(model, p; order=3)
        # Changing parameters must rebuild the native tape correctly.
        @test gradient(model, [1.1, 0.0]) ≈ [0.0, 5 - sum((1.1 .- y).^2)] atol=1e-12
        fitted = fit(model, p; tolerance=1e-6)
        @test fitted.converged
        @test fitted.derivative_backend == :quadra_cpp
        @test fitted.parameters ≈ [1.1, 0.5log(0.06)] atol=1e-6
        tasks = [Threads.@spawn gradient(model, p) for _ in 1:8]
        @test all(g -> g ≈ expected_g, fetch.(tasks))
    finally
        close(model)
    end
    close(model)
    @test !isopen(model)
    @test_throws ArgumentError laplace(model, [1.0, 0.0]; random=[1])
    @test_throws ArgumentError value(model, [1.0, 0.0])

    # C++ exceptions must cross the ABI as errors, never unwind into Julia.
    wrong_dimension = compile_model(header; nparameters=1)
    try
        @test_throws ErrorException value(wrong_dimension, [0.0])
        @test_throws ErrorException gradient(wrong_dimension, [0.0])
    finally
        close(wrong_dimension)
    end
end

@testset "Compilation, caching, and library isolation" begin
    mktempdir(prefix="quadra-tests-") do directory
        # Paths with spaces and transitive headers are part of the public contract.
        source_directory = joinpath(directory, "model with spaces")
        mkpath(source_directory)
        header = joinpath(source_directory, "objective.hpp")
        constants = joinpath(source_directory, "constants.hpp")
        write(constants, "constexpr double center = 2.0;\n")
        write(header, """
            #include <vector>
            #include "constants.hpp"
            struct QuadraJuliaModel {
              template<class T> T evaluate(const std::vector<T>& p) const {
                const T residual = p.at(0) - T(center);
                return T(0.5)*residual*residual;
              }
            };
            """)
        @test_throws ArgumentError compile_model(header; nparameters=1,
                                                  cxx="quadra-compiler-does-not-exist")
        cache = joinpath(directory, "native cache")
        first = compile_model(header; nparameters=1, cache_dir=cache)
        second = nothing
        changed = nothing
        try
            @test value(first, [3.0]) ≈ 0.5
            original_entries = readdir(cache)
            @test length(original_entries) == 1
            # A compiler flag valid for preprocessing but invalid for linking
            # would be a different cache key; identical inputs reuse the entry.
            second = compile_model(header; nparameters=1, cache_dir=cache)
            @test readdir(cache) == original_entries
            @test first.path != second.path
            @test gradient(second, [3.0]) ≈ [1.0]
            close(first)
            @test !ispath(dirname(first.path))
            @test value(second, [4.0]) ≈ 2.0
            GC.gc()
            @test hessian(second, [4.0]) ≈ fill(1.0, 1, 1)
            # Editing only a nested include must invalidate the cache. The old
            # loaded model must keep its original behavior.
            write(constants, "constexpr double center = 5.0;\n")
            changed = compile_model(header; nparameters=1, cache_dir=cache)
            @test length(readdir(cache)) == 2
            @test value(changed, [3.0]) ≈ 2.0
            @test value(second, [3.0]) ≈ 0.5
        finally
            close(first)
            second === nothing || close(second)
            changed === nothing || close(changed)
        end
        # Identical cached binaries must also isolate actual C++ static state,
        # not just use distinct filenames or survive closing another handle.
        stateful_header = joinpath(source_directory, "stateful.hpp")
        write(stateful_header, """
            #include <vector>
            struct QuadraJuliaModel {
              inline static int calls = 0;
              template<class T> T evaluate(const std::vector<T>& p) const {
                return p.at(0) + T(++calls);
              }
            };
            """)
        one = compile_model(stateful_header; nparameters=1, cache_dir=cache)
        two = nothing
        try
            two = compile_model(stateful_header; nparameters=1, cache_dir=cache)
            @test value(one, [0.0]) == 1.0
            @test value(two, [0.0]) == 1.0
            @test value(one, [0.0]) == 2.0
            close(one)
            @test value(two, [0.0]) == 2.0
        finally
            close(one)
            two === nothing || close(two)
        end
        write(header, "#error QUADRA_COMPILER_DIAGNOSTIC_FIXTURE\n")
        compilation_error = try
            compile_model(header; nparameters=1)
            nothing
        catch err
            err
        end
        @test compilation_error isa ErrorException
        @test occursin("QUADRA_COMPILER_DIAGNOSTIC_FIXTURE", sprint(showerror, compilation_error))
    end
end

include("fit.jl")
include("runtime.jl")
include("nonlinear.jl")

include(joinpath(@__DIR__, "..", "julia", "examples", "run_all.jl"))
@testset "Example numerical helpers" begin
    f = p -> (p[1]-2)^2 + 3(p[2]+1)^2
    @test QuadraExampleTools.finite_gradient(f, [0.0, 0.0]) ≈ [-4.0, 6.0]
    @test QuadraExampleTools.finite_hessian(f, [0.0, 0.0]) ≈ [2.0 0.0; 0.0 6.0] atol=1e-6
    fit = QuadraExampleTools.fit_objective(f,
        p -> QuadraExampleTools.finite_gradient(f,p),
        p -> QuadraExampleTools.finite_hessian(f,p), [0.0, 0.0])
    @test fit.converged
    @test fit.parameters ≈ [2.0, -1.0] atol=1e-6
    stopped = QuadraExampleTools.fit_objective(f,
        p -> QuadraExampleTools.finite_gradient(f,p),
        p -> QuadraExampleTools.finite_hessian(f,p), [0.0, 0.0]; max_iterations=0)
    @test !stopped.converged
end
run_examples()
