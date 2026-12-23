include(joinpath(@__DIR__,"..","julia","benchmarks","nonlinear_reference.jl"))
@testset "General nonlinear models and inner backtracking" begin
    mktempdir() do cache
        header=joinpath(@__DIR__,"..","julia","benchmarks","nonlinear_models.hpp")
        for name in [:poisson,:binomial,:nonlinear_abundance,:poisson_ar1,:poisson_sparse,:poisson_sparse_wide,:many_fixed,:many_fixed_sparse,:many_fixed_connected,:many_fixed_fill]
            c=nonlinear_case(name,name==:poisson_sparse_wide ? 84 : name==:poisson_sparse ? 40 : 32)
            model=compile_model(header;nparameters=length(c.p)+c.n,data=c.data,cache_dir=cache)
            try
                for difficult in [false,true]
                    p=copy(c.p);difficult && (p[end]=log(2.))
                    initial=vcat(p,fill(difficult ? -5. : 0.,c.n))
                    reference=nonlinear_reference(c,p)
                    gref=nonlinear_reference_gradient(c,p)
                    moved=p .+ [j==length(p) ? -0.15 : 0.08 for j in eachindex(p)]
                    moved_reference=nonlinear_reference(c,moved)
                    moved_gradient=nonlinear_reference_gradient(c,moved)
                    outputs=NamedTuple[]
                    for enabled in [false,true]
                        runtime=LaplaceModel(model,initial;random=length(p)+1:length(initial),primal_backtracking=enabled)
                        try
                            result=evaluate(runtime,p)
                            @test result.value ≈ reference.value atol=1e-7
                            @test result.random_mode ≈ reference.mode atol=1e-7
                            @test result.gradient ≈ gref atol=2e-4 rtol=2e-5
                            @test norm(ForwardDiff.gradient(u->nonlinear_joint(c,p,u),result.random_mode),Inf)<1e-7
                            @test Matrix(random_hessian(runtime,p)) ≈ reference.H atol=1e-7
                            @test gradient(runtime,moved) ≈ moved_gradient atol=2e-4 rtol=2e-5
                            @test value(runtime,moved) ≈ moved_reference.value atol=1e-7
                            @test gradient(runtime,p) ≈ gref atol=2e-4 rtol=2e-5
                            push!(outputs,(;result,work=diagnostics(runtime)))
                            if name==:many_fixed_sparse
                                @test diagnostics(runtime).trace_workspace_bytes>0
                            end
                        finally
                            close(runtime)
                        end
                    end
                    @test outputs[1].result.value ≈ outputs[2].result.value atol=1e-9
                    @test outputs[1].result.gradient ≈ outputs[2].result.gradient atol=1e-7
                    @test outputs[2].work.inner_hessian_evaluations<=outputs[1].work.inner_hessian_evaluations
                    @test outputs[1].work.inner_value_evaluations==0
                end
            finally
                close(model)
            end
        end
    end
end

@testset "Nonlinear full-fit convergence with independent scores" begin
    mktempdir() do cache
        header=joinpath(@__DIR__,"..","julia","benchmarks","nonlinear_models.hpp")
        for name in [:poisson,:binomial,:nonlinear_abundance,:poisson_ar1,:poisson_sparse,:poisson_sparse_wide,:many_fixed,:many_fixed_sparse,:many_fixed_connected,:many_fixed_fill]
            c=nonlinear_case(name,80)
            model=compile_model(header;nparameters=length(c.p)+c.n,data=c.data,cache_dir=cache)
            try
                result=fit(model,vcat(c.p,zeros(c.n));random=length(c.p)+1:length(c.p)+c.n,
                           tolerance=1e-5,inner_tolerance=1e-10,max_iterations=300)
                @test result.converged
                @test result.gradient_norm<=1e-5
                @test result.objective ≈ nonlinear_reference(c,result.parameters).value atol=1e-7
                @test norm(nonlinear_reference_gradient(c,result.parameters),Inf)<2e-4
            finally
                close(model)
            end
        end
    end
end

@testset "Stable binomial replay across extreme predictor signs" begin
    c=nonlinear_case(:binomial,12)
    model=compile_model(joinpath(@__DIR__,"..","julia","benchmarks","nonlinear_models.hpp");
                        nparameters=length(c.p)+c.n,data=c.data)
    p=[1000.,log(0.7)]
    runtime=LaplaceModel(model,vcat(p,zeros(c.n));random=3:c.n+2)
    try
        @test isfinite(value(runtime,p))
        @test gradient(runtime,p) ≈ [sum(20 .-c.y),-0.7^2*sum(abs2,20 .-c.y)] atol=1e-7
        negative=[-1000.,p[2]]
        @test isfinite(value(runtime,negative))
        @test gradient(runtime,negative) ≈ [-sum(c.y),-0.7^2*sum(abs2,c.y)] atol=1e-7
        @test diagnostics(runtime).runtime_rebuilds>0
    finally
        close(runtime);close(model)
    end
end
