using ForwardDiff, LinearAlgebra, SparseArrays

function runtime_group_nll(θ,y,groups)
    mu,log_sigma,log_tau=θ
    sigma2,tau2=exp(2log_sigma),exp(2log_tau)
    m=length(y)÷groups
    result=zero(eltype(θ))
    for group in 1:groups
        r=y[(group-1)*m+1:group*m] .- mu
        result+=(m*log(2π)+(m-1)*log(sigma2)+log(sigma2+m*tau2)+
                 sum(abs2,r)/sigma2-tau2*sum(r)^2/(sigma2*(sigma2+m*tau2)))/2
    end
    result
end
function runtime_gaussian_nll(y,covariance)
    factor=cholesky(Symmetric(covariance))
    (length(y)*log(2π)+2sum(log,diag(factor.L))+dot(y,factor\y))/2
end
function chain_reference(θ,y,lag)
    n=length(y)
    G=Matrix{Float64}(I,n,n)
    for i in lag+1:n; G[i,i-lag]=-0.6; end
    variances=[i<=lag ? one(eltype(θ)) : exp(2θ[1]) for i in 1:n]
    covariance=G\Matrix(Diagonal(variances))/G' + exp(2θ[2])*I
    runtime_gaussian_nll(y,covariance)
end
function runtime_fd_gradient(f,p)
    g=similar(p)
    for i in eachindex(p)
        h=1e-5*max(1.0,abs(p[i]))
        plus,minus=copy(p),copy(p)
        plus[i]+=h; minus[i]-=h
        g[i]=(f(plus)-f(minus))/(2h)
    end
    g
end

@testset "Persistent exact mixed-effects runtime" begin
    root=joinpath(@__DIR__,"..")
    mktempdir() do cache
        header=joinpath(root,"julia","examples","suite","random_intercept.hpp")
        y=[0.1,0.4,0.2,0.9,1.2,1.0,1.8,2.0,1.7,2.4,2.6,2.3]
        p=[1.0,log(0.25),log(0.8)]
        model=compile_model(header;nparameters=7,data=vcat(4.,y),cache_dir=cache)
        runtime=nothing
        try
            runtime=LaplaceModel(model,vcat(p,zeros(4));random=4:7)
            @test diagnostics(runtime).inner_hessian_evaluations==1
            f=θ->runtime_group_nll(θ,y,4)
            result=evaluate(runtime,p)
            @test result.value ≈ f(p) atol=1e-10
            @test result.gradient ≈ ForwardDiff.gradient(f,p) atol=1e-8
            @test result.value ≈ laplace(model,vcat(p,zeros(4));random=4:7).value atol=1e-10
            @test random_mode(runtime) ≈ result.random_mode
            initial=diagnostics(runtime)
            @test initial.structure==:diagonal
            @test initial.backend==:diagonal
            @test initial.hessian_nnz==4
            @test initial.trace_workspace_bytes>0
            @test initial.mixed_evaluations==2 # discovery plus requested exact gradient
            @test initial.gradient_symbolic_analyses==1
            @test initial.gradient_numeric_factorizations==1
            @test initial.objective_tape_rebuilds==0
            g=zeros(3)
            @test value_gradient!(g,runtime,p) ≈ f(p)
            @test gradient!(g,runtime,p) === g
            after=diagnostics(runtime)
            @test after.gradient_evaluations==initial.gradient_evaluations
            @test after.value_evaluations==initial.value_evaluations
            @test after.trace_workspace_bytes==initial.trace_workspace_bytes
            @test after.cache_hits>initial.cache_hits
            changed=p+[0.01,0.01,-0.01]
            @test value(runtime,changed) ≈ f(changed) atol=1e-10
            @test diagnostics(runtime).mixed_evaluations==initial.mixed_evaluations
            @test gradient(runtime,changed) ≈ ForwardDiff.gradient(f,changed) atol=1e-8
            @test diagnostics(runtime).mixed_evaluations==initial.mixed_evaluations+1
            @test diagnostics(runtime).objective_tape_rebuilds==0
            @test diagnostics(runtime).hdot_tape_rebuilds==0
            @test diagnostics(runtime).runtime_rebuilds==0
            @test diagnostics(runtime).gradient_symbolic_analyses==1
            @test diagnostics(runtime).gradient_numeric_factorizations==2
            @test hessian(runtime,p) ≈ ForwardDiff.hessian(f,p) rtol=2e-6
            @test value(runtime,p) ≈ f(p)
            H=random_hessian(runtime,p)
            @test H isa SparseMatrixCSC
            precision=3/exp(2p[2])+1/exp(2p[3])
            @test Matrix(H) ≈ Matrix(Diagonal(fill(precision,4)))
            out=zeros(4)
            @test random_solve!(out,runtime,ones(4),p) === out
            @test out ≈ fill(1/precision,4)
            reset!(runtime)
            @test random_mode(runtime)==zeros(4)
            @test value(runtime,p) ≈ f(p)
            @test gradient(runtime,p) ≈ ForwardDiff.gradient(f,p) atol=1e-8
            @test_throws ArgumentError close(model)
            @test_throws DimensionMismatch value(runtime,[1.0])
            @test_throws ArgumentError value(runtime,[NaN,0.,0.])
            @test_throws ArgumentError value_gradient!(p,runtime,p)
            @test_throws ArgumentError reset!(runtime;random_initial=[Inf,0.,0.,0.])
            @test_throws DimensionMismatch fit(runtime;parameter_names=["a"])
        finally
            runtime===nothing || close(runtime)
            close(model)
        end
        @test !isopen(runtime)
        @test_throws ArgumentError value(runtime,p)
        @test_throws ArgumentError diagnostics(runtime)
        close(runtime)

        # Two separately loaded libraries can execute concurrently. Hdot workers
        # within one runtime also agree with the analytic reference.
        models=[compile_model(header;nparameters=7,data=vcat(4.,y),cache_dir=cache) for _ in 1:2]
        runtimes=LaplaceModel[]
        try
            for (i,m) in enumerate(models)
                push!(runtimes,LaplaceModel(m,vcat(p,zeros(4));random=4:7,hdot_workers=i))
            end
            jobs=[Threads.@spawn gradient(r,p+[0.02,0.,0.]) for r in runtimes]
            expected=ForwardDiff.gradient(θ->runtime_group_nll(θ,y,4),p+[0.02,0.,0.])
            @test all(g->isapprox(g,expected;atol=1e-8),fetch.(jobs))
            @test diagnostics(runtimes[2]).hdot_workers==2
            @test models[1].gate !== models[2].gate
        finally
            foreach(close,runtimes); foreach(close,models)
        end
    end
end

@testset "Structured and nonlinear exact marginal gradients" begin
    root=joinpath(@__DIR__,"..")
    header=joinpath(root,"julia","benchmarks","gaussian_chain.hpp")
    mktempdir() do cache
        for (n,lag,backend) in [(24,1,:tridiagonal),(30,2,:banded),(84,70,:sparse_ldlt)]
            y=[0.4sin(0.2i)+0.1cos(0.1i) for i in 1:n]
            p=[log(0.4),log(0.3)]
            model=compile_model(header;nparameters=n+2,data=vcat(Float64(n),Float64(lag),y),cache_dir=cache)
            runtime=nothing
            try
                Sys.iswindows() && @info "Gaussian chain: constructing runtime" n lag
                runtime=LaplaceModel(model,vcat(p,zeros(n));random=3:n+2)
                f=θ->chain_reference(θ,y,lag)
                Sys.iswindows() && @info "Gaussian chain: constructing quadratic runtime" n lag
                fast=LaplaceModel(model,vcat(p,fill(0.3,n));random=3:n+2,quadratic_random=true)
                try
                    Sys.iswindows() && @info "Gaussian chain: quadratic value and gradient" n lag
                    @test value(fast,p) ≈ f(p) atol=1e-8
                    @test gradient(fast,p) ≈ runtime_fd_gradient(f,p) atol=2e-6
                    mode=random_mode(fast)
                    @test norm(gradient(model,vcat(p,mode))[3:end],Inf) < 1e-8
                    @test diagnostics(fast).backend==backend
                finally
                    close(fast)
                end
                Sys.iswindows() && @info "Gaussian chain: general value and gradient" n lag
                @test value(runtime,p) ≈ f(p) atol=1e-8
                @test gradient(runtime,p) ≈ runtime_fd_gradient(f,p) atol=2e-6
                d=diagnostics(runtime)
                @test d.backend==backend
                @test d.bandwidth==lag
                @test d.hessian_nnz==n+2(n-lag)
                changed=p+[0.02,-0.01]
                @test gradient(runtime,changed) ≈ runtime_fd_gradient(f,changed) atol=2e-6
                @test diagnostics(runtime).objective_tape_rebuilds==0
                @test diagnostics(runtime).hdot_tape_rebuilds==0
            finally
                runtime===nothing || close(runtime); close(model)
            end
        end
    end
    for name in ["dense_gaussian","branch_gaussian"]
        y=[0.2sin(i) for i in 1:6]
        dense=name=="dense_gaussian"
        p=dense ? [log(0.5),log(0.3)] : [-0.4]
        nr=dense ? 6 : 2
        model=compile_model(joinpath(@__DIR__,"fixtures",name*".hpp");nparameters=length(p)+nr,data=dense ? y : Float64[])
        runtime=nothing
        try
            random=length(p)+1:length(p)+nr
            runtime=LaplaceModel(model,vcat(p,zeros(nr));random)
            f=θ->laplace(model,vcat(θ,zeros(nr));random).value
            @test gradient(runtime,p) ≈ runtime_fd_gradient(f,p) atol=2e-6
            changed=dense ? p+[0.02,-0.01] : [0.4]
            @test gradient(runtime,changed) ≈ runtime_fd_gradient(f,changed) atol=2e-6
            if dense
                @test diagnostics(runtime).structure==:dense
            else
                @test diagnostics(runtime).runtime_rebuilds>=1
                reset!(runtime;random_initial=fill(3.,nr))
                before_retape=diagnostics(runtime)
                @test retape!(runtime,p) === runtime
                @test diagnostics(runtime).inner_hessian_evaluations-before_retape.inner_hessian_evaluations==1
                @test random_mode(runtime) ≈ zeros(nr) atol=1e-12
                @test value(runtime,p) ≈ f(p) atol=1e-10
                @test gradient(runtime,p) ≈ runtime_fd_gradient(f,p) atol=2e-6
            end
        finally
            runtime===nothing || close(runtime); close(model)
        end
    end
    header=joinpath(root,"julia","examples","suite","poisson_random_effect.hpp")
    model=compile_model(header;nparameters=3,data=[1.,3.,2.,4.,2.,1.,3.,2.])
    runtime=nothing
    try
        p=[log(2.),log(0.35)]
        runtime=LaplaceModel(model,vcat(p,0.);random=[3])
        f=θ->laplace(model,vcat(θ,0.);random=[3]).value
        @test gradient(runtime,p) ≈ runtime_fd_gradient(f,p) atol=3e-6
    finally
        runtime===nothing || close(runtime); close(model)
    end
end

@testset "Native fit near objective rounding" begin
    n=100
    y=[1.2+0.3sin(0.13c)+0.1cos(j) for c in 1:n for j in 1:3]
    header=joinpath(@__DIR__,"..","julia","examples","suite","random_intercept.hpp")
    model=compile_model(header;nparameters=n+3,data=vcat(Float64(n),y))
    runtime=LaplaceModel(model,vcat(1.0,log(0.3),log(0.5),zeros(n));random=4:n+3)
    try
        result=fit(runtime;tolerance=1e-6,max_iterations=200)
        @test result.converged
        @test result.gradient_norm <= 1e-6
        reference=p->runtime_group_nll(p,y,n)
        @test result.objective ≈ reference(result.parameters) atol=1e-8
        @test norm(ForwardDiff.gradient(reference,result.parameters),Inf) <= 1e-6
    finally
        close(runtime)
        close(model)
    end
end

@testset "Quadratic random effects and Hdot workers" begin
    n=100
    y=[1.2+0.3sin(0.13c)+0.1cos(j) for c in 1:n for j in 1:3]
    header=joinpath(@__DIR__,"..","julia","examples","suite","random_intercept.hpp")
    model=compile_model(header;nparameters=n+3,data=vcat(Float64(n),y))
    p=[1.0,log(0.3),log(0.5)]
    initial=vcat(p,fill(0.4,n))
    reference=p->runtime_group_nll(p,y,n)
    try
        @test_throws ArgumentError fit(model,initial;quadratic_random=true)
        @test_throws ArgumentError fit(model,initial;random=4:n+3,quadratic_random=true,derivatives=:finite_difference)
        for workers in [1,2,0]
            runtime=LaplaceModel(model,initial;random=4:n+3,quadratic_random=true,hdot_workers=workers)
            try
                @test value(runtime,p) ≈ reference(p) atol=1e-8
                @test gradient(runtime,p) ≈ ForwardDiff.gradient(reference,p) atol=1e-7
                @test norm(gradient(model,vcat(p,random_mode(runtime)))[4:end],Inf) < 1e-8
                changed=p+[0.03,-0.02,0.01]
                @test gradient(runtime,changed) ≈ ForwardDiff.gradient(reference,changed) atol=1e-7
                result=fit(runtime;tolerance=1e-6,max_iterations=200)
                @test result.converged
                @test result.objective ≈ reference(result.parameters) atol=1e-8
                @test norm(ForwardDiff.gradient(reference,result.parameters),Inf) <= 1e-6
                @test 1<=diagnostics(runtime).hdot_workers<=3
            finally
                close(runtime)
            end
        end
        result=fit(model,initial;random=4:n+3,quadratic_random=true,tolerance=1e-6)
        @test result.converged
        @test result.derivative_backend==:quadra_exact_laplace
    finally
        close(model)
    end
end
