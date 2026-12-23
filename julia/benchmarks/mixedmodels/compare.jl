# Matched Gaussian random-intercept ML fits, not a package-wide ranking.
using Quadra, LinearAlgebra, Printf, TOML, SHA
import MixedModels
using MixedModels: @formula
include(joinpath(@__DIR__,"..","..","examples","cache.jl"))
using .QuadraExampleCache

function timed_fit(f,repeats)
    result=f() # JIT/solver warm-up, excluded.
    samples=Float64[]
    for _ in 1:repeats
        GC.gc()
        started=time_ns()
        result=f()
        push!(samples,(time_ns()-started)/1e6)
    end
    sort!(samples)
    return samples[(length(samples)+1)÷2],result
end
function compare_case(n,repeats)
    y=[1.2+0.3sin(0.13c)+0.1cos(j) for c in 1:n for j in 1:3]
    groups=["group_"*string(c) for c in 1:n for _ in 1:3]
    data=(;y,group=groups)
    formula=@formula(y~1+(1|group))
    header=joinpath(@__DIR__,"..","..","examples","suite","random_intercept.hpp")
    model=compile_model(header;nparameters=3+n,data=vcat(Float64(n),y),cache_dir=example_cache_dir())
    initial=vcat(1.0,log(0.3),log(0.5),zeros(n))
    native_fit=()->begin
        runtime=LaplaceModel(model,initial;random=4:3+n,hdot_workers=1)
        try
            fit(runtime;max_iterations=200,tolerance=1e-6)
        finally
            close(runtime)
        end
    end
    mixed_fit=algorithm->begin
        m=MixedModels.LinearMixedModel(formula,data)
        m.optsum.ftol_rel=1e-12
        m.optsum.ftol_abs=1e-10
        if algorithm==:default
            MixedModels.fit!(m;REML=false,progress=false)
        else
            MixedModels.fit!(m;REML=false,progress=false,backend=:nlopt,
                             optimizer=:LD_LBFGS,gradient=:analytic)
        end
        m
    end
    try
        native_ms,native=timed_fit(native_fit,repeats)
        @assert native.converged "Quadra fit did not meet its gradient tolerance"
        rows=NamedTuple[]
        for algorithm in [:default,:analytic_lbfgs]
            mixed_ms,mixed=timed_fit(()->mixed_fit(algorithm),repeats)
            mixed_nll=-MixedModels.loglikelihood(mixed)
            difference=abs(native.objective-mixed_nll)
            @assert difference<1e-6 "Fitted marginal objectives do not match"
            @assert isapprox(native.parameters[1],only(MixedModels.fixef(mixed));atol=1e-6)
            @assert isapprox(exp(native.parameters[2]),MixedModels.sdest(mixed);rtol=1e-5)
            @assert isapprox(exp(native.parameters[3]),first(mixed.θ)*MixedModels.sdest(mixed);rtol=1e-5)
            push!(rows,(;nrandom=n,nobs=length(y),quadra_ms=native_ms,mixedmodels_ms=mixed_ms,
                mixedmodels_route=algorithm,mixedmodels_optimizer=mixed.optsum.optimizer,
                mixedmodels_backend=mixed.optsum.backend,mixedmodels_gradient=mixed.optsum.gradient,
                speedup_mixedmodels_over_quadra=native_ms/mixed_ms,
                nll_difference=difference,quadra_gradient_norm=native.gradient_norm,
                quadra_iterations=native.iterations,mixedmodels_evaluations=mixed.optsum.feval))
            @printf("n=%d %s: Quadra %.3f ms; MixedModels %.3f ms; MixedModels speedup over Quadra %.3fx; NLL error %.3g\n",
                    n,string(algorithm),native_ms,mixed_ms,native_ms/mixed_ms,difference)
        end
        return rows
    finally
        close(model)
    end
end
sizes=isempty(ARGS) ? [100,1000] : parse.(Int,split(ARGS[1],','))
repeats=length(ARGS)>=2 ? parse(Int,ARGS[2]) : 3
all(>(1),sizes) && repeats>0 || error("sizes must exceed one; repeats must be positive")
output=length(ARGS)>=3 ? abspath(ARGS[3]) : joinpath(pwd(),"build","julia-benchmarks","mixedmodels.csv")
mkpath(dirname(output))
rows=NamedTuple[]
for n in sizes; append!(rows,compare_case(n,repeats)); end
open(output,"w") do io
    println(io,join(string.(keys(first(rows))),','))
    for row in rows; println(io,join(string.(values(row)),',')); end
end
root=normpath(joinpath(@__DIR__,"..","..",".."))
metadata=Dict("quadra_version"=>string(Base.pkgversion(Quadra)),
    "ad_graph_sha256"=>bytes2hex(sha256(read(joinpath(root,"core","had_quadra.hpp")))),
    "factor_sha256"=>bytes2hex(sha256(read(joinpath(root,"core","laplace","sparse_huu_factorization.hpp")))),
    "native_runtime_sha256"=>bytes2hex(sha256(read(joinpath(root,"julia","native","runtime.hpp")))),
    "exact_evaluator_sha256"=>bytes2hex(sha256(read(joinpath(root,"include","quadra","stats","laplace.hpp")))),
    "julia_version"=>string(VERSION),"mixedmodels_version"=>string(Base.pkgversion(MixedModels)),
    "cpu"=>Sys.CPU_NAME,"os"=>string(Sys.KERNEL),"arch"=>string(Sys.ARCH),
    "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
    "hdot_workers"=>1,"repeats"=>repeats,"sizes"=>sizes,"criterion"=>"ML, REML=false",
    "measurement"=>"Fresh runtime/model construction plus complete fit; JIT and C++ compilation excluded; no covariance requested.",
    "initialization"=>"Quadra uses stated full initial vector; MixedModels uses its default profiling and starts.",
    "accuracy"=>"Assert NLL <1e-6 absolute difference; means <1e-6; SDs <1e-5 relative.",
    "scope"=>"Balanced Gaussian random-intercept model only; not a package-wide ranking.")
open(output*".toml","w") do io;TOML.print(io,metadata);end
println("Saved ",output)
