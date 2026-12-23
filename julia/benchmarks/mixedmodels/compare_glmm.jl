# Matched Laplace ML GLMMs. Requires the optional MixedModels benchmark environment.
using Quadra, LinearAlgebra, Printf, TOML, SHA
import MixedModels
using MixedModels: @formula
include(joinpath(@__DIR__,"..","..","examples","cache.jl"))
using .QuadraExampleCache

function measure_glmm(f,repeats)
    warm=f();warm.cleanup() # exclude JIT/schema/solver warm-up
    samples=NamedTuple[]
    for _ in 1:repeats
        GC.gc()
        started=time_ns();pending=f();elapsed=(time_ns()-started)/1e6
        try
            push!(samples,(;elapsed,result=pending.result))
        finally
            pending.cleanup()
        end
    end
    sort!(samples;by=x->x.elapsed)
    samples[(length(samples)+1)÷2]
end
function compare_glmm(name,n,repeats)
    family=name==:poisson ? 0 : 1
    y=family==0 ? Float64[2+mod(7i,17) for i in 1:n] : Float64[2+mod(5i,17) for i in 1:n]
    initial=vcat(family==0 ? log(sum(y)/n) : .1,log(.7),zeros(n))
    model=compile_model(joinpath(@__DIR__,"..","nonlinear_models.hpp");
        nparameters=n+2,data=vcat(Float64(family),n,1.,0.,y),cache_dir=example_cache_dir())
    formula=@formula(y~1+(1|group))
    table=(;y=family==0 ? y : y./20,group=string.(1:n))
    distribution=family==0 ? MixedModels.Poisson() : MixedModels.Binomial()
    weights=fill(family==0 ? 1. : 20.,n)
    quadra_fit=()->begin
        runtime=LaplaceModel(model,initial;random=3:n+2,tolerance=1e-10,hdot_workers=1)
        try
            r=fit(runtime;tolerance=1e-5,max_iterations=300)
            @assert r.converged
            result=(;objective=r.objective,beta=r.parameters[1],sd=exp(r.parameters[2]),
              gradient_norm=r.gradient_norm,iterations=r.iterations,
              trace_workspace_bytes=diagnostics(runtime).trace_workspace_bytes)
            (;result,cleanup=()->close(runtime))
        catch
            close(runtime);rethrow()
        end
    end
    mixed_fit=()->begin
        m=MixedModels.GeneralizedLinearMixedModel(formula,table,distribution;wts=weights)
        m.optsum.ftol_abs=1e-10;m.optsum.ftol_rel=1e-12
        MixedModels.fit!(m;fast=false,nAGQ=1,progress=false)
        @assert m.optsum.returnvalue in (:SUCCESS,:STOPVAL_REACHED,:FTOL_REACHED,:XTOL_REACHED) "MixedModels optimizer did not report success"
        result=(;objective=-MixedModels.loglikelihood(m),beta=only(MixedModels.fixef(m)),
          sd=only(m.θ),evaluations=m.optsum.feval,optimizer=m.optsum.optimizer,
          backend=m.optsum.backend,status=m.optsum.returnvalue)
        (;result,cleanup=()->nothing)
    end
    try
        q=measure_glmm(quadra_fit,repeats);m=measure_glmm(mixed_fit,repeats)
        @assert abs(q.result.objective-m.result.objective)<1e-6 "Laplace likelihoods do not match"
        @assert isapprox(q.result.beta,m.result.beta;atol=1e-4) "fixed estimates do not match"
        @assert isapprox(q.result.sd,m.result.sd;rtol=1e-4) "random SD estimates do not match"
        return (;model=string(name),nrandom=n,nobs=n,quadra_ms=q.elapsed,mixedmodels_ms=m.elapsed,
            quadra_over_mixedmodels_time=q.elapsed/m.elapsed,
            nll_difference=abs(q.result.objective-m.result.objective),
            beta_difference=abs(q.result.beta-m.result.beta),sd_difference=abs(q.result.sd-m.result.sd),
            quadra_gradient_norm=q.result.gradient_norm,quadra_iterations=q.result.iterations,
            quadra_trace_workspace_bytes=q.result.trace_workspace_bytes,
            mixedmodels_evaluations=m.result.evaluations,mixedmodels_optimizer=m.result.optimizer,
            mixedmodels_backend=m.result.backend,mixedmodels_status=m.result.status)
    finally
        close(model)
    end
end
sizes=isempty(ARGS) ? [80,200] : parse.(Int,split(ARGS[1],','))
repeats=length(ARGS)>=2 ? parse(Int,ARGS[2]) : 5
all(>(1),sizes) && repeats>0 || error("sizes must exceed one and repeats must be positive")
output=length(ARGS)>=3 ? abspath(ARGS[3]) : joinpath(pwd(),"build","julia-benchmarks","mixedmodels_glmm.csv")
mkpath(dirname(output))
rows=[compare_glmm(name,n,repeats) for name in [:poisson,:binomial] for n in sizes]
open(output,"w") do io
    println(io,join(string.(keys(first(rows))),','))
    for row in rows;println(io,join(string.(values(row)),','));end
end
root=normpath(joinpath(@__DIR__,"..","..",".."))
metadata=Dict("julia_version"=>string(VERSION),"quadra_version"=>string(Base.pkgversion(Quadra)),
    "mixedmodels_version"=>string(Base.pkgversion(MixedModels)),"cpu"=>Sys.CPU_NAME,
    "os"=>string(Sys.KERNEL),"arch"=>string(Sys.ARCH),"julia_threads"=>Threads.nthreads(),
    "blas_threads"=>BLAS.get_num_threads(),"hdot_workers"=>1,"sizes"=>sizes,"repeats"=>repeats,
    "criterion"=>"Marginal Laplace ML; MixedModels fast=false, nAGQ=1. Binomial counts are proportions with trial weights 20.",
    "measurement"=>"Median fresh runtime/model construction plus complete fit; excludes C++ compilation, JIT warm-up, closing and covariance. Numeric result extraction and accuracy status checks are included.",
    "initialization"=>"Quadra intercept log(mean count) for Poisson or 0.1 for binomial, random SD .7, zero modes; MixedModels default starts.",
    "stopping"=>"Quadra exact-gradient infinity norm <=1e-5, inner mode tol 1e-10, max 300; MixedModels objective ftol_abs=1e-10, ftol_rel=1e-12.",
    "agreement"=>"NLL <1e-6 absolute; intercept <1e-4 absolute; random SD <1e-4 relative.",
    "scope"=>"Independent scalar random intercept, one count observation per group. Different optimizer/parameterization/start rules are explicit; not a package-wide ranking.")
for path in ["julia/native/runtime.hpp","core/had_quadra.hpp","include/quadra/stats/laplace.hpp",
             "core/laplace/reverse_hessian_trace_contraction.hpp","core/laplace/reusable_total_hdot_tape.hpp",
             "core/laplace/sparse_huu_factorization.hpp","julia/benchmarks/nonlinear_models.hpp"]
    metadata[replace(path,'/'=>'_')*"_sha256"]=bytes2hex(sha256(read(joinpath(root,path))))
end
open(output*".toml","w") do io;TOML.print(io,metadata);end
for row in rows
    @printf("%s n=%d: Quadra %.3f ms; MixedModels %.3f ms; time ratio %.3f; NLL difference %.3g\n",
        row.model,row.nrandom,row.quadra_ms,row.mixedmodels_ms,row.quadra_over_mixedmodels_time,row.nll_difference)
end
println("Saved ",output)
