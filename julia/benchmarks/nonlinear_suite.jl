# General nonlinear native workloads, matched screening on/off and independent AD references.
using Quadra, LinearAlgebra, Printf, SHA, TOML
include("nonlinear_reference.jl")
include(joinpath(@__DIR__,"..","examples","cache.jl"))
using .QuadraExampleCache

function work_delta(a,b)
    (;inner_hessians=b.inner_hessian_evaluations-a.inner_hessian_evaluations,
      scalar_trials=b.inner_value_evaluations-a.inner_value_evaluations,
      scalar_rejections=b.inner_rejected_value_trials-a.inner_rejected_value_trials)
end
function evaluate_case(model,c,enabled,difficult,repeats)
    p=copy(c.p);difficult && (p[end]=log(2.))
    mode=fill(difficult ? -5. : 0.,c.n)
    runtime=LaplaceModel(model,vcat(p,mode);random=length(p)+1:length(p)+c.n,
                         primal_backtracking=enabled)
    g=similar(p)
    function run(point)
        difficult && reset!(runtime;random_initial=mode)
        value_gradient!(g,runtime,point)
    end
    try
        reference=nonlinear_reference(c,p)
        gref=nonlinear_reference_gradient(c,p)
        @assert isapprox(value_gradient!(g,runtime,p),reference.value;atol=1e-7)
        @assert isapprox(g,gref;atol=2e-4,rtol=2e-5)
        @assert norm(ForwardDiff.gradient(u->nonlinear_joint(c,p,u),random_mode(runtime)),Inf)<1e-7
        points=[p.+0.001sin(k).*(1 .+0.1collect(eachindex(p))) for k in 1:5]
        run(p.+0.00345) # excluded warm-up, different from first timed point
        before=diagnostics(runtime)
        samples=Float64[]
        GC.gc()
        for _ in 1:repeats
            started=time_ns()
            for point in points;run(point);end
            push!(samples,(time_ns()-started)/1e6/length(points))
        end
        after=diagnostics(runtime)
        difficult && reset!(runtime;random_initial=mode)
        allocation_point=p.+0.002345
        allocated=@allocated value_gradient!(g,runtime,allocation_point)
        sort!(samples)
        work=work_delta(before,after)
        return (;model=string(c.name),nrandom=c.n,nfixed=length(p),backend=string(after.backend),trace_workspace_bytes=after.trace_workspace_bytes,screening=enabled,
            workload=difficult ? "difficult_evaluate" : "warm_evaluate",
            milliseconds=samples[(length(samples)+1)÷2],calls=5repeats,
            setup_ms=0.,iterations=0,converged=true,successful_repeats=repeats,timed_repeats=repeats,gradient_norm=norm(g,Inf),reference_gradient_norm=NaN,parameters=join(allocation_point,';'),
            objective=value(runtime,allocation_point),work...,
            objective_ms=after.cumulative_timings.objective_ms-before.cumulative_timings.objective_ms,
            gradient_ms=after.cumulative_timings.gradient_ms-before.cumulative_timings.gradient_ms,
            julia_allocated_bytes=allocated,process_highwater_rss_bytes=Sys.maxrss(),
            message="Fixed-point references passed; no outer optimization")
    finally
        close(runtime)
    end
end
function fit_case(model,c,enabled,repeats)
    initial=vcat(c.p,zeros(c.n))
    function run()
        started=time_ns()
        runtime=LaplaceModel(model,initial;random=length(c.p)+1:length(initial),
                             tolerance=1e-10,primal_backtracking=enabled)
        setup_ms=(time_ns()-started)/1e6
        try
            result=fit(runtime;tolerance=1e-5,max_iterations=300)
            elapsed=(time_ns()-started)/1e6
            d=diagnostics(runtime)
            value(runtime,result.parameters) # restore reported point after any failed line search
            actual_mode_gradient=norm(ForwardDiff.gradient(u->nonlinear_joint(c,result.parameters,u),random_mode(runtime)),Inf)
            @assert actual_mode_gradient<1e-7
            return (;elapsed,setup_ms,result,d)
        finally
            close(runtime)
        end
    end
    run() # JIT/solver warm-up excluded
    samples=NamedTuple[]
    for _ in 1:repeats
        GC.gc();push!(samples,run())
    end
    sort!(samples;by=x->x.elapsed)
    sample=samples[(length(samples)+1)÷2]
    r,d=sample.result,sample.d
    reference=nonlinear_reference(c,r.parameters)
    reference_score=nonlinear_reference_gradient(c,r.parameters)
    @assert isapprox(r.objective,reference.value;atol=1e-7)
    reference_norm=norm(reference_score,Inf)
    @assert !r.converged || reference_norm<2e-4 "fit convergence disagrees with independent score"
    row=(;model=string(c.name),nrandom=c.n,nfixed=length(c.p),backend=string(d.backend),trace_workspace_bytes=d.trace_workspace_bytes,screening=enabled,
        workload="full_fit",milliseconds=sample.elapsed,calls=1,setup_ms=sample.setup_ms,
        iterations=r.iterations,converged=r.converged,successful_repeats=count(x->x.result.converged,samples),timed_repeats=repeats,gradient_norm=r.gradient_norm,reference_gradient_norm=reference_norm,parameters=join(r.parameters,';'),
        objective=r.objective,inner_hessians=d.inner_hessian_evaluations,
        scalar_trials=d.inner_value_evaluations,scalar_rejections=d.inner_rejected_value_trials,
        objective_ms=d.cumulative_timings.objective_ms,gradient_ms=d.cumulative_timings.gradient_ms,
        julia_allocated_bytes=-1,process_highwater_rss_bytes=Sys.maxrss(),message=r.message)
    return (;row,parameters=r.parameters)
end
function run_case(c,repeats)
    header=joinpath(@__DIR__,"nonlinear_models.hpp")
    model=compile_model(header;nparameters=length(c.p)+c.n,data=c.data,cache_dir=example_cache_dir())
    rows=NamedTuple[]
    try
        for difficult in [false,true],enabled in [false,true]
            push!(rows,evaluate_case(model,c,enabled,difficult,repeats))
        end
        before=fit_case(model,c,false,repeats)
        after=fit_case(model,c,true,repeats)
        @assert !before.row.converged || after.row.converged "screening lost convergence"
        @assert after.row.successful_repeats>=before.row.successful_repeats "screening lost successful fit repeats"
        if before.row.converged && after.row.converged
            @assert isapprox(before.row.objective,after.row.objective;atol=1e-6,rtol=1e-9)
            @assert isapprox(before.parameters,after.parameters;atol=2e-4,rtol=2e-4)
        end
        append!(rows,[before.row,after.row])
        return rows
    finally
        close(model)
    end
end
n=isempty(ARGS) ? 80 : parse(Int,ARGS[1])
repeats=length(ARGS)>=2 ? parse(Int,ARGS[2]) : 3
n>=24 && repeats>0 || error("n must be at least 24 and repeats positive")
output=length(ARGS)>=3 ? abspath(ARGS[3]) : joinpath(pwd(),"build","julia-benchmarks","nonlinear_suite.csv")
names=[:poisson,:binomial,:nonlinear_abundance,:poisson_ar1,:poisson_sparse,:poisson_sparse_wide,:many_fixed,:many_fixed_sparse,:many_fixed_connected,:many_fixed_fill]
length(ARGS)>=4 && (names=Symbol.(split(ARGS[4],',')))
mkpath(dirname(output))
rows=NamedTuple[]
for name in names
    append!(rows,run_case(nonlinear_case(name,n),repeats))
    println("Checked ",name)
end
csv(x)=x isa AbstractString ? "\""*replace(x,"\""=>"\"\"")*"\"" : string(x)
open(output,"w") do io
    println(io,join(string.(keys(first(rows))),','))
    for row in rows;println(io,join(csv.(values(row)),','));end
end
root=normpath(joinpath(@__DIR__,"..",".."))
compiler=get(ENV,"CXX","c++")
metadata=Dict("julia_version"=>string(VERSION),"quadra_version"=>string(Base.pkgversion(Quadra)),
    "compiler"=>first(split(read(`$compiler --version`,String),'\n')),
    "cpu"=>Sys.CPU_NAME,"os"=>string(Sys.KERNEL),"arch"=>string(Sys.ARCH),
    "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),"hdot_workers"=>1,
    "repeats"=>repeats,"nrandom"=>n,"models"=>string.(names),
    "accuracy"=>"Independent dense ForwardDiff modes/Hessians and finite-difference marginal gradients before timing; actual joint mode gradients and independent marginal scores after fits.",
    "timing"=>"Evaluation medians per changing point; difficult mode resets included. Full fit includes runtime creation but excludes compilation/JIT/close and post-fit reference checking.",
    "trace_memory"=>"trace_workspace_bytes reports currently retained direct-contraction buffers/input handles/trace terms, summed across native workers; not total engine memory.",
    "memory"=>"In-place call Julia allocations only, reset excluded; -1 means not measured for full fits. RSS is whole-process high-water bytes, includes Julia JIT and independent references; not per-model native heap or a paired memory improvement.",
    "counters"=>"Evaluation counters sum all timed calls. Fit counters include tracked constructor objective, exclude evaluator discovery. objective_ms is the complete objective/mode/logdet phase, not mode solve alone.",
    "repeats_note"=>"Full-fit successful_repeats counts all timed fits; the remaining fit statistics describe the median-time sample.",
    "convergence"=>"Exact marginal gradient infinity norm <=1e-5; 300 outer iterations; no covariance. Nonconverged fits are recorded, not ranked as successful speedups.")
for path in ["julia/benchmarks/nonlinear_models.hpp","julia/native/runtime.hpp","core/laplace/random_effect_newton.hpp","include/quadra/stats/laplace.hpp",
             "core/had_quadra.hpp","core/laplace/reusable_random_effect_tape.hpp",
             "core/laplace/reverse_hessian_trace_contraction.hpp","core/laplace/reusable_total_hdot_tape.hpp",
             "core/laplace/sparse_huu_factorization.hpp","core/laplace/laplace_trace_adjoint.hpp",
             "core/laplace/had_quadra_replay_reuse_lazy_implicit_hdot_provider.hpp","julia/benchmarks/nonlinear_reference.jl","julia/benchmarks/nonlinear_suite.jl"]
    metadata[replace(path,'/'=>'_')*"_sha256"]=bytes2hex(sha256(read(joinpath(root,path))))
end
open(output*".toml","w") do io;TOML.print(io,metadata);end
for row in rows
    @printf("%-20s %-20s screen=%s %.3f ms; H=%d scalar rejects=%d converged=%s\n",
        row.model,row.workload,string(row.screening),row.milliseconds,row.inner_hessians,
        row.scalar_rejections,string(row.converged))
end
println("Saved ",output)
