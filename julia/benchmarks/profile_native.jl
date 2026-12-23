# Native fit phase profile. Run after tests, without other benchmark processes.
using Quadra, LinearAlgebra, Printf, TOML, SHA, ForwardDiff
include(joinpath(@__DIR__,"..","examples","cache.jl"))
using .QuadraExampleCache

function profile_case(n,repeats;quadratic=false,workers=1)
    header=joinpath(@__DIR__,"..","examples","suite","random_intercept.hpp")
    y=[1.2+0.3sin(0.13c)+0.1cos(j) for c in 1:n for j in 1:3]
    model=compile_model(header;nparameters=n+3,data=vcat(Float64(n),y),cache_dir=example_cache_dir())
    initial=vcat(1.0,log(0.3),log(0.5),zeros(n))
    function run()
        runtime=LaplaceModel(model,initial;random=4:n+3,hdot_workers=workers,quadratic_random=quadratic)
        try
            before=diagnostics(runtime)
            started=time_ns()
            result=fit(runtime;tolerance=1e-6,max_iterations=200)
            elapsed=(time_ns()-started)/1e6
            after=diagnostics(runtime)
            @assert result.converged
            @assert after.gradient_symbolic_analyses==1
            @assert after.gradient_numeric_factorizations==after.gradient_evaluations
            @assert after.runtime_rebuilds==0
            @assert after.mixed_evaluations-before.mixed_evaluations ==
                    after.gradient_evaluations-before.gradient_evaluations
            # Independent balanced random-intercept ML estimates.
            means=[sum(y[(c-1)*3+1:c*3])/3 for c in 1:n]
            mu=sum(means)/n
            sigma2=sum((y[(c-1)*3+j]-means[c])^2 for c in 1:n for j in 1:3)/(2n)
            tau2=sum((means .- mu).^2)/n-sigma2/3
            @assert isapprox(result.parameters,[mu,log(sigma2)/2,log(tau2)/2];atol=1e-6)
            within=sum((y[(c-1)*3+j]-means[c])^2 for c in 1:n for j in 1:3)
            reference=θ->begin
                s2,t2=exp(2θ[2]),exp(2θ[3])
                d=s2+3t2
                (3n*log(2π)+2n*log(s2)+n*log(d)+within/s2+
                    3sum((means .- θ[1]).^2)/d)/2
            end
            @assert isapprox(result.objective,reference(result.parameters);atol=1e-8)
            @assert norm(ForwardDiff.gradient(reference,result.parameters),Inf)<=1e-6
            delta=map(-,after.cumulative_timings,before.cumulative_timings)
            return (;nrandom=n,quadratic_random=quadratic,requested_workers=workers,hdot_workers=after.hdot_workers,fit_ms=elapsed,iterations=result.iterations,
                values=after.value_evaluations-before.value_evaluations,
                gradients=after.gradient_evaluations-before.gradient_evaluations,
                symbolic_analyses=after.gradient_symbolic_analyses-before.gradient_symbolic_analyses,
                mixed_evaluations=after.mixed_evaluations-before.mixed_evaluations,
                numeric_factorizations=after.gradient_numeric_factorizations-before.gradient_numeric_factorizations,
                objective_ms=delta.objective_ms,gradient_ms=delta.gradient_ms,
                factorization_ms=delta.factorization_ms,sensitivity_ms=delta.sensitivity_ms,
                hdot_ms=delta.hdot_ms,trace_ms=delta.trace_ms,
                factorization_percent=100delta.factorization_ms/elapsed,
                gradient_norm=result.gradient_norm)
        finally
            close(runtime)
        end
    end
    try
        run() # JIT excluded.
        samples=NamedTuple[]
        for _ in 1:repeats
            GC.gc()
            push!(samples,run())
        end
        sort!(samples;by=x->x.fit_ms)
        return samples[(length(samples)+1)÷2]
    finally
        close(model)
    end
end
sizes=isempty(ARGS) ? [100,1000] : parse.(Int,split(ARGS[1],','))
repeats=length(ARGS)>=2 ? parse(Int,ARGS[2]) : 3
all(>(1),sizes) && repeats>0 || error("sizes must exceed one and repeats must be positive")
output=length(ARGS)>=3 ? abspath(ARGS[3]) : joinpath(pwd(),"build","julia-benchmarks","native_profile.csv")
mkpath(dirname(output))
rows=[profile_case(n,repeats;quadratic,workers) for n in sizes for (quadratic,workers) in [(false,1),(true,1),(true,2),(true,0)]]
open(output,"w") do io
    println(io,join(string.(keys(first(rows))),','))
    for row in rows; println(io,join(string.(values(row)),','));end
end
root=normpath(joinpath(@__DIR__,"..",".."))
metadata=Dict("julia_version"=>string(VERSION),"cpu"=>Sys.CPU_NAME,
    "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
    "configurations"=>["general/1", "quadratic/1", "quadratic/2", "quadratic/auto"],"repeats"=>repeats,"sizes"=>sizes,
    "measurement"=>"Median fit wall time and corresponding phase totals; compilation, runtime construction and JIT excluded.",
    "phase_note"=>"Factorization/sensitivity/Hdot/trace are contained in gradient_ms, not additional costs. Other native and FFI overhead is included in fit_ms.",
    "scope"=>"Balanced Gaussian random intercept; phase timers exclude evaluator discovery and runtime construction.")
for (name,path) in [("ad_graph","core/had_quadra.hpp"),("factor","core/laplace/sparse_huu_factorization.hpp"),
                    ("runtime","julia/native/runtime.hpp"),("exact_evaluator","include/quadra/stats/laplace.hpp")]
    metadata[name*"_sha256"]=bytes2hex(sha256(read(joinpath(root,path))))
end
open(output*".toml","w") do io;TOML.print(io,metadata);end
for row in rows
    @printf("n=%d quadratic=%s workers=%d fit %.3f ms; objective %.3f; gradient %.3f; factorization %.3f (%.1f%%); symbolic %d / numeric %d\n",
        row.nrandom,string(row.quadratic_random),row.hdot_workers,row.fit_ms,row.objective_ms,row.gradient_ms,row.factorization_ms,
        row.factorization_percent,row.symbolic_analyses,row.numeric_factorizations)
end
println("Saved ",output)
