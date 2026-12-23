# Constructor work and complete Julia-facing fits, using independent references.
using Quadra, LinearAlgebra, Printf, SHA, TOML
include("nonlinear_reference.jl")
include(joinpath(@__DIR__,"..","examples","cache.jl"))
using .QuadraExampleCache

function setup_case(c,repeats,initial_mode)
    initial=vcat(c.p,fill(initial_mode,c.n))
    model=compile_model(joinpath(@__DIR__,"nonlinear_models.hpp");
        nparameters=length(initial),data=c.data,cache_dir=example_cache_dir())
    function setup_sample()
        started=time_ns()
        runtime=LaplaceModel(model,initial;random=length(c.p)+1:length(initial),tolerance=1e-10)
        elapsed=(time_ns()-started)/1e6
        try
            d=diagnostics(runtime)
            (;elapsed,d,value=value(runtime,c.p),mode=random_mode(runtime))
        finally
            close(runtime)
        end
    end
    function fit_sample()
        started=time_ns()
        runtime=LaplaceModel(model,initial;random=length(c.p)+1:length(initial),tolerance=1e-10)
        try
            result=fit(runtime;tolerance=1e-5,max_iterations=300)
            elapsed=(time_ns()-started)/1e6
            @assert result.converged "setup benchmark fit failed: $(c.name), start=$initial_mode"
            value(runtime,result.parameters)
            @assert norm(ForwardDiff.gradient(u->nonlinear_joint(c,result.parameters,u),random_mode(runtime)),Inf)<1e-7
            (;elapsed,result)
        finally
            close(runtime)
        end
    end
    try
        setup_sample();fit_sample() # JIT/schema/solver warm-up excluded.
        setups=NamedTuple[];fits=NamedTuple[]
        for _ in 1:repeats
            GC.gc();push!(setups,setup_sample())
            GC.gc();push!(fits,fit_sample())
        end
        sort!(setups;by=x->x.elapsed);sort!(fits;by=x->x.elapsed)
        setup=setups[(repeats+1)÷2];sample=fits[(repeats+1)÷2];r=sample.result
        reference=nonlinear_reference(c,c.p)
        mode_error=maximum(abs.(setup.mode-reference.mode))
        @assert isapprox(setup.value,reference.value;atol=1e-7) && mode_error<1e-7
        @assert isapprox(r.objective,nonlinear_reference(c,r.parameters).value;atol=1e-7)
        score_norm=norm(nonlinear_reference_gradient(c,r.parameters),Inf)
        @assert score_norm<2e-4
        (;model=string(c.name),nrandom=c.n,nfixed=length(c.p),initial_mode,
          setup_ms=setup.elapsed,constructor_hessians=setup.d.inner_hessian_evaluations,
          constructor_scalar_trials=setup.d.inner_value_evaluations,
          constructor_rejections=setup.d.inner_rejected_value_trials,
          full_fit_ms=sample.elapsed,iterations=r.iterations,successful_repeats=count(x->x.result.converged,fits),
          timed_repeats=repeats,gradient_norm=r.gradient_norm,objective=r.objective,
          parameters=join(r.parameters,';'),initial_value=setup.value,initial_mode_max_error=mode_error,
          reference_score_norm=score_norm)
    finally
        close(model)
    end
end
n=isempty(ARGS) ? 80 : parse(Int,ARGS[1])
repeats=length(ARGS)>=2 ? parse(Int,ARGS[2]) : 7
output=length(ARGS)>=3 ? abspath(ARGS[3]) : joinpath(pwd(),"build","julia-benchmarks","runtime_setup.csv")
names=length(ARGS)>=4 ? Symbol.(split(ARGS[4],',')) : [:poisson,:binomial,:nonlinear_abundance,:many_fixed_fill]
n>=48 && repeats>0 || error("n>=48 and positive repeats required")
rows=[setup_case(nonlinear_case(name,n),repeats,start) for name in names for start in (0.,-5.)]
mkpath(dirname(output))
open(output,"w") do io
    println(io,join(string.(keys(first(rows))),','))
    for row in rows;println(io,join(string.(values(row)),','));end
end
metadata=Dict("julia_version"=>string(VERSION),"cpu"=>Sys.CPU_NAME,"nrandom"=>n,"repeats"=>repeats,
    "models"=>string.(names),"starts"=>[0.,-5.],"hdot_workers"=>1,
    "timing"=>"Separate fresh-runtime setup and complete fresh-runtime-plus-fit medians, after excluded warm-up. Compilation/JIT, closing, diagnostics reads and independent reference checks excluded. Setup counters describe the median setup sample, not the separately selected median full fit.",
    "counters"=>"Tracked constructor objective Hessian/scalar work; evaluator discovery is excluded from these counters but included in setup wall time.",
    "validation"=>"Every fit converged and actual joint mode score <1e-7. Independent Julia/ForwardDiff initial modes/values and median fitted objective/finite-difference marginal score checked. Laplace approximation, not exact integration.",
    "scope"=>"Julia-facing compiled mixed models. Does not include generic Julia callable/ForwardDiff fitting.")
root=normpath(joinpath(@__DIR__,"..",".."))
for path in ["julia/native/runtime.hpp","include/quadra/stats/laplace.hpp","core/laplace/random_effect_newton.hpp",
             "julia/benchmarks/nonlinear_models.hpp","julia/benchmarks/nonlinear_reference.jl","julia/benchmarks/runtime_setup.jl"]
    metadata[replace(path,'/'=>'_')*"_sha256"]=bytes2hex(sha256(read(joinpath(root,path))))
end
open(output*".toml","w") do io;TOML.print(io,metadata);end
for row in rows
    @printf("%s start=%g: setup %.3f ms, tracked Hessians %d; full fit %.3f ms\n",row.model,row.initial_mode,row.setup_ms,row.constructor_hessians,row.full_fit_ms)
end
println("Saved ",output)
