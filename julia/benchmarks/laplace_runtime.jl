# Fixed-theta bridge benchmark. No claims about other packages' performance.
# julia --project=. julia/benchmarks/laplace_runtime.jl 100,1000 8 [output.csv]
using Quadra, LinearAlgebra, Printf, SHA, TOML
include(joinpath(@__DIR__,"..","examples","cache.jl"))
using .QuadraExampleCache

function numerical_gradient!(g,f,p)
    for j in eachindex(p)
        h=cbrt(eps(Float64))*max(1.0,abs(p[j]))
        plus,minus=copy(p),copy(p)
        plus[j]+=h; minus[j]-=h
        g[j]=(f(plus)-f(minus))/(2h)
    end
    g
end
function median_ms(f,points,repeats)
    samples=Float64[]
    f(points[1]) # Warm Julia specialization; timings exclude this call.
    GC.gc()
    for _ in 1:repeats
        started=time_ns()
        for point in points; f(point); end
        push!(samples,(time_ns()-started)/1e6/length(points))
    end
    sort!(samples)
    return samples[(length(samples)+1)÷2]
end

function benchmark_case(kernel,n,repeats)
    if kernel=="diagonal"
        header=joinpath(@__DIR__,"..","examples","suite","random_intercept.hpp")
        y=[1.2+0.3sin(0.13c)+0.1cos(j) for c in 1:n for j in 1:3]
        data=vcat(Float64(n),y)
        p=[1.0,log(0.3),log(0.5)]
    else
        header=joinpath(@__DIR__,"gaussian_chain.hpp")
        data=vcat(Float64(n),1.0,[0.4sin(0.03i)+0.1cos(0.1i) for i in 1:n])
        p=[log(0.4),log(0.3)]
    end
    nf=length(p)
    initial=vcat(p,zeros(n))
    random=nf+1:nf+n
    started=time_ns()
    model=compile_model(header;nparameters=nf+n,data,cache_dir=example_cache_dir())
    build_ms=(time_ns()-started)/1e6 # May be a compilation-cache hit, stated in metadata.
    runtime=nothing
    try
        started=time_ns()
        runtime=LaplaceModel(model,initial;random,hdot_workers=1)
        setup_ms=(time_ns()-started)/1e6
        g=zeros(nf)
        started=time_ns()
        value_gradient!(g,runtime,p)
        first_exact_ms=(time_ns()-started)/1e6
        exact_gradient=copy(g)
        old_value=θ->laplace(model,vcat(θ,zeros(n));random).value
        persistent_value=θ->value(runtime,θ)
        numerical=zeros(nf)
        numerical_gradient!(numerical,old_value,p)
        @assert isapprox(g,numerical;rtol=1e-4,atol=1e-5) "gradient mismatch"
        @assert isapprox(value(runtime,p),old_value(p);rtol=1e-10,atol=1e-8) "objective mismatch"
        points=[p .+ (0.001sin(k)).*[1.0+0.1j for j in 1:nf] for k in 1:5]
        native=θ->value_gradient!(g,runtime,θ)
        reused_fd=θ->numerical_gradient!(numerical,persistent_value,θ)
        old_fd=θ->numerical_gradient!(numerical,old_value,θ)
        native_ms=median_ms(native,points,repeats)
        reused_ms=median_ms(reused_fd,points,repeats)
        old_ms=median_ms(old_fd,points,repeats)
        # Changing theta ensures this is real evaluation work, not a memoized hit.
        allocation_point=p .+ 0.002123
        allocated=@allocated value_gradient!(g,runtime,allocation_point)
        d=diagnostics(runtime)
        @assert d.objective_tape_rebuilds==0 && d.hdot_tape_rebuilds==0
        @assert d.runtime_rebuilds==0
        @assert d.gradient_symbolic_analyses==1
        @assert d.gradient_numeric_factorizations==d.gradient_evaluations
        @assert d.backend==Symbol(kernel)
        return (;kernel,nrandom=n,nfixed=nf,build_ms,setup_ms,first_exact_ms,
                 exact_ms=native_ms,persistent_fd_ms=reused_ms,stateless_fd_ms=old_ms,
                 speedup_vs_stateless=old_ms/native_ms,julia_allocated_bytes=allocated,
                 hessian_nnz=d.hessian_nnz,backend=d.backend,hdot_workers=d.hdot_workers,
                 objective_tape_rebuilds=d.objective_tape_rebuilds,
                 hdot_tape_rebuilds=d.hdot_tape_rebuilds,
                 gradient_symbolic_analyses=d.gradient_symbolic_analyses,
                 gradient_numeric_factorizations=d.gradient_numeric_factorizations,
                 gradient_max_abs_error=maximum(abs.(exact_gradient-numerical_gradient!(numerical,old_value,p))))
    finally
        runtime===nothing || close(runtime)
        close(model)
    end
end

sizes=isempty(ARGS) ? [100,1000] : parse.(Int,split(ARGS[1],','))
repeats=length(ARGS)>=2 ? parse(Int,ARGS[2]) : 8
all(>(0),sizes) && repeats>0 || error("sizes and repeats must be positive")
output=length(ARGS)>=3 ? abspath(ARGS[3]) : joinpath(pwd(),"build","julia-benchmarks","laplace_runtime.csv")
mkpath(dirname(output))
rows=NamedTuple[]
for kernel in ["diagonal","tridiagonal"], n in sizes
    row=benchmark_case(kernel,n,repeats)
    push!(rows,row)
    @printf("%s n=%d: exact %.4f ms; old FD %.4f ms; %.2fx; Julia allocations %d bytes\n",
            kernel,n,row.exact_ms,row.stateless_fd_ms,row.speedup_vs_stateless,row.julia_allocated_bytes)
end
open(output,"w") do io
    println(io,join(string.(keys(first(rows))),','))
    for row in rows; println(io,join(string.(values(row)),',')); end
end
root=normpath(joinpath(@__DIR__,"..",".."))
metadata=Dict("julia_version"=>string(VERSION),"cpu"=>Sys.CPU_NAME,"arch"=>string(Sys.ARCH),
    "os"=>string(Sys.KERNEL),"julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
    "repeats"=>repeats,"sizes"=>sizes,"hdot_workers"=>1,
    "build_note"=>"Build timings may use the native compilation cache. No compilation/setup is in warm timings.",
    "allocation_note"=>"Julia allocations only; native allocation/RSS is not measured.",
    "scope"=>"Own bridge comparison only; no external-package ranking.",
    "ad_graph_sha256"=>bytes2hex(sha256(read(joinpath(root,"core","had_quadra.hpp")))),
    "factor_sha256"=>bytes2hex(sha256(read(joinpath(root,"core","laplace","sparse_huu_factorization.hpp")))),
    "native_runtime_sha256"=>bytes2hex(sha256(read(joinpath(root,"julia","native","runtime.hpp")))),
    "exact_evaluator_sha256"=>bytes2hex(sha256(read(joinpath(root,"include","quadra","stats","laplace.hpp")))))
open(output*".toml","w") do io; TOML.print(io,metadata); end
println("Saved ",output)
