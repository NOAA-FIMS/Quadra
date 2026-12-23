# Independent Julia model checks for native connected-model fitted points.
using SHA, TOML, Printf
include("nonlinear_reference.jl")
input=isempty(ARGS) ? joinpath(pwd(),"build","julia-benchmarks","native_connected_suite.csv") : abspath(ARGS[1])
lines=readlines(input)
names=split(first(lines),',')
results=NamedTuple[]
for line in lines[2:end]
    isempty(line) && continue
    row=Dict(zip(names,split(line,',')))
    name=row["model"]=="connected" ? :many_fixed_connected : :many_fixed_fill
    c=nonlinear_case(name,parse(Int,row["nrandom"]))
    p=parse.(Float64,split(row["parameters"],';'))
    reference=nonlinear_reference(c,p)
    score=nonlinear_reference_gradient(c,p)
    difference=abs(reference.value-parse(Float64,row["objective"]))
    score_norm=norm(score,Inf)
    @assert difference<1e-7 "independent connected-model objective disagrees"
    @assert score_norm<2e-4 "independent connected-model fitted score is too large"
    push!(results,(;model=row["model"],nrandom=c.n,route=row["route"],objective_difference=difference,reference_score_norm=score_norm))
    @printf("Checked %s n=%d %s: objective difference %.3g, independent score %.3g\n",row["model"],c.n,row["route"],difference,score_norm)
end
isempty(results) && error("no connected fitted points found")
output=replace(input,r"\.csv$"=>"")*"_reference.csv"
open(output,"w") do io
    println(io,join(string.(keys(first(results))),','))
    for row in results;println(io,join(string.(values(row)),','));end
end
metadata=Dict("julia_version"=>string(VERSION),"cpu"=>Sys.CPU_NAME,
    "input_sha256"=>bytes2hex(sha256(read(input))),
    "reference_sha256"=>bytes2hex(sha256(read(joinpath(@__DIR__,"nonlinear_reference.jl")))),
    "checker_sha256"=>bytes2hex(sha256(read(@__FILE__))),
    "scope"=>"Independent dense Julia/ForwardDiff innovation model, mode/curvature and marginal values; central-difference marginal score at every native fitted point. Laplace approximation, not exact integration.")
open(output*".toml","w") do io;TOML.print(io,metadata);end
println("Saved ",output)
