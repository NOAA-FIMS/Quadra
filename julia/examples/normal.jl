using Quadra
include("cache.jl")
using .QuadraExampleCache

model = compile_model(joinpath(@__DIR__, "normal.hpp"); nparameters=2,
                      cache_dir=example_cache_dir())
try
    println(evaluate(model, [1.0, log(0.5)]))
finally
    close(model)
end
