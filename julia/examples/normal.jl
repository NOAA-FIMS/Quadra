using Quadra

model = compile_model(joinpath(@__DIR__, "normal.hpp"); nparameters=2)
try
    println(evaluate(model, [1.0, log(0.5)]))
finally
    close(model)
end
