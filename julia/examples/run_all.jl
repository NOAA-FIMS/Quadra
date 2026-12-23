# Run from the repository root:
# julia --project=. julia/examples/run_all.jl [example_name ...]
using Test

const EXAMPLE_NAMES = ["normal_fit", "linear_regression", "poisson_regression",
                       "logistic_regression", "random_intercept", "local_level",
                       "poisson_random_effect", "population_fit", "recruitment_deviations"]
for name in EXAMPLE_NAMES
    directory = name == "population_fit" ? (@__DIR__) : joinpath(@__DIR__, "suite")
    include(joinpath(directory, name * ".jl"))
end

function run_examples(names=EXAMPLE_NAMES)
    unknown = setdiff(names, EXAMPLE_NAMES)
    isempty(unknown) || error("Unknown examples: $(join(unknown, ", ")). Available: $(join(EXAMPLE_NAMES, ", "))")
    @testset "Quadra.jl example suite" begin
        for name in names
            getfield(@__MODULE__, Symbol("run_", name))()
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_examples(isempty(ARGS) ? EXAMPLE_NAMES : ARGS)
end
