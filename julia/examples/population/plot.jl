using Plots
include(joinpath(@__DIR__, "..", "population_fit.jl"))

example = run_population_fit()
figure = plot(example.ages, example.predicted;
              label="Fitted abundance (median)", linewidth=2,
              xlabel="Age", ylabel="Abundance", yscale=:log10,
              title="Population survival: total mortality and recruitment")
scatter!(figure, example.ages, example.observed; label="Observed", markersize=5)
plot!(figure, example.ages, abundance(example.truth); label="Generating curve", linestyle=:dash)
output = isempty(ARGS) ? joinpath(pwd(), "build", "julia-population", "population_fit.png") : abspath(ARGS[1])
mkpath(dirname(output))
savefig(figure, output)
println("Saved plot to ", output)
