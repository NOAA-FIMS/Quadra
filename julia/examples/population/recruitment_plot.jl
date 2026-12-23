using Plots
include(joinpath(@__DIR__, "..", "suite", "recruitment_deviations.jl"))

example = run_recruitment_deviations()
recruitment_plot = plot(example.years, example.true_recruitment;
                       label="Generating recruitment", linestyle=:dash, color=:gray,
                       linewidth=2, xlabel="Year class", ylabel="Recruitment",
                       title="Recruitment by cohort", xticks=example.years, legend=:topright)
scatter!(recruitment_plot, example.years, example.recruitment;
         yerror=(example.recruitment-example.lower, example.upper-example.recruitment),
         label="Conditional mean and 95% interval", color=:darkorange, markersize=4)

deviation_plot = plot(example.years, example.true_deviations;
                      label="Generating deviation", linestyle=:dash, color=:gray,
                      linewidth=2, xlabel="Year class", ylabel="Log recruitment deviation",
                      title="Random effects shrink toward zero", xticks=example.years, legend=:topright)
scatter!(deviation_plot, example.years, example.raw_deviations;
         label="Unshrunk estimate", marker=:xcross, color=:steelblue)
scatter!(deviation_plot, example.years, example.deviations;
         yerror=fill(1.96 * example.conditional_sd, length(example.years)),
         label="Conditional mode and 95% interval", color=:darkorange, markersize=4)
hline!(deviation_plot, [0.0]; label="", linestyle=:dot, color=:black)
figure = plot(recruitment_plot, deviation_plot; layout=(2,1), size=(950,800),
              plot_title="Recruitment deviations: native Quadra Laplace fit")
output = isempty(ARGS) ? joinpath(pwd(), "build", "julia-population", "recruitment_deviations.png") : abspath(ARGS[1])
mkpath(dirname(output))
savefig(figure, output)
println("Saved plot to ", output)
println("Intervals condition on the estimated fixed parameters; they exclude hyperparameter uncertainty.")
