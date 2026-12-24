# Run from the repository root: julia --project=. julia/examples/swordfish/assessment.jl [options].
using Quadra, Libdl, SHA, TOML, LinearAlgebra, Printf, Dates

function run_swordfish(args=ARGS)
    root = normpath(joinpath(@__DIR__, "..", "..", ".."))
    case = joinpath(root, "examples", "NMFS", "pifsc_swordfish")
    options = Dict("--input" => joinpath(case, "build", "native", "swordfish.json"),
        "--output" => joinpath(root, "output", "swordfish-julia", Dates.format(now(), "yyyymmdd-HHMMSS")),
        "--python" => get(ENV, "PYTHON", "python3"), "--max-iterations" => "200",
        "--tolerance" => "1e-4", "--mode" => "fit", "--nparameters" => "84", "--start-offset" => "0",
        "--uncertainty" => "false")
    if "--help" in args
        println("Quadra.jl / PIFSC swordfish: ", join(sort!(collect(keys(options))), " VALUE "), " VALUE")
        println("--mode fit (default) or evaluate. Requires the local normalized native JSON input.")
        return
    end
    iseven(length(args)) || error("Options must be --key VALUE pairs; see --help")
    for i in 1:2:length(args)
        haskey(options, args[i]) || error("Unknown option $(args[i])")
        options[args[i]] = args[i+1]
    end
    input, output = abspath(options["--input"]), abspath(options["--output"])
    isfile(input) || error("Native input missing: $input. See julia/examples/swordfish/README.md")
    ispath(output) && error("Use a new output directory: $output")
    mode = options["--mode"]
    mode in ("fit", "evaluate") || error("--mode must be fit or evaluate")
    options["--uncertainty"] in ("true", "false") || error("--uncertainty must be true or false")
    uncertainty = options["--uncertainty"] == "true"
    uncertainty && mode != "fit" && error("Uncertainty requires --mode fit")
    tolerance = parse(Float64, options["--tolerance"])
    iterations = parse(Int, options["--max-iterations"])
    offset = parse(Float64, options["--start-offset"])
    isfinite(offset) || error("Start offset must be finite")
    isfinite(tolerance) && tolerance > 0 || error("Tolerance must be finite and positive")
    iterations >= 0 || error("Iteration limit must be nonnegative")
    bytes = read(input)
    data = Float64.(bytes)
    cache = joinpath(root, "output", "swordfish-julia", "native-cache")
    println("Compiling/loading the existing swordfish objective through Quadra.jl...")
    started = time()
    model = compile_model(joinpath(@__DIR__, "model.hpp");
        nparameters=parse(Int, options["--nparameters"]), data, cache_dir=cache,
        flags=["-I" * joinpath(case, "include")])
    try
        initial = zeros(model.nparameters)
        count = ccall(Libdl.dlsym(model.handle, :qsf_initial), Cint,
            (Ptr{Cdouble}, Cint, Ptr{Cdouble}, Cint), model.data, length(data), initial, length(initial))
        count == length(initial) || error(unsafe_string(ccall(Libdl.dlsym(model.handle, :qsf_error), Cstring, ())))
        names_pointer = ccall(Libdl.dlsym(model.handle, :qsf_names), Ptr{UInt8},
            (Ptr{Cdouble}, Cint), model.data, length(data))
        names_pointer == C_NULL && error("Cannot obtain native coordinate names")
        names = split(unsafe_string(names_pointer), '\n')
        @assert length(names) == count
        initial .+= offset .* sin.(collect(1:count))
        build_seconds = time() - started
        first = evaluate(model, initial; order=1)
        println("Coordinates: ", count, "; initial NLL: ", first.value,
            "; |gradient|∞: ", norm(first.gradient, Inf))
        started = time()
        result = mode == "fit" ? Quadra.fit(model, initial; tolerance,
            max_iterations=iterations, likelihood=false, parameter_names=names) : nothing
        result === nothing || result.converged || error("Fit failed: $(summary(result)); no assessment report published")
        parameters = result === nothing ? initial : result.parameters
        final = evaluate(model, parameters; order=1)
        fit_seconds = time() - started
        @assert isfinite(final.value) && all(isfinite, final.gradient)
        mode == "evaluate" || @assert norm(final.gradient, Inf) <= tolerance
        # A directional finite-difference check independently validates the Julia
        # bridge's coordinate ordering without constructing an 84x84 Hessian.
        direction = normalize(sin.(collect(1:count)))
        step = 1e-5
        numeric = (value(model, parameters + step*direction) - value(model, parameters - step*direction))/(2step)
        analytic = dot(final.gradient, direction)
        @assert isapprox(numeric, analytic; atol=2e-5, rtol=2e-3)
        mkpath(dirname(output))
        mkdir(output)
        write(joinpath(output, "model_input.json"), bytes)
        status = ccall(Libdl.dlsym(model.handle, :qsf_report), Cint,
            (Ptr{Cdouble}, Cint, Ptr{Cdouble}, Cint, Cstring),
            model.data, length(data), parameters, count, output)
        status == 0 || error(unsafe_string(ccall(Libdl.dlsym(model.handle, :qsf_error), Cstring, ())))
        uncertainty_started = time()
        if uncertainty
            println("Calculating fresh full covariance and pointwise 95% confidence bands...")
            flush(stdout)
            status = ccall(Libdl.dlsym(model.handle, :qsf_uncertainty), Cint,
                (Ptr{Cdouble}, Cint, Ptr{Cdouble}, Cint, Cdouble, Cstring),
                model.data, length(data), parameters, count, tolerance, output)
            status == 0 || error(unsafe_string(ccall(Libdl.dlsym(model.handle, :qsf_error), Cstring, ())))
        end
        uncertainty_seconds = uncertainty ? time()-uncertainty_started : 0.0
        revision = try strip(read(`git -C $root rev-parse HEAD`, String)) catch; "unavailable" end
        manifest = Dict("mode"=>mode, "converged"=>result !== nothing && result.converged,
            "target"=>"joint penalized likelihood; no Laplace integration",
            "initial_objective"=>first.value, "objective"=>final.value,
            "initial_gradient_norm_inf"=>norm(first.gradient, Inf), "start_offset"=>offset,
            "gradient_norm_inf"=>norm(final.gradient, Inf), "tolerance"=>tolerance,
            "iterations"=>result === nothing ? 0 : result.iterations,
            "nparameters"=>count, "julia_version"=>string(VERSION), "quadra_version"=>string(pkgversion(Quadra)),
            "git_revision"=>revision, "input_path"=>input, "input_sha256"=>bytes2hex(sha256(bytes)),
            "wrapper_sha256"=>bytes2hex(sha256(read(joinpath(@__DIR__, "model.hpp")))),
            "uncertainty_wrapper_sha256"=>bytes2hex(sha256(read(joinpath(@__DIR__, "uncertainty.hpp")))),
            "renderer_sha256"=>bytes2hex(sha256(read(joinpath(@__DIR__, "report.py")))),
            "native_library_sha256"=>bytes2hex(sha256(read(model.path))),
            "build_seconds"=>build_seconds, "fit_seconds"=>fit_seconds,
            "directional_gradient_ad"=>analytic, "directional_gradient_fd"=>numeric,
            "uncertainty_calculated"=>uncertainty, "uncertainty_seconds"=>uncertainty_seconds,
            "uncertainty"=>uncertainty ? "Pointwise 95% full correlated local parameter-confidence intervals" :
                "Not calculated; no confidence bands or status probabilities",
            "optimizer"=>result === nothing ? "none" : string(result.optimizer),
            "derivative_backend"=>"quadra_cpp")
        open(io->TOML.print(io, manifest), joinpath(output, "run.toml"), "w")
        open(joinpath(output, "objective_gradient.csv"), "w") do io
            println(io, "coordinate,name,value,gradient")
            for i in eachindex(parameters)
                println(io, i, ',', names[i], ',', parameters[i], ',', final.gradient[i])
            end
        end
        result === nothing || @printf("Converged: %s | %d iterations | NLL %.9f | gradient %.3g\n",
            result.converged, result.iterations, result.objective, result.gradient_norm)
        renderer = joinpath(@__DIR__, "report.py")
        run(`$(options["--python"]) $renderer $output`)
        println("Report: ", joinpath(output, "assessment.pdf"))
        return output
    finally
        close(model)
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && run_swordfish()
