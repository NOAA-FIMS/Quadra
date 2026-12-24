# One-command recipient entry point; works independently of the current folder.
# Julia, Python 3.11+ and a C++17 compiler must already be installed.
using Pkg, SHA

function launch_swordfish(args=ARGS)
    root = normpath(joinpath(@__DIR__, "..", "..", ".."))
    if "--help" in args
        println("Usage: julia julia/examples/swordfish/run.jl [--option VALUE ...]")
        println("Sets up the local Julia project and an isolated Python rendering environment.")
        println("Defaults: fit with uncertainty=true and start-offset=0.000001.")
        println("Overrides: --input PATH --output NEW_FOLDER --uncertainty false --start-offset 0")
        println("Use --python PATH for an already prepared rendering environment.")
        println("See julia/examples/swordfish/QUICKSTART.md for prerequisites and troubleshooting.")
        return
    end
    iseven(length(args)) || error("Options must be --key VALUE pairs; see --help")
    options = Dict(args[i]=>args[i+1] for i in 1:2:length(args))
    input = get(options,"--input",joinpath(root,"examples","NMFS","pifsc_swordfish","build","native","swordfish.json"))
    isfile(input) || error("Input JSON missing: $input. Use the handoff ZIP (which includes it), or pass --input PATH. See QUICKSTART.md.")
    compiler = get(ENV,"CXX","c++")
    Sys.which(compiler) === nothing && error("C++ compiler not found: $compiler. Install a C++17 compiler or set CXX to its executable path. See QUICKSTART.md.")
    output = get(options,"--output",nothing)
    output === nothing || !ispath(output) || error("Output already exists; choose a new --output folder")
    python = get(options,"--python",nothing)
    if python === nothing
        environment = joinpath(root,".venv-swordfish-report")
        python = joinpath(environment,Sys.iswindows() ? "Scripts" : "bin",Sys.iswindows() ? "python.exe" : "python")
        if !isfile(python)
            base = get(ENV,"PYTHON",something(Sys.which("python3"),Sys.which("python"),""))
            isempty(base) && error("Python was not found. Install Python 3.11+ or set PYTHON to its executable path.")
            run(`$base -c "import sys; assert sys.version_info >= (3,11), 'Python 3.11+ is required'"`)
            println("Creating isolated rendering environment: ",environment)
            run(`$base -m venv $environment`)
        end
        requirements = joinpath(@__DIR__,"requirements.txt")
        run(`$python -c "import sys; assert sys.version_info >= (3,11), 'Python 3.11+ is required; recreate the rendering environment with a newer Python'"`)
        digest = bytes2hex(sha256(read(requirements)))
        marker = joinpath(environment,".quadra-requirements.sha256")
        imports = `$python -c "import sys; assert sys.version_info >= (3,11); import matplotlib, reportlab"`
        if !isfile(marker) || strip(read(marker,String)) != digest || !success(pipeline(imports,stdout=devnull,stderr=devnull))
            println("Installing report dependencies into the isolated environment...")
            run(`$python -m pip install -r $requirements`)
            write(marker,digest*"\n")
        end
    else
        # Respect an explicitly supplied environment; never install into it.
        run(`$python -c "import sys; assert sys.version_info >= (3,11); import matplotlib, reportlab"`)
    end
    println("Preparing the local Quadra Julia project...")
    Pkg.activate(root)
    Pkg.instantiate()
    forwarded = String.(args)
    for (key,value) in ["--python"=>python,"--uncertainty"=>"true","--start-offset"=>"0.000001"]
        haskey(options,key) || append!(forwarded,[key,value])
    end
    # A separate Julia process avoids loading Quadra before project activation
    # and respects the caller's Julia executable/depot configuration.
    driver = joinpath(@__DIR__,"assessment.jl")
    run(`$(Base.julia_cmd()) --startup-file=no --project=$root $driver $forwarded`)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && launch_swordfish()
