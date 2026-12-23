# Compile only into writable temporary/cache directories, never the package tree.
function compiler_command(cxx::AbstractString)
    compiler = Sys.which(cxx)
    compiler === nothing && throw(ArgumentError(
        "C++ compiler '$cxx' was not found. Install a C++17 compiler and set " *
        "CXX to its executable path (not a command with arguments)."))
    return compiler
end

function run_compiler(args, log_path)
    try
        open(log_path, "w") do log
            run(pipeline(Cmd(args), stdout=log, stderr=log))
        end
    catch err
        err isa InterruptException && rethrow()
        diagnostics = isfile(log_path) ? read(log_path, String) : ""
        error("Quadra C++ compilation failed.\nCommand: $(Cmd(args))\n" *
              diagnostics * "\n" * sprint(showerror, err))
    end
end

function build_library(source, cxx, flags, build, cache_dir)
    compiler = compiler_command(cxx)
    forward = joinpath(build, "model.hpp")
    escaped = replace(source, "\\" => "\\\\", "\"" => "\\\"")
    write(forward, "#include \"$escaped\"\n")
    library = joinpath(build, "quadra_model." * Libdl.dlext)
    includes = [ROOT, joinpath(ROOT, "external", "eigen"),
                joinpath(ROOT, "external", "had"),
                joinpath(ROOT, "external", "LBFGSpp", "include"), build]
    # Julia may already have loaded a different MinGW runtime on Windows.
    # Include winpthreads as well as GCC/C++ runtimes in the model DLL so its
    # imports cannot bind to an incompatible DLL bundled with Julia.
    shared = Sys.isapple() ? ["-dynamiclib", "-fPIC"] :
             Sys.iswindows() ? ["-shared", "-static", "-static-libgcc", "-static-libstdc++", "-pthread"] : ["-shared", "-fPIC"]
    base = [compiler, "-std=c++17", "-O2", "-fvisibility=hidden",
            "-DEIGEN_MPL2_ONLY", (Sys.iswindows() ? String[] : ["-pthread"])..., shared...,
            ["-I" * p for p in includes]..., String.(flags)...]
    bridge = joinpath(ROOT, "julia", "native", "bridge.cpp")
    log_path = joinpath(build, "compiler.log")
    cached_library = nothing
    if cache_dir !== nothing
        # Preprocessing resolves all transitive headers and compiler macros.
        # Hashing its output avoids stale models after an included header changes.
        preprocessed = joinpath(build, "model.ii")
        run_compiler([base..., "-E", "-P", bridge, "-o", preprocessed], log_path)
        version_log = joinpath(build, "compiler-version.log")
        run_compiler([compiler, "--version"], version_log)
        identity = join([compiler, read(version_log, String), shared..., String.(flags)...], '\0')
        digest = bytes2hex(SHA.sha256(vcat(Vector{UInt8}(codeunits(identity)), read(preprocessed))))
        directory = abspath(cache_dir)
        mkpath(directory)
        cached_library = joinpath(directory, digest * "." * Libdl.dlext)
        if isfile(cached_library)
            try
                # Every handle gets a private library path, even on cache hits.
                # This isolates native globals and makes concurrent close safe.
                cp(cached_library, library)
                return library
            catch err
                err isa InterruptException && rethrow()
                # A cache writer may replace the entry between isfile and cp.
                isfile(library) && rm(library)
            end
        end
    end
    run_compiler([base..., bridge, "-o", library], log_path)
    isfile(library) || error("C++ compiler did not create $library")
    if cached_library !== nothing
        staging, io = mktemp(dirname(cached_library))
        close(io)
        try
            cp(library, staging; force=true)
            mv(staging, cached_library; force=true)
        finally
            isfile(staging) && rm(staging)
        end
    end
    return library
end

function remove_build_directory(path)
    # dlclose must precede cleanup on Windows. A locked file can be retried by
    # mktempdir's process-exit cleanup; explicit close still releases the handle.
    try
        rm(path; recursive=true, force=true)
    catch err
        err isa InterruptException && rethrow()
    end
    nothing
end
