# Exercise the exact runtime source payload away from the development checkout.
# Run with: julia --startup-file=no julia/check_install.jl
# All state lives in a temporary directory; no user's active environment is changed.
using Pkg
using TOML

const SOURCE_ROOT = normpath(joinpath(@__DIR__, ".."))
const PACKAGE_PAYLOAD = ["Project.toml", "src", "test", "julia", "core", "external",
                         "include", "interface", "math", "model"]

mktempdir(prefix="quadra-install-") do temporary
    package = joinpath(temporary, "source copy with spaces")
    mkpath(package)
    for entry in PACKAGE_PAYLOAD
        cp(joinpath(SOURCE_ROOT, entry), joinpath(package, entry))
    end
    for entry in ["LICENSE", "NOAA_NOTICE.md", "THIRD_PARTY_NOTICE.md", "README.md", "CHANGELOG.md"]
        source = joinpath(SOURCE_ROOT, entry)
        isfile(source) && cp(source, joinpath(package, entry))
    end
    # Force-adding the fixture is needed for Eigen/Core on case-insensitive
    # filesystems; exclude generated local caches from that disposable copy.
    for (directory, subdirectories, files) in walkdir(package; topdown=false)
        for file in files
            (endswith(file, ".pyc") || endswith(file, ".pyo") || file == ".DS_Store") &&
                rm(joinpath(directory,file))
        end
        for subdirectory in subdirectories
            subdirectory == "__pycache__" && rm(joinpath(directory,subdirectory);recursive=true)
        end
    end
    metadata = TOML.parsefile(joinpath(package, "Project.toml"))
    @assert metadata["name"] == "Quadra"
    @assert metadata["uuid"] == "a6de9b82-84a7-49e5-99f8-e2df6a7c4f10"
    environment = joinpath(temporary, "environment")
    depot = joinpath(temporary, "depot")
    # The source copy may contain uncommitted changes during release preparation.
    # Build a local git repository so Pkg.add exercises archive/clone installation
    # instead of Pkg.develop's live-directory behavior. No repository is pushed.
    run(`git -C $package init --quiet`)
    # Eigen's upstream ignore pattern "core" also matches its tracked Core
    # header on case-insensitive filesystems. Force-add this selected payload.
    run(`git -C $package add --force .`)
    run(`git -C $package -c user.name=Quadra-test -c user.email=quadra-test@example.invalid commit --quiet -m "Installation fixture"`)
    driver = joinpath(temporary, "install_and_test.jl")
    write(driver, """
        using Pkg
        Pkg.activate($(repr(environment)))
        Pkg.add(PackageSpec(url=$(repr(package))))
        Pkg.precompile()
        using Quadra
        @assert !startswith(pathof(Quadra), $(repr(package)))
        model_header = joinpath(dirname(dirname(pathof(Quadra))), "julia", "examples", "normal.hpp")
        model = compile_model(model_header; nparameters=2)
        try
            @assert isapprox(value(model, [1.0, 0.0]), 0.175)
        finally
            close(model)
        end
        Pkg.test("Quadra")
        println("Quadra clean installation and tests passed")
        """)
    # An empty first depot forces package installation to a new location. Fall
    # back to the system depots for bundled stdlibs; never use the user's depot.
    separator = Sys.iswindows() ? ';' : ':'
    isolated_depot = depot * separator
    cmd = `$(Base.julia_cmd()) --startup-file=no $driver`
    child = run(ignorestatus(addenv(cmd, "JULIA_DEPOT_PATH" => isolated_depot,
                                   "JULIA_PKG_OFFLINE" => get(ENV, "JULIA_PKG_OFFLINE", "false"))))
    success(child) || error("Quadra clean installation failed; see subprocess output above")
end
