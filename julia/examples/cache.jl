module QuadraExampleCache

export example_cache_dir

"""Persistent native cache for examples; set QUADRA_CACHE=0 for a fresh build."""
function example_cache_dir()
    get(ENV, "QUADRA_CACHE", "1") == "0" && return nothing
    directory = get(ENV, "QUADRA_CACHE_DIR",
                    joinpath(first(DEPOT_PATH), "scratchspaces",
                             "a6de9b82-84a7-49e5-99f8-e2df6a7c4f10", "native"))
    isempty(directory) && throw(ArgumentError("QUADRA_CACHE_DIR must not be empty"))
    return abspath(expanduser(directory))
end

end
