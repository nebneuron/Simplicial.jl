# Locate the native bridge. The override is for developers/testing; normal
# installations download a platform-selected, content-verified Julia artifact.
function _oat_library()
    override = get(ENV, "SIMPLICIAL_OAT_LIBRARY", "")
    if !isempty(override)
        path = abspath(override)
        isfile(path) || error("SIMPLICIAL_OAT_LIBRARY does not point to a file: $path")
        return path
    end
    artifact_toml = normpath(joinpath(@__DIR__, "..", "..", "Artifacts.toml"))
    isfile(artifact_toml) || error("Simplicial's OAT artifact metadata is missing. Reinstall the package.")
    hash = Pkg.Artifacts.artifact_hash("oat_native", artifact_toml)
    hash === nothing && error("No Simplicial OAT binary is available for this platform ($(Sys.MACHINE)).")
    Pkg.Artifacts.ensure_artifact_installed("oat_native", artifact_toml)
    path = joinpath(Pkg.Artifacts.artifact_path(hash), "lib", "libsimplicial_oat.$(Libdl.dlext)")
    isfile(path) || error("The Simplicial OAT artifact does not contain the expected library: $path")
    return path
end
