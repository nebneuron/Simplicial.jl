using Pkg.Artifacts
using TOML
using Libdl

length(ARGS) == 3 || error("usage: package-artifact.jl LIBRARY OUTDIR RELEASE_BASE_URL")
library, outdir, release_base = ARGS
isfile(library) || error("library not found: $library")
mkpath(outdir)
arch = string(Sys.ARCH)
os = Sys.islinux() ? "linux" : Sys.isapple() ? "macos" : error("unsupported OS")
arch in ("x86_64", "aarch64") || error("unsupported architecture: $arch")
name = "simplicial_oat-$(arch)-$(os)" * (Sys.islinux() ? "-glibc" : "")
file = "$name.tar.gz"
hash = create_artifact() do directory
    mkpath(joinpath(directory, "lib"))
    mkpath(joinpath(directory, "share", "licenses"))
    cp(joinpath(@__DIR__, "vendor", "oat_rust", "LICENSE.md"), joinpath(directory, "share", "licenses", "OAT-LICENSE.md"))
    cp(joinpath(@__DIR__, "vendor", "oat_rust", "ATTRIBUTIONS.md"), joinpath(directory, "share", "licenses", "OAT-ATTRIBUTIONS.md"))
    cp(joinpath(@__DIR__, "vendor", "oat_rust", "DISCLAIMER.md"), joinpath(directory, "share", "licenses", "OAT-DISCLAIMER.md"))
    cp(joinpath(@__DIR__, "..", "LICENSE.md"), joinpath(directory, "share", "licenses", "SIMPLICIAL-LICENSE.md"))
    rust_sysroot = readchomp(`rustc --print sysroot`)
    cp(joinpath(rust_sysroot, "share", "doc", "rust", "COPYRIGHT-library.html"), joinpath(directory, "share", "licenses", "RUST-COPYRIGHT-library.html"))
    notices_extra = joinpath(@__DIR__, "notices-extra")
    isdir(notices_extra) || error("Run native/collect-notices.sh before packaging")
    for file in readdir(notices_extra; join=true)
        cp(file, joinpath(directory, "share", "licenses", basename(file)))
    end
    vendor = joinpath(@__DIR__, "license-vendor")
    isdir(vendor) || error("Run cargo vendor into native/license-vendor before packaging")
    for crate in readdir(vendor; join=true), file in readdir(crate; join=true)
        isfile(file) || continue
        any(prefix -> startswith(uppercase(basename(file)), prefix), ("LICENSE", "LICENCE", "COPYING", "NOTICE", "COPYRIGHT")) || continue
        destination = joinpath(directory, "share", "licenses", "dependencies", basename(crate))
        mkpath(destination)
        cp(file, joinpath(destination, basename(file)))
    end
    cp(library, joinpath(directory, "lib", "libsimplicial_oat.$(Libdl.dlext)"))
end
sha256 = archive_artifact(hash, joinpath(outdir, file))
entry = Dict{String,Any}("arch" => arch, "os" => os, "git-tree-sha1" => string(hash),
    "download" => [Dict("url" => "$(rstrip(release_base, '/'))/$file", "sha256" => sha256)])
Sys.islinux() && (entry["libc"] = "glibc")
open(joinpath(outdir, "$name.toml"), "w") do io
    TOML.print(io, Dict("oat_native" => [entry]); sorted=true)
end
println("Packaged ", name, " tree=", hash, " sha256=", sha256)
