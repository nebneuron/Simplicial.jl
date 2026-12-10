using BinaryBuilder
using Base.BinaryPlatforms
name = "SimplicialOAT"
version = v"0.1.0"
sources = [DirectorySource(joinpath(@__DIR__, "bundled"))]
script = raw"""
cd ${WORKSPACE}/srcdir/native
cargo build --release --locked --offline
mkdir -p ${libdir}
find target -type f \( -name 'libsimplicial_oat.so' -o -name 'libsimplicial_oat.dylib' \) -print -quit | xargs -r -I{} cp {} ${libdir}/
install_license vendor/oat_rust/LICENSE.md
"""
platforms = [Platform("aarch64", "linux"; libc="glibc"), Platform("x86_64", "linux"; libc="glibc"), Platform("aarch64", "macos"), Platform("x86_64", "macos")]
products = [LibraryProduct("libsimplicial_oat", :libsimplicial_oat)]
build_tarballs(ARGS, name, version, sources, script, platforms, products, []; julia_compat="1.10", compilers=[:c, :rust], preferred_rust_version=v"1.91.0")
