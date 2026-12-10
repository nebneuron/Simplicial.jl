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
install_license vendor/oat_rust/ATTRIBUTIONS.md
install_license vendor/oat_rust/DISCLAIMER.md
install_license rust-notices/COPYRIGHT-library.html
install_license rust-notices/SIMPLICIAL-LICENSE.md
for file in notices-extra/*; do install_license "$file"; done
for crate in dependencies/*; do
    for file in "$crate"/LICENSE* "$crate"/COPYING* "$crate"/NOTICE* "$crate"/LICENCE* "$crate"/COPYRIGHT*; do
        if [[ -f "$file" ]]; then
            install -Dm644 "$file" "${prefix}/share/licenses/SimplicialOAT/dependencies/$(basename "$crate")/$(basename "$file")"
        fi
    done
done
"""
platforms = [Platform("aarch64", "linux"; libc="glibc"), Platform("x86_64", "linux"; libc="glibc"), Platform("aarch64", "macos"), Platform("x86_64", "macos")]
products = [LibraryProduct("libsimplicial_oat", :libsimplicial_oat)]
build_tarballs(ARGS, name, version, sources, script, platforms, products, []; julia_compat="1.10", compilers=[:c, :rust], preferred_rust_version=v"1.91.0")
