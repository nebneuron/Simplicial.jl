
using Documenter, Simplicial
makedocs(
    sitename="Simplicial.jl",
    modules=[Simplicial],
    checkdocs=:none,
    pages=[
        "Home" => "index.md",
        "Guide" => ["man/combinatorialcodes.md", "man/simplicialcomplexes.md", "man/directedcomplexes.md",
                    "man/homology.md"],
        "API" => ["lib/combinatorialcodes.md", "lib/simplicialcomplexes.md",
                  "lib/filteredsimplicialcomplexes.md", "lib/directedcomplexes.md", "lib/homology.md",
                  "lib/otherfunctions.md"],
    ],
)
