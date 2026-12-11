
using Documenter, Simplicial
makedocs(
    sitename="Simplicial.jl",
    modules=[Simplicial],
    format=Documenter.HTML(canonical="https://nebneuron.github.io/Simplicial.jl/stable/"),
    checkdocs=:none,
    pages=[
        "Home" => "index.md",
        "Guide" => ["man/combinatorialcodes.md", "man/simplicialcomplexes.md", "man/directedcomplexes.md",
                    "man/homology.md"],
        "API" => ["lib/combinatorialcodes.md", "lib/simplicialcomplexes.md",
                  "lib/filteredsimplicialcomplexes.md", "lib/directedcomplexes.md", "lib/homology.md",
                  "lib/otherfunctions.md"],
        "Credits" => "credits.md",
    ],
)

if get(ENV, "GITHUB_ACTIONS", "") == "true"
    deploydocs(
        root=@__DIR__,
        repo="github.com/nebneuron/Simplicial.jl.git",
        devbranch="master",
    )
end
