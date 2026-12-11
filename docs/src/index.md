# Simplicial.jl

Simplicial.jl is a Julia package for [simplicial complexes](@ref man-simplicial-complexes),
[filtered simplicial complexes](@ref man-filtered-simplicial-complexes),
[directed complexes](@ref man-directed-complexes), and
[combinatorial codes](@ref man-combinatorial-codes).
The package supports Julia 1.10 or later. The repository README gives
[installation instructions](https://github.com/nebneuron/Simplicial.jl#installation)
and lists the platforms with prebuilt OAT libraries.

Simplicial computes Betti numbers and persistence intervals with [`oat_rust`
0.2.0](@ref oat-attribution) from the Open Applied Topology developers.
Select a finite prime field with `field=p` or exact rational arithmetic with
`field=:rational`. The default is the two-element field.

## First calculation

Build the boundary of a triangle from its three maximal edges to compute its
Betti numbers. The vector starts in degree zero and counts one connected
component and one independent cycle.

```jldoctest
julia> using Simplicial

julia> K = SimplicialComplex([[1, 2], [2, 3], [1, 3]]);

julia> println(BettiNumbers(K; field=3))
[1, 1]

julia> println(BettiNumbers(K; field=:rational))
[1, 1]
```

See the [homology guide](@ref homology-fields) for persistence intervals,
coefficient fields, and explicit filtered chain complexes.

## User guides

```@contents
Pages = [
    "man/combinatorialcodes.md",
    "man/simplicialcomplexes.md",
    "man/directedcomplexes.md",
    "man/homology.md"
]
Depth = 2
```

## API reference

```@contents
Pages = [
    "lib/combinatorialcodes.md",
    "lib/simplicialcomplexes.md",
    "lib/filteredsimplicialcomplexes.md",
    "lib/directedcomplexes.md",
    "lib/homology.md",
    "lib/otherfunctions.md"
]
Depth = 2
```
