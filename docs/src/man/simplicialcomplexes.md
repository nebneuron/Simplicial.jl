# Simplicial complexes and filtrations

## [Simplicial Complexes](@id man-simplicial-complexes)

A *simplicial complex* on a finite vertex set ``V`` is a collection
``\Delta \subseteq 2^V`` closed under taking subsets. If ``\tau\in\Delta`` and
``\sigma\subseteq\tau``, then ``\sigma\in\Delta``. The maximal faces are its
*facets*. The ambient vertex set can include unused labels ``v`` for which
``\{v\}\notin\Delta``.

Pass the facets to [`SimplicialComplex`](@ref). The constructor also accepts
redundant faces and keeps only the maximal ones. Use `facets(K)` to access the
facets and `fvector(K)` to count faces starting with the empty face.

```jldoctest
julia> using Simplicial

julia> K = SimplicialComplex([[1, 2, 3], [2, 4], [3, 4]]);

julia> dim(K)
2

julia> length(facets(K))
3

julia> Tuple(fvector(K))
(1, 4, 5, 1)

julia> Tuple(BettiNumbers(TwoTorus()))
(1, 2, 1)
```

See the [simplicial complex API](@ref lib-simplicial-complexes) for operations
on complexes and more example constructions.

## [Filtered Simplicial Complexes](@id man-filtered-simplicial-complexes)

A *filtration* is a nested sequence of simplicial complexes. Its birth
function assigns each face the first step at which it belongs to the
sequence. This function satisfies ``f(\sigma) \le f(\tau)`` for
``\sigma \subseteq \tau``.

Construct an ordinary filtration with `FiltrationOfSimplicialComplexes`
using generating faces and positive integer birth steps. Each face enters
at the earliest birth step of any generator containing it. Use `Sample(F, t)`
to obtain the complex at step `t`. The following example adds a triangular
boundary at step 1 and fills it at step 3.

```jldoctest
julia> using Simplicial

julia> generators = Set.([[1, 2], [1, 3], [2, 3], [1, 2, 3]]);

julia> F = FiltrationOfSimplicialComplexes(generators, [1, 1, 1, 3]);

julia> Tuple(BettiNumbers(Sample(F, 2)))
(1, 1)

julia> Tuple(PersistenceIntervals(F)[2][1, :])
(1.0, 3.0)
```

See the [filtration API](@ref lib-filtered-simplicial-complexes) for other
filtration operations and the [coefficient field guide](@ref homology-fields)
for choosing the field for [`BettiNumbers`](@ref) and
[`PersistenceIntervals`](@ref).
