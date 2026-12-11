# [Homology coefficient fields](@id homology-fields)

[`BettiNumbers`](@ref), [`PersistenceIntervals`](@ref), and
[`DowkerPersistentintervals`](@ref) accept the keyword argument `field`.
The default `field=2` uses F₂. Set `field` to a prime integer up to
`2^31 - 1` for Fₚ or to `:rational` for exact arithmetic over the rationals.

This applies to ordinary and directed simplicial complexes. Simplicial
boundaries use alternating signs with vertices in increasing order.
Directed simplices use alternating signs in their given vertex order.

```jldoctest
julia> using Simplicial

julia> K = SimplicialComplex([[1, 2], [2, 3], [1, 3]]);

julia> BettiNumbers(K; field=3)
2-element Vector{Int64}:
 1
 1
```

## Explicit chain complexes

With [`FiltrationOfChainComplexes`](@ref), each boundary is a vector of
`cell => coefficient` pairs. The cell index is one-based and the coefficient
is an integer. Simplicial sums repeated entries in the selected field. Give
the cells in birth order, with each boundary cell preceding its coface.

The following filtration has a vertex and a loop born at step zero, then a
2-cell attached twice around the loop at step one. Over F₂ the loop survives
the attachment. Over F₃ and over the rationals it dies at step one.

```jldoctest
julia> using Simplicial

julia> F = FiltrationOfChainComplexes([0, 1, 2], [[], [], [2 => 2]], [0, 0, 1]);

julia> PersistenceIntervals(F)[2]
1×2 Matrix{Float64}:
 0.0  Inf

julia> PersistenceIntervals(F; field=3)[2]
1×2 Matrix{Float64}:
 0.0  1.0

julia> PersistenceIntervals(F; field=:rational)[2]
1×2 Matrix{Float64}:
 0.0  1.0
```

[`FiltrationOfZ2Complexes`](@ref) and the legacy PHAT array format represent
binary chains and support F₂. [`BettiNumbers_naive_method`](@ref) retains
its default of numerical rank over the reals. An explicit prime field order
or `field=:rational` selects exact OAT computation instead. Signed boundary
operators and real combinatorial Laplacians use their existing conventions.
