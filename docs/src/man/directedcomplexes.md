# [Directed Complexes](@id man-directed-complexes)

A *directed simplex* is a sequence of distinct vertices. Its faces are the
subsequences obtained by deleting zero or more vertices while preserving the
order of the rest. A *directed complex* is a collection of directed simplices
closed under taking faces. Use [`issubsequence(s, t)`](@ref issubsequence) to
check whether `s` is a face of `t`.

## From ordered facets to Betti numbers

Construct a `DirectedComplex` from its ordered facets. A
[`DirectedCodeword`](@ref) stores one sequence as a vector of `Int16` vertex
labels. The sequences `[1, 2]` and `[2, 1]` are distinct edges that share
both endpoints. Together they have one connected component and one
independent cycle.

```jldoctest
julia> using Simplicial

julia> issubsequence([1, 3], [1, 2, 3])
true

julia> issubsequence([3, 1], [1, 2, 3])
false

julia> D = DirectedComplex(DirectedCodeword.([[1, 2], [2, 1]]));

julia> Tuple(BettiNumbers(D; field=3))
(1, 1)
```

## Directed filtrations

Pass a vector of directed simplices and their corresponding integer birth
times to `FiltrationOfDirectedComplexes`. A face enters at the earliest time
of a supplied simplex that contains it as a subsequence. Here the first edge
introduces both endpoints at time 1. The reverse edge closes the cycle at
time 2.

```jldoctest
julia> using Simplicial

julia> F = FiltrationOfDirectedComplexes(DirectedCodeword.([[1, 2], [2, 1]]), [1, 2]);

julia> Tuple(PersistenceIntervals(F; field=:rational)[2][1, :])
(2.0, Inf)
```

See the [directed complex API](@ref lib-directed-complexes) and the
[coefficient field guide](@ref homology-fields).
