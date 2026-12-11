# [Homology coefficient fields](@id homology-fields)

Simplicial builds the boundary matrices and formats the resulting Betti
numbers and intervals. The Open Applied Topology (OAT) Rust library
performs the homological reduction. [OAT project](https://openappliedtopology.github.io/)

[`BettiNumbers`](@ref), [`PersistenceIntervals`](@ref), and
[`DowkerPersistentintervals`](@ref) accept the keyword argument `field`.

| Coefficients | Keyword | Arithmetic |
|:------------|:--------|:-----------|
| ``\mathbb F_2`` | Omit `field` or pass `field=2` | Modulo 2 |
| ``\mathbb F_p`` for prime ``3 \le p \le 2^{31} - 1`` | Pass `field=p`, for example `field=3` or `field=5` | Modulo ``p`` |
| ``\mathbb Q`` | Pass `field=:rational` | Exact rational arithmetic |

Choose a field for ordinary or directed simplicial complexes. Ordinary
simplicial boundaries use alternating signs with vertices in increasing
order. Directed simplices use alternating signs in their given vertex
order. Over ``\mathbb F_2``, the coefficients ``+1`` and ``-1`` agree.

## Read Betti numbers and intervals

In the output of `BettiNumbers`, entry `d + 1` is the dimension of ordinary
homology in degree `d`. For a finite complex, cohomology over the same
field has the same dimension in that degree. The three edges below form
a connected cycle.

```jldoctest
julia> using Simplicial

julia> K = SimplicialComplex([[1, 2], [2, 3], [1, 3]]);

julia> Tuple(BettiNumbers(K; field=3))
(1, 1)
```

In the output of `PersistenceIntervals`, entry `d + 1` holds the intervals
in dimension `d`. Each row gives the birth and death of a class, and `Inf`
marks a class that survives the rest of the filtration. The interval includes
its birth and excludes its death. Classes born and killed at the same time
are omitted.

Pass the optional second argument `maxdim` to limit which homology
dimensions are returned. For example, `PersistenceIntervals(F, 1; field=3)`
returns intervals in degrees zero and one. Finite interval endpoints are
returned as `Float64` and must be exactly representable in that format.

## Explicit chain complexes

With [`FiltrationOfChainComplexes`](@ref), each boundary is a vector of
`cell => coefficient` pairs. The cell index is one-based and the coefficient
is an integer. Simplicial sums repeated entries in the selected field. Give
the cells in nondecreasing birth order, with each boundary cell preceding its
coface and having dimension one less. The boundary must square to zero over
the chosen field.

The following filtration has a vertex and a loop born at step zero, then a
2-cell attached three times around the loop at step one. Over
``\mathbb F_3``, the attaching coefficient becomes zero and the loop
survives. Over ``\mathbb F_2``, ``\mathbb F_5``, and ``\mathbb Q``, that
coefficient is invertible and the loop dies at step one.

```jldoctest
julia> using Simplicial

julia> F = FiltrationOfChainComplexes([0, 1, 2], [[], [], [2 => 3]], [0, 0, 1]);

julia> Tuple(PersistenceIntervals(F)[2][1, :])
(0.0, 1.0)

julia> Tuple(PersistenceIntervals(F; field=3)[2][1, :])
(0.0, Inf)

julia> Tuple(PersistenceIntervals(F; field=5)[2][1, :])
(0.0, 1.0)

julia> Tuple(PersistenceIntervals(F; field=:rational)[2][1, :])
(0.0, 1.0)
```

[`FiltrationOfZ2Complexes`](@ref) and the legacy PHAT array format represent
binary chains and support F₂. [`BettiNumbers_naive_method`](@ref) estimates
ranks of real boundary matrices by default. An explicit prime field order or
`field=:rational` selects exact OAT computation. Signed boundary operators
have integer entries, and combinatorial Laplacians use real coefficients.
