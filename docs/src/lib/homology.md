# [Homology and persistence](@id lib-homology)

See the [coefficient field guide](@ref homology-fields) for supported fields
and examples. Use [`BettiNumbers`](@ref) for a single complex,
[`PersistenceIntervals`](@ref) for a filtration, and
[`DowkerPersistentintervals`](@ref) for a filtration built from a matrix.

| Keyword | Coefficient field |
| :-- | :-- |
| `field=2` (default) | The finite field F₂ |
| `field=p` for prime integer `p ≤ 2^31 - 1` | The finite field Fₚ |
| `field=:rational` | The exact rational field ℚ |

For explicit boundary data, use [`FiltrationOfChainComplexes`](@ref) with
signed integer coefficients for any of these choices.
[`FiltrationOfZ2Complexes`](@ref) and legacy PHAT arrays encode F₂
boundaries. The separate [`BettiNumbers_naive_method`](@ref) defaults to
numerical rank over the reals. Give it `field=p` or `field=:rational` to use
the corresponding exact homology computation.

## Homology, persistence, and plots

```@autodocs
Modules = [Simplicial]
Private = false
Pages = ["PersistenceIntervals.jl", "PlottingFunctions.jl"]
```

## Explicit chain filtrations

```@autodocs
Modules = [Simplicial]
Private = false
Pages = ["FiltrationOfZ2Complexes.jl"]
```

## PHAT compatibility

These entry points keep the legacy names and use the OAT backend.
[`PHAT_BettiNumbers`](@ref) takes a directed complex and supports each field
above. The lower-level array routines use `field=2`.

```@autodocs
Modules = [Simplicial]
Private = false
Pages = ["PHATCompatibility.jl"]
```
