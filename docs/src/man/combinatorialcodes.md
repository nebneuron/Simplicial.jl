# [Combinatorial Codes](@id man-combinatorial-codes)

**Definition:** A *combinatorial code* ``C`` is a collection ``C \subseteq 2^{[n]}`` of *codewords*, subsets of the vertex set ``[n] = \{1,\dots,n\}``. Generally, no further structure is assumed.

## `CombinatorialCode` Type

Combinatorial codes use [`CombinatorialCode{T}`](@ref), where each codeword is a `Set{T}` and `T` is the integer type of the vertex labels. Pass a vertex set explicitly to set its integer type or to include vertices that never occur in a word.

```julia
using Simplicial

C = CombinatorialCode([Int[], [1], [1, 2], [2, 3]])
D = CombinatorialCode(C.words, UInt8.(1:4))
```

## Other features

`CombinatorialCode`s are [iterable](https://docs.julialang.org/en/stable/manual/interfaces/#man-interface-iteration-1):

```julia-repl
julia> [length(c) for c in C]
4-element Vector{Int64}:
 0
 1
 2
 2
```

A complete list of methods can be found [here](@ref lib-combinatorial-codes).


## Morphisms of Neural Codes

Several functions related to [morphisms of neural codes](https://arxiv.org/abs/1806.02014) have been implemented. See the documentation [here](@ref lib-morphisms-codes).
