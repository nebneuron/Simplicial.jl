# [Combinatorial Codes](@id man-combinatorial-codes)

A *combinatorial code* ``C \subseteq 2^V`` is a collection of subsets of a
finite vertex set ``V``. Each subset in a code is a *codeword*. For example, a
codeword can record the neurons that fire together in one observation.

## Construct and query a code

[`CombinatorialCode`](@ref) collects distinct codewords and infers the vertex set
from their union. Pass a vertex set as the second argument to include unused
labels or choose the integer type for the labels. Each codeword in a
`CombinatorialCode{T}` is a `Set{T}`.

```jldoctest
julia> using Simplicial

julia> C = CombinatorialCode([Int[], [1], [1, 2], [2, 3]]);

julia> [1, 2] in C
true

julia> [2] in C
false

julia> D = CombinatorialCode(collect(C), UInt8.(1:4));

julia> eltype(D) == Set{UInt8} && UInt8(4) in vertices(D)
true
```

Iterating over a code yields its codewords. Use `matrix_form(C)` to represent
them as a Boolean matrix with one row per codeword and one column per vertex.

Use `SimplicialComplex(C)` to obtain the smallest simplicial complex that
contains the codewords. In the example, the edge ``\{1,2\}`` adds its face
``\{2\}`` to the complex.

## Morphisms of neural codes

See the [combinatorial code API](@ref lib-combinatorial-codes) for operations
on codes and the [morphism API](@ref lib-morphisms-codes) for maps constructed
from trunks.
