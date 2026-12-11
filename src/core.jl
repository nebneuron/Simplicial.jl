# Here we define the type of CodeWord and the related methods for this type
# This definition determines the behavior and performance of all the other functions and types

_NI(m) = error("Not implemented: $m") # taken straight from LightGraphs package.

# This is an important choice (from performance perspective)
"The default integer type for vertex labels."
const TheIntegerType = Int16

"Set of vertex labels, an alias for `Set{Int16}`."
const CodeWord = Set{TheIntegerType}  # We currently encode sets via sparse sets of signed integers -- this optimizes memory usage, but not speed
# We could have used different methods of defining sets in Julia.
# For example we could have used IntSet, that would have optimized speed over memory...
# Another sensible option might be the sparse boolean arrays (in this case the subset, in and some other "elementary" functions would have to be re-written to work with this type)


"Empty `CodeWord`. Use `CodeWord()` to construct a separate mutable set."
const emptyset=CodeWord([]) # This definition should agree with the CodeWord type

_format_face(face) = isempty(face) ? "emptyset" : join(sort!(collect(face)), " ")


"Upper dimension limit for the filtered [`Skeleton`](@ref) operation."
const MaximalHomologicalDimension=8;


"Matrix of `Float64` interval endpoints in a single homological degree."
const SingleDimensionPersistenceIntervalsType=Matrix{Float64}

"Vector of `Float64` interval matrices, with degree `d` in entry `d+1`."
const PersistenceIntervalsType=Array{SingleDimensionPersistenceIntervalsType,1}




################################################################################
### Abstract type and general utility function definitions
################################################################################
"""
    abstract type AbstractFiniteSetCollection{T<:Integer}

Abstract supertype for concrete implementations of Combinatorial Codes and Simplicial
Complexes, or any other collection of finite sets (of integers). See also
[`CombinatorialCode`](@ref) and [`SimplicialComplex`](@ref).
"""
abstract type AbstractFiniteSetCollection{T<:Integer} end

################################################################################
### Generic method implementations
################################################################################

# generic, inefficient equality operator. Depends on iteration functions defined
# for C1 and C2
==(C1::AbstractFiniteSetCollection, C2::AbstractFiniteSetCollection) = Set(map(Set,C1)) == Set(map(Set,C2))

"""
    matrix_form(collection)

A `BitMatrix` with one row for every element of `collection`. Each row is a
logical index to the sorted vertex set `sort(collect(vertices(C)))`.
"""
function matrix_form(C::AbstractFiniteSetCollection)
    V = sort!(collect(vertices(C)))
    M = falses(length(C), length(V))
    for (i,c) in enumerate(C)
        M[i,indexin(collect(c), V)] .= true
    end
    return M
end

"""
    isvoid(collection)

`true` if the collection has no elements
"""
isvoid(C::AbstractFiniteSetCollection) = length(C) == 0

"""
    isirrelevant(collection)

`true` if the collection contains only the empty set.
"""
isirrelevant(C::AbstractFiniteSetCollection) = length(C) == 1 && [] in C

################################################################################
### Iteration functions
################################################################################

# iterating over a collection C, as in a loop "for c in C ...", should yield Set{T}s, where
# T is the vertex type of C.
eltype(::Type{<:AbstractFiniteSetCollection{T}}) where T = Set{T}

"""
    MaximalSetIterator{T<:AbstractFiniteSetCollection}

An object used for iterating over the maximal (by set inclusion) elements of a
collection. Use [`facets`](@ref) to construct this iterator.
"""
struct MaximalSetIterator{T<:AbstractFiniteSetCollection}
    collection::T
end
eltype(::Type{MaximalSetIterator{T}}) where {T<:AbstractFiniteSetCollection} = eltype(T)

"""
    facets(C::AbstractFiniteSetCollection)
    max(C::AbstractFiniteSetCollection)

An iterator over the maximal (by set inclusion) elements of collection `C`.
"""
facets(C::AbstractFiniteSetCollection) = MaximalSetIterator(C)
max(C::AbstractFiniteSetCollection) = facets(C)
