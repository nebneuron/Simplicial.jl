"""
    abstract type AbstractCombinatorialCode{T<:Integer}

The abstract parent class for concrete implements of *combinatorial codes*.
"""
abstract type AbstractCombinatorialCode{T} <: AbstractFiniteSetCollection{T} end

################################################################################
### Generic implementations of basic operations
################################################################################
function show(io::IO, C::AbstractCombinatorialCode)
    vertex_set = vertices(C)
    print(io, "Code on [", isempty(vertex_set) ? 0 : maximum(vertex_set), "] with ", length(C), " words")
end
function show(io::IO, ::MIME"text/plain", C::AbstractCombinatorialCode)
    println(io, typeof(C))
    print(io, "  ")
    show(io, C)
    println(io)
    println(io, "  C = {", join((_format_face(word) for word in C), ", "), "}")
end
# function show(io::IO, C::AbstractCombinatorialCode)
#    if !get(io, :compact, false)
#        println(io, typeof(C))
#    end
#    print(io, "Code on [$(maximum(vertices(C)))] with $(length(C)) codewords")
#    if !get(io, :compact, false)
#        println(io)
#        println(io, "C = {$(join(C, ", "))}")
#    end
# end


################################################################################
### CombinatorialCode
################################################################################
"""
    CombinatorialCode{T<:Integer}

A collection of subsets of ``[n] = {1,...,n}``. Codewords are stored as
`Set{T}` objects in an array.

# Constructors

    CombinatorialCode(itr, [vertices=union(itr...)])

Collects the unique elements of iterable collection `itr` as codewords. Optional argument
`vertices` allows creation of trivial neurons, i.e. neurons which never fire. The vertices
are of type `eltype(vertices)`; if `vertices` is empty, the type `TheIntegerType` will be
used. Words are stored in graded reverse lexicographic order by their binary vector
representation  (see [`lessequal_GrRevLex`](@ref)).

    CombinatorialCode(B::AbstractMatrix{Bool}; order="rows")

Interprets rows of matrix `B` as codewords. Keyword argument `order` is either `"rows"` or
`"cols"` to specify whether rows of `B` or columns of `B` should be interpreted as
codewords. Matrix positions are numbered using `Int`.

"""
mutable struct CombinatorialCode{T} <: AbstractCombinatorialCode{T}
    words::Vector{Set{T}}   # codewords stored in GrRevLex order
    weights::Vector{Int} # the sizes of the codewords in the same order as the words
    MaximumWeight::Int  #
    Minimumweight::Int  #
    Nwords::Int         # total number of codewords in the code
    vertices::Set{T}    # the set of all vertices that show up in the code
    maximal_idx::Vector{Int} # indices of maximal (by set inclusion) codewords

    # offload fiddling with types to external constructor.
    function CombinatorialCode{T}(words::Vector{Set{T}}, V::Set{T}) where T
        if length(words) == 0
            # no words were passed
            new{T}(words, Int[], 0, 0, 0, V, Int[])
        elseif all(map(length,words) .== 0)
            # only the empty set was passed, possibly many times
            new{T}([Set{T}()], [0], 0, 0, 1, V, [1])
        else
            L = unique(words)
            L = sort(L, lt=lessequal_GrRevLex)
            weights = map(length, L)
            # since words are in GrRevLex order, a given set can only be contained in a set later in the list.
            maximal_idx = [all(s -> !issubset(L[i], s), L[i+1:end]) for i = 1:length(L)]
            new{T}(L, weights, maximum(weights), minimum(weights), length(L), V, findall(maximal_idx))
        end
    end
end
# preprocess the data to determine the type of vertices to use
function CombinatorialCode(itr, V=isempty(itr) ? Int[] : unique(union(itr...)))
    #TODO the extra `unique` in the method signature ensures that empty arrays (which
    #default to type `Array{Any,1}`) get ignored in determining the element type for `V`.
    #This is a quick hack for now; this should be handled more elegantly (and efficiently)
    #in the future. See also SimplicialComplex(itr, V)
    T = isempty(V) ? TheIntegerType : promote_type(map(typeof, collect(V))...)
    CombinatorialCode{T}(Set{T}.(collect(itr)), Set{T}(V))
end
function CombinatorialCode(B::AbstractMatrix{Bool}; order="rows")
    _B = if order == "cols"
        transpose(B)
    else
        B
    end
    V = 1:size(_B,2)
    CombinatorialCode([V[_B[i,:]] for i=1:size(_B,1)], V)
end
CombinatorialCode(C::AbstractFiniteSetCollection{T}) where T = CombinatorialCode{T}(Set{T}.(collect(C)), Set{T}(vertices(C)))

### REQUIRED FUNCTIONS: CombinatorialCode

"""
    vertices(C::CombinatorialCode)

Returns the vertex set of `C` as a `Set`
"""
vertices(C::CombinatorialCode) = C.vertices

"""
    in(sigma::itr, C::CombinatorialCode)

True if `sigma` is a codeword in `C`
"""
in(sigma, C::CombinatorialCode) = Set(sigma) in C.words

"""
    link(code, sigma, tau=[])

Compute the link of the "on" set `sigma` and the "off" set `tau` in `code`,
defined by

``link_{σ,τ}(C) = {ρ ⊆ [n] : ρ ∩ σ = ρ ∩ τ = ∅, ρ ∪ σ ∈ C}``
"""
function link(C::CombinatorialCode{T}, sigma, tau=()) where T
    words = [setdiff(c, sigma) for c in C.words if issubset(sigma, c) && isdisjoint(tau, c)]
    return CombinatorialCode{T}(words, copy(vertices(C)))
end

"""
    add(C, sigma)

Return `C` if `in(sigma, C)`, otherwise construct a new code ``C ∪ {sigma}``.
"""
function add(CC::CombinatorialCode{T}, sigma) where T
    issubset(sigma, vertices(CC)) || throw(DomainError("Cannot add codeword sigma = {$sigma}: not a subset of V(C) = {$(vertices(CC))}"))
    if sigma in CC
        return CC
    else
        return CombinatorialCode{T}(vcat(CC.words, Set{T}(sigma)), vertices(CC))
    end
end

"""
    add!(C, sigma)

In-place version [`add`](@ref). Returns the resulting code.
"""
add!(C::CombinatorialCode, sigma) = _replace_words!(C, add(C, sigma))

function _replace_words!(C::CombinatorialCode{T}, updated::CombinatorialCode{T}) where T
    C.words = updated.words
    C.weights = updated.weights
    C.MaximumWeight = updated.MaximumWeight
    C.Minimumweight = updated.Minimumweight
    C.Nwords = updated.Nwords
    C.maximal_idx = updated.maximal_idx
    return C
end

"""
    del(C, tau)

Compute the deletion of `sigma` from `C`. Returns a new `CombinatorialCode` with the same vertex set.

The deletion is defined by ``del_τ(C) = {σ ∖ τ : σ ∈ C}``
"""
del(C::CombinatorialCode{T}, tau) where T = CombinatorialCode{T}([setdiff(c, tau) for c in C], copy(vertices(C)))

"""
    del!(C, tau)

In-place version of `del`. Returns the resulting code.
"""
del!(C::CombinatorialCode, tau) = _replace_words!(C, del(C, tau))
# function del!(C::CombinatorialCode, tau)
#     issubset(tau, vertices(C)) && throw(DomainError("Can't delete codeword: tau ($(tau)) is not a subset of V ($(vertices(C)))"))
#     !any(s -> issubset(tau, s), C) && return C
#     #TODO lots of details to keep track of here.
#
# end

function add_trivial_neuron!(C::CombinatorialCode{T}, on=false) where T
    # check if we can preserve type
    maximum(vertices(C)) + T(1) > maximum(vertices(C)) || error("Cannot add trivial neuron in-place: maximum index exceeds Int type. ")
end



"""
    matrix_form(C::CombinatorialCode)
A `BitMatrix` representation of a code, with rows as codewords.
Order of returned codewords matches that in `C.words`; assuming no one has been messing
around with `C`'s fields, these should be sorted using `lessequal_GrRevLex`.
Columns correspond to the sorted vertex set, including unused vertices.
"""
function matrix_form(C::CombinatorialCode)::BitArray{2}
    if  VERSION>= v"0.7.0" || C.Nwords<2
        return BitArray(sparse_matrix_form(C))
    else
        B = falses(length(C), length(vertices(C)))
        for (i,c) in enumerate(C.words)
            B[i,collect(c)] = true
        end
        return B
    end
end



"""
    sparse_matrix_form(C::CombinatorialCode)

A `SparseMatrixCSC` representation of `C` with `Bool` entries; rows as codewords.

Order of returned codewords matches that in `C.words`; assuming no one has been messing
around with `C`'s fields, these should be sorted using `lessequal_GrRevLex`.

"""
function sparse_matrix_form(C::CombinatorialCode)
    V = sort!(collect(vertices(C)))
    columns = Dict(v => i for (i, v) in enumerate(V))
    Is = Int[]
    Js = Int[]
    for (i, word) in enumerate(C.words), v in word
        push!(Is, i)
        push!(Js, columns[v])
    end
    return sparse(Is, Js, fill(true, length(Is)), length(C), length(V))
end

"""
    transpose(C::CombinatorialCode)

The code obtained by transposing the matrix form of a code.

Usage: `C1 = transpose(C)` or `C1 = C'`
"""
transpose(C::CombinatorialCode) = CombinatorialCode(transpose(matrix_form(C)))

# This is a function that detects if the code has the empty set:
HasEmptySet(code::CombinatorialCode)=in(emptyset,code)

isvoid(code::CombinatorialCode)=(length(code.words)==0)

isirrelevant(code::CombinatorialCode)=(code.words==[emptyset])

### ITERATION: CombinatorialCode
###### Iteration over all codewords
eltype(::CombinatorialCode{T}) where T = Set{T}
eltype(::Type{CombinatorialCode{T}}) where T = Set{T}
length(CC::CombinatorialCode) = length(CC.words)

###### Julia v0.6 iteration interface:
# start(CC::CombinatorialCode) = 1
# next(CC::CombinatorialCode, state) = (CC.words[state], state+1)
# done(CC::CombinatorialCode, state) = state > length(CC.words)

###### Julia v0.7+ iteration interface:
iterate(CC::CombinatorialCode, state=1) = state > length(CC.words) ? nothing : (CC.words[state], state+1)

###### Iteration over maximal codewords
length(maxC::MaximalSetIterator{CombinatorialCode{T}}) where T = length(maxC.collection.maximal_idx)
###### Julia v0.6 iteration interface:
# start(maxC::MaximalSetIterator{CombinatorialCode{T}}) where T = 1
# function next(maxC::MaximalSetIterator{CombinatorialCode{T}}, state) where T
#     C = maxC.collection
#     return (C.words[C.maximal_idx[state]], state+1)
# end
# done(maxC::MaximalSetIterator{CombinatorialCode{T}}, state) where T = state > length(maxC.collection.maximal_idx)

###### Julia v0.7+ iteration interface:
function iterate(maxC::MaximalSetIterator{CombinatorialCode{T}}, state=1) where T
    if state > length(maxC.collection.maximal_idx)
        return nothing
    end
    C = maxC.collection
    return (C.words[C.maximal_idx[state]], state+1)
end




#DEPRECATED
"""
    BitArrayOfACombinatorialCode(C)

!!! Deprecated
    This function is an alias to [`matrix_form`](@ref), use that instead.
"""
BitArrayOfACombinatorialCode(C::CombinatorialCode) = matrix_form(C)
