"""
    DirectedCodeword

Vector of `Int16` vertex labels in the order of a directed face.
"""
const DirectedCodeword = Vector{TheIntegerType}

"Empty directed face as a `DirectedCodeword`. Use a new vector for mutable inputs."
const EmptyDirectedCodeword=DirectedCodeword();

"""
    issubsequence(a, b)

Return whether the vertices of `a` occur in order in `b`.
For example, `issubsequence([2, 4], [2, 3, 4])` is `true`.
"""
function issubsequence(a::AbstractVector{<:Integer}, b::AbstractVector{<:Integer})
    length(a) > length(b) && return false
    remaining = iterate(a)
    for vertex in b
        remaining === nothing && return true
        next_vertex, state = remaining
        vertex == next_vertex && (remaining = iterate(a, state))
    end
    return remaining === nothing
end





"""
    DirectedComplex(faces)
    DirectedComplex(K::SimplicialComplex)
    DirectedComplex(A::Union{Matrix{Float64},Matrix{Int}})

Construct a complex whose faces are the subsequences of the given ordered
faces. Supply a vector of `DirectedCodeword` values or a vector of `Vector{Int}`
values. A face must use distinct vertex labels. Vertex order distinguishes
faces such as `[1, 2]` and `[2, 1]`. Use `face in D` to test membership.

Constructing from a simplicial complex orders each facet by increasing vertex
label. Constructing from a matrix uses the column permutation that sorts each
row, as returned by [`Matrix2Permutations`](@ref).
"""
mutable struct DirectedComplex
    facets::Array{DirectedCodeword,1}  # the maximal faces ordered by the weights (in the increasing order)
    dimensions::Array{Int,1} # the dimensions of the facets (ith dimension corresponds to the ith facet in facets)
    dim::Int  # the dimension of maximum face (=-1 if only the empty set, =-2 if this is NULL)
    Nwords::Int  # total number of facets in the code (=0 if the complex is just the empty set, -1 if Null)
    vertices::CodeWord 	# the set of all vertices that show up in the simplicial complex
"This is the constructor for the DirectedComplex type."
     function DirectedComplex(ListOfSequences::Array{DirectedCodeword,1})
             if isempty(ListOfSequences) # This is the case of the void (or null) Complex
                 new(DirectedCodeword[], Int[], -2, 0, CodeWord())
             elseif ListOfSequences==[DirectedCodeword([])]  #  the irrelevant complex with empty vertex set
                 new(ListOfSequences,[-1],-1,1,CodeWord())
             else
                 # First, we sort the facets by legth:
                 facets=sort(ListOfSequences, by=length); Nfacets=length(facets)
                 # After ordering by length, check from first to last whether it is included in some later sequence
                 redundant_word_indexes=Int[]
                 for i=1:Nfacets
                          for j=i+1:Nfacets
                               if issubsequence(facets[i], facets[j])
                                   push!(redundant_word_indexes, i)
                                   break
                               end
                          end
                 end
                 ## delete words[i], where i are the indices found above
                 deleteat!(facets, redundant_word_indexes)
                 ## union one by one the entries of facets using for loop
                 vertices=CodeWord([]); for i=1:length(facets); union!(vertices, facets[i]); end
                 ## dimensions is the array of dimensions of each words in facets
                 dimensions=Int[length(facets[i])-1 for i=1:length(facets)]
                 dim=length(facets[end])-1
                 new(facets, dimensions, dim, length(facets),vertices)
             end
         end
" This constructor handles the case when ListOfSequences is a list of integers "
DirectedComplex(ListOfSequences::Array{Array{Int64,1},1}) =DirectedComplex(map(DirectedCodeword,ListOfSequences))::DirectedComplex        
        
"""
This constructor transforms a simplicial complex into the appropriate directed complex,
where each SimplicialComplex is ordered according to the ordering of the integers
Usage:
D=DirectedComplex(Δ) ;
Note that here we do not check Δ for sanity
"""
function DirectedComplex(Δ::SimplicialComplex)::DirectedComplex
    isvoid(Δ) && return DirectedComplex(DirectedCodeword[])
    words = DirectedCodeword[sort!(collect(face)) for face in Δ.facets]
    # An ambient label outside every facet is not a directed zero-cell.
    return new(words, copy(Δ.dimensions), Δ.dim, Δ.Nwords, CodeWord(Iterators.flatten(words)))
end
end

"The dimension of a complex"
 dim(D::DirectedComplex)=D.dim::Int;


function show(io::IO, D::DirectedComplex)
    print(io, dim(D), "-dimensional directed complex on ", length(D.vertices), " vertices with ", length(D.facets), " facets")
end
# function show(io::IO, D::DirectedComplex)
#     if !get(io, :compact, false)
#         println(io, typeof(D))
#     end
#     print(io, "$(dim(D))-dimensional directed complex on $(length(D.vertices)) vertices {$(join(sort(Int.(collect(D.vertices))),','))}
#      with $(length(D.facets)) facets")
#     if !get(io, :compact, false)
#         println(io)
#         println(io, "    V = {$(join(sort(collect(D.vertices)), ", "))}")
#         println(io, "max D = {$(join(collect(map(x->Int.(x),D.facets)),", "))}")
#     end
# end

"""
    Matrix2Permutations(A::Matrix)

Return the distinct row orderings of `A` as a matrix of one-based column
indices. Each row comes from `sortperm` applied to the corresponding input row,
so tied values are ordered by increasing column index.
"""
function  Matrix2Permutations(A::Matrix)::Matrix{Int}
    RowOrdering = zeros(Int,size(A));
    for i=1: size(A,1); RowOrdering[i,:]= sortperm(A[i,:])  ; end
    return  (VERSION < v"0.7.0")  ? unique(RowOrdering,1)  :  unique(RowOrdering, dims=1)
end # function  Matrix2Permutations(A)



function DirectedComplex(A::Union{Matrix{Float64},Matrix{Int}})::DirectedComplex
  RowOrdering=Matrix2Permutations(A);
  return DirectedComplex([DirectedCodeword(RowOrdering[i,:]) for i=1:size(RowOrdering,1)])
end
