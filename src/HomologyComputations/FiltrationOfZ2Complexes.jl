
"""
    FiltrationOfZ2Complexes(dimensions, dim, boundaries, birth, depth)
    FiltrationOfZ2Complexes(F::FiltrationOfDirectedComplexes, maxdim=-1)

Store a filtered chain complex over F₂. Each boundary lists one-based cell
indices with coefficient one. Repeated indices cancel modulo two. Cells have
nonnegative dimensions and are ordered by birth, with each boundary cell
preceding its coface. Use [`FiltrationOfChainComplexes`](@ref) for signed
boundaries and other coefficient fields.

For a directed filtration, generate the unsigned boundaries through cell
dimension `maxdim`. The default `-1` includes every cell dimension.
"""
struct FiltrationOfZ2Complexes

  dimensions::Array{Int,1} # this is the list of dimensions of the graded poset.
                           # Here length(dimensions) is equal to the total number of elements in the poset.
                           # dimensions[i] is the dimension of the current element
                           # This can not be smaller then -1 (corresponding to the empty set)

  dim::Int   # the maximun of dimensions

  boundaries::Array{Array{Int,1},1} # this is a list of boundaries for each poset element.
                                    # For the i-th element, boundaries[i] lists all the boundaries, note that each element in boundaries[i] is smaller then i.
                                    # The length of this array is the same as length(dimensions)

  birth::Array{Int,1}               # The birth times of each element. The length of this array is the same as length(dimensions)

  depth::Int                        # this is the depth of filtration, i.e. the total  number of filtration levels


  function FiltrationOfZ2Complexes(dimensions, dim, boundaries, birth, depth);
    return new(dimensions, dim, boundaries, birth, depth)
  end

end  # type FiltrationOfZ2Complexes

"""
    FiltrationOfChainComplexes(dimensions, boundaries, birth)
    FiltrationOfChainComplexes(filtration, maxdim=-1)

Store a filtered chain complex with signed integer boundary coefficients.
Each boundary is a vector of `cell => coefficient` pairs with one-based cell
indices. Cells have nonnegative dimensions and are ordered by birth, with
each boundary cell preceding its coface and having degree one lower.
Coefficients for repeated indices are added in the chosen field. The
boundary must square to zero over that field.

Pass the result to [`PersistenceIntervals`](@ref) with `field=p` for a prime
field or `field=:rational` for exact ℚ. The input coefficients remain integers
in both cases. Over Fₚ they are reduced modulo `p`.

For a simplicial or directed filtration, the constructor generates oriented
boundaries through cell dimension `maxdim`. The default `-1` includes every
cell dimension. The boundaries use increasing vertex order for ordinary
simplices and the given vertex order for directed simplices.
"""
struct FiltrationOfChainComplexes
    dimensions::Vector{Int}
    dim::Int
    boundaries::Vector{Vector{Pair{Int,Int}}}
    birth::Vector{Int}
    depth::Int
end

function FiltrationOfChainComplexes(dimensions, boundaries, birth)
    length(dimensions) == length(boundaries) == length(birth) ||
        throw(ArgumentError("cell dimensions, births and boundaries differ in length"))
    degrees = collect(Int, dimensions)
    columns = [collect(Pair{Int,Int}, column) for column in boundaries]
    births = collect(Int, birth)
    return FiltrationOfChainComplexes(degrees, maximum(degrees; init=-2), columns,
                                      births, maximum(births; init=0))
end


"""
    SkeletonOfFiltration(F::FiltrationOfZ2Complexes, level)

Return the binary chain filtration restricted to cells of dimension at
most `level`, preserving their birth steps and renumbering boundary
indices within the retained cells.
"""
function SkeletonOfFiltration(Fz::FiltrationOfZ2Complexes, level)::FiltrationOfZ2Complexes;
  level == Fz.dim && return Fz
  0 <= level < Fz.dim || throw(ArgumentError("Skeleton dimension out of bounds"))
  keep = Fz.dimensions .<= level
  new_indices = cumsum(keep)
  boundaries = [new_indices[boundary] for boundary in Fz.boundaries[keep]]
  return FiltrationOfZ2Complexes(Fz.dimensions[keep], level, boundaries, Fz.birth[keep], Fz.depth)
end


"""
    PHATarray(Fz::FiltrationOfZ2Complexes)

Encode a binary chain filtration as a one-row `Matrix{Int64}` in the legacy
PHAT format. Each cell contributes its one-based ID, its dimension, the
one-based IDs in its boundary, and the terminator `-1`. The cell order
encodes the filtration order.
"""
function PHATarray(Fz::FiltrationOfZ2Complexes)::Array{Int64,2};
    cells = Int64[]
    for (id, d) in enumerate(Fz.dimensions)
        append!(cells, (id, d))
        append!(cells, sort(Fz.boundaries[id]))
        push!(cells, -1)
    end
    return reshape(cells, 1, :)
end




function show(io::IO, F::FiltrationOfZ2Complexes)
    print(io, "Filtered F₂ chain complex with ", length(F.birth), " cells and maximum dimension ", F.dim)
end

function show(io::IO, ::MIME"text/plain", F::FiltrationOfZ2Complexes)
    show(io, F)
    println(io, "\ncell | birth | dimension | boundary")
    for i in eachindex(F.birth, F.dimensions, F.boundaries)
        println(io, i, " | ", F.birth[i], " | ", F.dimensions[i], " | ", F.boundaries[i])
    end
end
