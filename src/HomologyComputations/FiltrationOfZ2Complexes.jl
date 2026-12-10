
"""
The following type encodes a filtration of Z2 chain complexes.
    We are going to use this to compute the homology over Z2.
    Also, note that the conventions are a bit different here then in the GradedPoset type:
    * We do _not_ want to have a cell of dimension (-1) here, so the dimensions are all non-negative numbers.
    * The elements of the posets are ordered _first_ by weight and within the same weight by the dimension.
      In particular, higher-dimensional element may apear earlier if it's weigth is smaller.
    * the convention of how boundaries are reffered to is different from that in the GradedPoset type..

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
function SkeletonOfFiltration(Fz::FiltrationOfZ2Complexes, level)::FiltrationOfZ2Complexes;
Returns the skelton of of the specified level (i.e. only facets whose dimension is at most equal to the level  )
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
function PHATarray(Fz::FiltrationOfZ2Complexes)::Array{Int64,2};
This  utility function formats Fz::FiltrationOfZ2Complexes
into array that can be input into PHAT.
Usage:
A=PHATarray(Fz)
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
