# Compatibility for the exported, one-based PHAT cell-array format. All
# reduction is performed by the same OAT backend as PersistenceIntervals.
function PHAT_BettiNumbers(D::DirectedComplex, skeleton_dimension=D.dim)
    D.dim < 0 && return Int[]
    cells = FiltrationOfZ2Complexes(FiltrationOfDirectedComplexes(D), skeleton_dimension)
    return [size(group, 1) for group in PersistenceIntervals(cells)]
end

function _complex_from_phat(n::UInt64, A::Matrix{Int64})
    dimensions = Int[]
    boundaries = Vector{Int}[]
    pos = 1
    for cell in 1:n
        pos + 1 <= length(A) && A[pos] == cell || throw(ArgumentError("invalid PHAT cell header"))
        push!(dimensions, A[pos+1])
        stop = findnext(==(-1), vec(A), pos+2)
        isnothing(stop) && throw(ArgumentError("unterminated PHAT boundary list"))
        push!(boundaries, A[pos+2:stop-1])
        pos = stop+1
    end
    pos == length(A)+1 || throw(ArgumentError("extra PHAT cells or entries"))
    return FiltrationOfZ2Complexes(dimensions, maximum(dimensions; init=-2), boundaries,
                                  collect(1:length(dimensions)), length(dimensions))
end

function phat_compute_betti_numbers(n::UInt64, dimension::UInt64, A::Matrix{Int64})
    F = _complex_from_phat(n, A)
    dimension >= F.dim || throw(ArgumentError("dimension smaller than maximum cell dimension"))
    pairs = _oat_pairs(F, F.dim)
    betti = zeros(Int, Int(dimension)+1)
    for i in eachindex(pairs)
        iszero(pairs[i]) && (betti[F.dimensions[i]+1] += 1)
    end
    return betti
end

"""
    compute_PersistenceIntervals_Of_PHAT_array(n, capacity, A; indexbase=1)

Return the finite birth/death cell pairs followed by `-1` and the essential
birth cells. The default one-based IDs match the bundled May 2018 PHAT
library. Use `indexbase=0` for the format of the source-built PHAT library.
"""
function compute_PersistenceIntervals_Of_PHAT_array(n::UInt64, capacity::UInt64, A::Matrix{Int64}; indexbase::Int=1)
    indexbase in (0,1) || throw(ArgumentError("indexbase must be zero or one"))
    shift = 1 - indexbase
    capacity == n+1 || throw(ArgumentError("expected a result length of n+1"))
    F = _complex_from_phat(n, A)
    pairs = _oat_pairs(F, F.dim)
    result = Int[]
    for (i, death) in enumerate(pairs)
        death > 0 && append!(result, (i-shift, death-shift))
    end
    push!(result, -1)
    append!(result, (i-shift for i in findall(iszero, pairs)))
    return result
end
