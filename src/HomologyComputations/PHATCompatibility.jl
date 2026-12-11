# Compatibility for the exported, one-based PHAT cell-array format. All
# reduction is performed by the same OAT backend as PersistenceIntervals.
"""
    PHAT_BettiNumbers(D, skeleton_dimension=D.dim; field=2)

Compute Betti numbers of the requested directed skeleton using OAT.
The name is retained for compatibility. See [`BettiNumbers`](@ref) for fields.
"""
function PHAT_BettiNumbers(D::DirectedComplex, skeleton_dimension=D.dim; field=2)
    modulus = _homology_field(field)
    D.dim < 0 && return Int[]
    F = FiltrationOfDirectedComplexes(D)
    kind = modulus == 2 ? FiltrationOfZ2Complexes : FiltrationOfChainComplexes
    cells = _chain_filtration(F, skeleton_dimension, kind)
    return [size(group, 1) for group in _intervals(cells, cells.dim, 2, modulus)]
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

"""
    phat_compute_betti_numbers(n, dimension, A; field=2)

Compute Betti numbers from an array in the legacy binary PHAT format.
The format fixes the coefficient field to F₂.
"""
function phat_compute_betti_numbers(n::UInt64, dimension::UInt64, A::Matrix{Int64}; field=2)
    _require_binary_field(field)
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
    compute_PersistenceIntervals_Of_PHAT_array(n, capacity, A; indexbase=1, field=2)

Return the finite birth/death cell pairs followed by `-1` and the essential
birth cells. The default one-based IDs match the bundled May 2018 PHAT
library. Use `indexbase=0` for the format of the source-built PHAT library.
The legacy array format fixes the coefficient field to F₂.
"""
function compute_PersistenceIntervals_Of_PHAT_array(n::UInt64, capacity::UInt64, A::Matrix{Int64}; indexbase::Int=1, field=2)
    _require_binary_field(field)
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
