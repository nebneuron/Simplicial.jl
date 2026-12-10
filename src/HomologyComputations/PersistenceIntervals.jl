"""
    PersistenceIntervals(filtration, maxdim=Inf, baseFileName="Temp")

Compute ordinary persistent homology over F₂. Entry `d+1` contains the
birth and death of each positive-length interval in dimension `d`. An
infinite death denotes an essential class. For a simplicial filtration the
legacy third argument is accepted for compatibility. Computation uses no files.
"""
function PersistenceIntervals end

function _homology_dimension(maxdim, highest)
    maxdim == Inf && return max(-1, highest)
    (maxdim isa Real && isinteger(maxdim) && 0 <= maxdim < typemax(Int) - 2) ||
        throw(ArgumentError("maxdim must be a nonnegative integer or Inf"))
    return Int(maxdim)
end

# Both generator filtration types are mutable, including their cached dimensions.
function _generator_dimension(F)
    length(F.faces) == length(F.birth) == length(F.dimensions) ||
        throw(ArgumentError("faces, births and dimensions differ in length"))
    highest = -2
    for (i, face) in enumerate(F.faces)
        d = length(face) - 1
        F.dimensions[i] == d ||
            throw(ArgumentError("stored dimension of generator $i is $(F.dimensions[i]), expected $d"))
        highest = max(highest, d)
    end
    return highest
end

# Generate only the requested skeleton. For ordered simplices each face is a
# subsequence. Opposite vertex orders therefore remain distinct cells.
_face_complex(F::FiltrationOfSimplicialComplexes{T}, celldim::Int) where T = _face_complex(F, celldim, T)
_face_complex(F::FiltrationOfDirectedComplexes, celldim::Int) = _face_complex(F, celldim, TheIntegerType)

function _ordered_vertices(face::Set, t)
    t >= 1 || throw(ArgumentError("simplicial filtration steps must be positive"))
    return sort!(collect(face))
end

function _ordered_vertices(face::DirectedCodeword, t)
    allunique(face) || throw(ArgumentError("a directed simplex cannot contain repeated vertices"))
    return face
end

function _face_complex(F, celldim::Int, ::Type{T}) where T
    # Combinations allocate each key. Once inserted, keys are never mutated.
    first_birth = Dict{Vector{T},Int}()
    for (facet, t) in zip(F.faces, F.birth)
        vertices = _ordered_vertices(facet, t)
        for k in 1:min(length(vertices), celldim + 1)
            for face in combinations(vertices, k)
                first_birth[face] = min(t, get(first_birth, face, t))
            end
        end
    end
    cells = sort!(collect(keys(first_birth)), by=c -> (first_birth[c], length(c), c))
    index = Dict{Vector{T},Int}(c => i for (i,c) in enumerate(cells))
    boundaries = Vector{Vector{Int}}(undef, length(cells))
    for (i, cell) in enumerate(cells)
        boundaries[i] = length(cell) <= 1 ? Int[] :
            [index[f] for f in combinations(cell, length(cell)-1)]
    end
    return FiltrationOfZ2Complexes(Int[length(c)-1 for c in cells], celldim,
                                  boundaries, Int[first_birth[c] for c in cells], F.depth)
end

function FiltrationOfZ2Complexes(F::FiltrationOfDirectedComplexes, maxdim=-1)
    highest = _generator_dimension(F)
    if highest < 0
        return FiltrationOfZ2Complexes(Int[], -2, Vector{Int}[], Int[], 0)
    end
    maxdim == -1 && return _face_complex(F, highest)
    (maxdim isa Integer && 0 <= maxdim <= highest) || throw(ArgumentError("maxdim out of bounds"))
    return _face_complex(F, Int(maxdim))
end

function _oat_pairs(F::FiltrationOfZ2Complexes, maxdim::Int)
    n = length(F.dimensions)
    n == length(F.birth) == length(F.boundaries) ||
        throw(ArgumentError("cell dimensions, births and boundaries differ in length"))
    maximum(F.dimensions; init=-2) <= F.dim || throw(ArgumentError("cell dimension exceeds filtration dimension"))
    offsets = Int64[0]
    entries = Int64[]
    for boundary in F.boundaries
        for face in boundary
            1 <= face <= n || throw(ArgumentError("boundary index outside the filtration"))
            push!(entries, face - 1)
        end
        push!(offsets, length(entries))
    end
    partners = Vector{Int64}(undef, n)
    message = zeros(UInt8, 256)
    Libdl.dlopen(_oat_library()) do lib
        version = ccall(Libdl.dlsym(lib, :simplicial_oat_abi_version), UInt32, ())
        version == 1 || error("Unsupported Simplicial OAT ABI version $version")
        status = ccall(Libdl.dlsym(lib, :simplicial_oat_pairs), Cint,
            (UInt64, Ptr{Int64}, Ptr{Int64}, Ptr{Int64}, UInt64, Ptr{Int64},
             Int64, Ptr{Int64}, Ptr{UInt8}, UInt64),
            n, F.dimensions, F.birth, offsets, length(entries), entries, maxdim,
            partners, message, length(message))
        if status != 0
            stop = something(findfirst(iszero, message), length(message)+1)
            reason = String(message[1:stop-1])
            status == 1 && throw(ArgumentError(reason))
            error(reason)
        end
    end
    return partners
end

function _interval_endpoint(time::Int)
    value = Float64(time)
    # Julia compares floats to integers exactly, including near typemax(Int).
    value == time || throw(ArgumentError("interval endpoint $time cannot be represented exactly as Float64"))
    return value
end

function _intervals(F::FiltrationOfZ2Complexes, maxdim::Int, empty_columns::Int)
    pairs = _oat_pairs(F, maxdim)
    isempty(pairs) && return PersistenceIntervalsType()
    bars = [Tuple{Int,Union{Int,Nothing}}[] for _ in 0:maxdim]
    for (i, p) in enumerate(pairs)
        p < 0 && continue
        birth = F.birth[i]
        death = iszero(p) ? nothing : F.birth[p]
        birth == death && continue
        push!(bars[F.dimensions[i]+1], (birth, death))
    end
    return map(bars) do group
        isempty(group) && return zeros(0, empty_columns)
        sort!(group, by=b -> (b[1], isnothing(b[2]), something(b[2], 0)))
        hcat([_interval_endpoint(birth) for (birth, _) in group],
             [isnothing(death) ? Inf : _interval_endpoint(death) for (_, death) in group])
    end
end

function PersistenceIntervals(F::FiltrationOfSimplicialComplexes, maxdim=Inf, baseFileName::String="Temp")::PersistenceIntervalsType
    d = _homology_dimension(maxdim, _generator_dimension(F))
    return _intervals(_face_complex(F, d+1), d, 0)
end

function PersistenceIntervals(F::FiltrationOfDirectedComplexes, maxdim=Inf)::PersistenceIntervalsType
    d = _homology_dimension(maxdim, _generator_dimension(F))
    return _intervals(_face_complex(F, d+1), d, 2)
end

function PersistenceIntervals(F::FiltrationOfZ2Complexes, maxdim=Inf)::PersistenceIntervalsType
    return _intervals(F, _homology_dimension(maxdim, F.dim), 2)
end

"""Compute the ordinary Betti numbers over F₂, starting with dimension zero."""
function BettiNumbers(K::AbstractSimplicialComplex)::Vector{Int}
    return [size(bars, 1) for bars in PersistenceIntervals(FiltrationOfSimplicialComplexes(K))]
end

function BettiNumbers(K::DirectedComplex, maxdim=Inf)::Vector{Int}
    K.dim < 0 && return Int[]
    if maxdim != Inf && !(maxdim isa Integer && 0 <= maxdim <= K.dim)
        throw(ArgumentError("invalid homology dimension"))
    end
    return [size(bars, 1) for bars in PersistenceIntervals(FiltrationOfDirectedComplexes(K), maxdim)]
end

"""
    DowkerPersistentintervals(A,maxdensity=1,maxdim=Inf,baseFileName="Temp")

    Usage: Intervals, GraphDensity=DowkerPersistentintervals(A, maxdensity,maxdim);

    This function computes persistent intervals of a Dowker complex of a matrix A
    maxdensity is a real number in the interval (0,1] that 'truncates' the filtration at the graph density maxdensity
    maxdim is the maximal dimension of the homology that we want to compute
"""
function  DowkerPersistentintervals(A,maxdensity=1,maxdim=Inf,baseFileName::String="Temp")
  N_vertices=size(A,1);
  D, GraphDensity=DowkerComplex(A,maxdensity);
  return PersistenceIntervals(D, maxdim, baseFileName),  GraphDensity;
end









"""
    Intervals2Bettis(intervals, nsteps, maxdim=length(intervals)-1)

Return the Betti numbers in positive degrees at each filtration step. Row
`d` contains the curve for degree `d`. A bar is alive from birth up to,
and excluding, its death step.
"""
function Intervals2Bettis(intervals::PersistenceIntervalsType, nsteps::Int, maxdim::Int=-2)::Matrix{Int}
    maxdim == -2 && (maxdim = max(0, length(intervals)-1))
    0 <= maxdim <= max(0, length(intervals)-1) || throw(ArgumentError("invalid homology dimension"))
    nsteps >= 0 || throw(ArgumentError("number of steps must be nonnegative"))
    bettis = zeros(Int, maxdim, nsteps)
    for d in 1:maxdim, (birth, death) in eachrow(intervals[d+1])
        for step in 1:nsteps
            birth <= step < death && (bettis[d,step] += 1)
        end
    end
    return bettis
end
