"""
    PersistenceIntervals(filtration, maxdim=Inf; field=2)
    PersistenceIntervals(simplicial_filtration, maxdim, baseFileName; field=2)

Compute ordinary persistent homology through degree `maxdim`. The default
`maxdim=Inf` uses the highest cell dimension. The default `field=2` uses
the finite field F₂. Set `field` to a prime integer up to `2^31 - 1` to use Fₚ,
or set `field=:rational` to use exact coefficients in ℚ.

The result is a [`PersistenceIntervalsType`](@ref). Entry `d+1` contains one
row per positive-length interval in degree `d`, with birth and death in
columns one and two. A death of `Inf` denotes an essential class. Endpoints
are stored as `Float64` regardless of coefficient field. Finite birth and
death steps must be representable exactly in that type.

Use [`FiltrationOfChainComplexes`](@ref) to provide signed integer boundaries.
[`FiltrationOfZ2Complexes`](@ref) inputs use F₂. The legacy filename argument
is accepted for simplicial filtrations.
"""
function PersistenceIntervals end

function _homology_field(field)
    field === :rational && return 0
    field isa Integer && 2 <= field <= typemax(Int32) ||
        throw(ArgumentError("field must be a prime integer up to 2^31 - 1 or :rational"))
    p = Int(field)
    p == 2 && return p
    if iseven(p) || any(d -> iszero(p % d), 3:2:isqrt(p))
        throw(ArgumentError("field must be prime"))
    end
    return p
end

function _require_binary_field(field)
    _homology_field(field) == 2 ||
        throw(ArgumentError("binary boundary data require field=2; use FiltrationOfChainComplexes for signed boundaries"))
    return nothing
end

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
_face_complex(F, celldim::Int) = _face_complex(F, celldim, FiltrationOfZ2Complexes)
_face_complex(F::FiltrationOfSimplicialComplexes{T}, celldim::Int, ::Type{C}) where {T,C} =
    _face_complex(F, celldim, T, C)
_face_complex(F::FiltrationOfDirectedComplexes, celldim::Int, ::Type{C}) where C =
    _face_complex(F, celldim, TheIntegerType, C)

function _ordered_vertices(face::Set, t)
    t >= 1 || throw(ArgumentError("simplicial filtration steps must be positive"))
    return sort!(collect(face))
end

function _ordered_vertices(face::DirectedCodeword, t)
    allunique(face) || throw(ArgumentError("a directed simplex cannot contain repeated vertices"))
    return face
end

function _face_complex(F, celldim::Int, ::Type{T}, ::Type{C}) where {T,C}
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
    boundaries = [_cell_boundary(C, cell, index) for cell in cells]
    return C(Int[length(c)-1 for c in cells], celldim, boundaries,
             Int[first_birth[c] for c in cells], F.depth)
end

function _cell_boundary(::Type{FiltrationOfZ2Complexes}, cell, index)
    return length(cell) <= 1 ? Int[] : [index[f] for f in combinations(cell, length(cell)-1)]
end

function _cell_boundary(::Type{FiltrationOfChainComplexes}, cell, index)
    length(cell) <= 1 && return Pair{Int,Int}[]
    return [index[[cell[i] for i in eachindex(cell) if i != j]] => (isodd(j) ? 1 : -1)
            for j in eachindex(cell)]
end

function _chain_filtration(F, maxdim, ::Type{C}) where C
    highest = _generator_dimension(F)
    highest < 0 && return _empty_chain_filtration(C)
    maxdim == -1 && return _face_complex(F, highest, C)
    (maxdim isa Integer && 0 <= maxdim <= highest) || throw(ArgumentError("maxdim out of bounds"))
    return _face_complex(F, Int(maxdim), C)
end

_empty_chain_filtration(::Type{FiltrationOfZ2Complexes}) =
    FiltrationOfZ2Complexes(Int[], -2, Vector{Int}[], Int[], 0)
_empty_chain_filtration(::Type{FiltrationOfChainComplexes}) =
    FiltrationOfChainComplexes(Int[], -2, Vector{Pair{Int,Int}}[], Int[], 0)

FiltrationOfZ2Complexes(F::FiltrationOfDirectedComplexes, maxdim=-1) =
    _chain_filtration(F, maxdim, FiltrationOfZ2Complexes)

function FiltrationOfChainComplexes(F::Union{FiltrationOfSimplicialComplexes,FiltrationOfDirectedComplexes}, maxdim=-1)
    return _chain_filtration(F, maxdim, FiltrationOfChainComplexes)
end

_coefficient_buffer(::FiltrationOfZ2Complexes) = nothing
_coefficient_buffer(::FiltrationOfChainComplexes) = Int64[]

function _append_boundary!(entries, ::Nothing, boundary, n)
    for face in boundary
        1 <= face <= n || throw(ArgumentError("boundary index outside the filtration"))
        push!(entries, face - 1)
    end
end

function _append_boundary!(entries, coefficients::Vector{Int64}, boundary, n)
    for (face, coefficient) in boundary
        1 <= face <= n || throw(ArgumentError("boundary index outside the filtration"))
        push!(entries, face - 1)
        push!(coefficients, coefficient)
    end
end

function _oat_pairs(F::Union{FiltrationOfZ2Complexes,FiltrationOfChainComplexes}, maxdim::Int, modulus::Int=2)
    n = length(F.dimensions)
    n == length(F.birth) == length(F.boundaries) ||
        throw(ArgumentError("cell dimensions, births and boundaries differ in length"))
    maximum(F.dimensions; init=-2) <= F.dim || throw(ArgumentError("cell dimension exceeds filtration dimension"))
    offsets = Int64[0]
    entries = Int64[]
    coefficients = _coefficient_buffer(F)
    for boundary in F.boundaries
        _append_boundary!(entries, coefficients, boundary, n)
        push!(offsets, length(entries))
    end
    partners = Vector{Int64}(undef, n)
    message = zeros(UInt8, 256)
    Libdl.dlopen(_oat_library()) do lib
        version = ccall(Libdl.dlsym(lib, :simplicial_oat_abi_version), UInt32, ())
        version == 1 || error("Unsupported Simplicial OAT ABI version $version")
        status = if coefficients === nothing
            ccall(Libdl.dlsym(lib, :simplicial_oat_pairs), Cint,
                (UInt64, Ptr{Int64}, Ptr{Int64}, Ptr{Int64}, UInt64, Ptr{Int64},
                 Int64, Ptr{Int64}, Ptr{UInt8}, UInt64),
                n, F.dimensions, F.birth, offsets, length(entries), entries, maxdim,
                partners, message, length(message))
        else
            entry = Libdl.dlsym_e(lib, :simplicial_oat_pairs_field_v1)
            entry == C_NULL && error("This OAT library predates coefficient field selection. Install the current artifact or rebuild the native library.")
            ccall(entry, Cint,
                (UInt64, Ptr{Int64}, Ptr{Int64}, Ptr{Int64}, UInt64, Ptr{Int64}, Ptr{Int64},
                 UInt64, Int64, Ptr{Int64}, Ptr{UInt8}, UInt64),
                n, F.dimensions, F.birth, offsets, length(entries), entries, coefficients,
                modulus, maxdim, partners, message, length(message))
        end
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

function _intervals(F, maxdim::Int, empty_columns::Int, modulus::Int)
    pairs = _oat_pairs(F, maxdim, modulus)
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

function _generator_intervals(F, maxdim, modulus::Int, empty_columns::Int)
    d = _homology_dimension(maxdim, _generator_dimension(F))
    if modulus == 2
        return _intervals(_face_complex(F, d+1), d, empty_columns, modulus)
    end
    return _intervals(_face_complex(F, d+1, FiltrationOfChainComplexes), d, empty_columns, modulus)
end

function PersistenceIntervals(F::FiltrationOfSimplicialComplexes, maxdim=Inf, baseFileName::String="Temp"; field=2)::PersistenceIntervalsType
    return _generator_intervals(F, maxdim, _homology_field(field), 0)
end

function PersistenceIntervals(F::FiltrationOfDirectedComplexes, maxdim=Inf; field=2)::PersistenceIntervalsType
    return _generator_intervals(F, maxdim, _homology_field(field), 2)
end

function PersistenceIntervals(F::FiltrationOfZ2Complexes, maxdim=Inf; field=2)::PersistenceIntervalsType
    _require_binary_field(field)
    return _intervals(F, _homology_dimension(maxdim, F.dim), 2, 2)
end

function PersistenceIntervals(F::FiltrationOfChainComplexes, maxdim=Inf; field=2)::PersistenceIntervalsType
    return _intervals(F, _homology_dimension(maxdim, F.dim), 2, _homology_field(field))
end

"""
    BettiNumbers(K; field=2)
    BettiNumbers(directed_complex, maxdim=Inf; field=2)

Compute ordinary Betti numbers of a single complex. The entry `d+1` is the
Betti number in degree `d`. For a directed complex, `maxdim` caps the
reported degrees. Choose the finite field F₂ (default), a prime integer
`field=p` up to `2^31 - 1` for Fₚ, or `field=:rational` for exact ℚ.
See [`PersistenceIntervals`](@ref) for filtered input.
"""
function BettiNumbers(K::AbstractSimplicialComplex; field=2)::Vector{Int}
    return [size(bars, 1) for bars in PersistenceIntervals(FiltrationOfSimplicialComplexes(K); field)]
end

function BettiNumbers(K::DirectedComplex, maxdim=Inf; field=2)::Vector{Int}
    modulus = _homology_field(field)
    K.dim < 0 && return Int[]
    if maxdim != Inf && !(maxdim isa Integer && 0 <= maxdim <= K.dim)
        throw(ArgumentError("invalid homology dimension"))
    end
    return [size(bars, 1) for bars in _generator_intervals(FiltrationOfDirectedComplexes(K), maxdim, modulus, 2)]
end

"""
    DowkerPersistentintervals(A, maxdensity=1, maxdim=Inf, baseFileName="Temp"; field=2)

Return `(intervals, graph_density)` for the [`DowkerComplex`](@ref) of `A`.
`maxdensity` truncates the filtration, and `maxdim` bounds the homology
degree. Each entry in `graph_density` corresponds to one retained filtration
step. Choose F₂ (default), a prime integer `field=p` up to `2^31 - 1` for Fₚ,
or `field=:rational` for exact ℚ.
"""
function DowkerPersistentintervals(A, maxdensity=1, maxdim=Inf, baseFileName::String="Temp"; field=2)
    filtration, density = DowkerComplex(A, maxdensity)
    return PersistenceIntervals(filtration, maxdim, baseFileName; field), density
end









"""
    Intervals2Bettis(intervals, nsteps, maxdim=max(0, length(intervals)-1))

Return an integer matrix of Betti numbers in positive degrees at integer
filtration steps `1:nsteps`. Entry `[d, step]` counts intervals in degree
`d` with `birth <= step < death`. The coefficient field comes from the
provided persistence intervals.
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
