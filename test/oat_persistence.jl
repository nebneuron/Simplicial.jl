using Random

# Independent, left-to-right binary column reduction for small test fixtures.
# On PR #34 the same 63 directed families agreed with native PHAT.
function expected_bars(facets, births)
    first_time = Dict{Tuple, Int}()
    for (word,t) in zip(facets,births)
        for bits in 1:(2^length(word)-1)
            face = Tuple(word[i] for i in eachindex(word) if !iszero(bits & (1 << (i-1))))
            first_time[face] = min(t,get(first_time,face,t))
        end
    end
    cells = sort(collect(keys(first_time)); by=f -> (first_time[f],length(f),f))
    index = Dict(f => i for (i,f) in enumerate(cells))
    pivots = Dict{Int,BitSet}()
    births_idx = BitSet()
    result = [Tuple{Float64,Float64}[] for _ in 1:maximum(length,cells)]
    for (j,face) in enumerate(cells)
        col = BitSet()
        if length(face)>1
            for i in eachindex(face)
                symdiff!(col, (index[Tuple(v for (k,v) in enumerate(face) if k != i)],))
            end
        end
        while !isempty(col) && haskey(pivots,maximum(col))
            symdiff!(col,pivots[maximum(col)])
        end
        if isempty(col)
            push!(births_idx,j)
        else
            i = maximum(col)
            pivots[i] = col
            delete!(births_idx,i)
            b,d = first_time[cells[i]], first_time[face]
            b < d && push!(result[length(cells[i])],(b,d))
        end
    end
    for i in births_idx
        push!(result[length(cells[i])],(first_time[cells[i]],Inf))
    end
    return sort!.(result)
end
orders = [[2,5,9],[2,9,5],[5,2,9],[5,9,2],[9,2,5],[9,5,2]]
@testset "All nonempty triangle permutation families" begin
    for mask in 1:63
        fs = orders[[!iszero(mask & (1 << (i-1))) for i in eachindex(orders)]]
        ts = [mod(2*i+3,5) for i in eachindex(fs)]
        reference = expected_bars(fs,ts)
        actual = PersistenceIntervals(FiltrationOfDirectedComplexes(DirectedCodeword.(fs), ts))
        @test [sort(Tuple.(eachrow(m))) for m in actual] == reference
        @test BettiNumbers(DirectedComplex(fs)) == [count(x->isinf(x[2]), bars) for bars in reference]
    end
end

@testset "General simplicial filtrations" begin
    rng = MersenneTwister(3711)
    for _ in 1:30
        fs = [sort!(unique(rand(rng, -3:5, rand(rng, 1:6)))) for _ in 1:10]
        ts = rand(rng, 1:5, length(fs))
        F = FiltrationOfSimplicialComplexes(CodeWord.(fs), ts, CodeWord(Iterators.flatten(fs)))
        expected = expected_bars(fs, ts)
        @test [sort(Tuple.(eachrow(m))) for m in PersistenceIntervals(F)] == expected
        @test [sort(Tuple.(eachrow(m))) for m in PersistenceIntervals(F, 1)] == expected[1:2]
    end

    sphere = SimplicialComplex([[1,2,3],[1,2,4],[1,3,4],[2,3,4]])
    @test BettiNumbers(sphere) == [1,0,1]
    @test BettiNumbers(TwoTorus()) == [1,2,1]
    @test BettiNumbers(KleinBottle()) == [1,2,1]
    @test BettiNumbers(DirectedComplex(KleinBottle())) == [1,2,1]
    # Minimal six-vertex triangulation of RP²; the two positive-degree
    # classes distinguish F₂ from characteristic-zero homology.
    rp2 = SimplicialComplex([[1,2,3],[1,2,4],[1,3,5],[1,4,6],[1,5,6],
                             [2,3,6],[2,4,5],[2,5,6],[3,4,5],[3,4,6]])
    @test BettiNumbers(rp2) == [1,1,1]
    @test isempty(BettiNumbers(IrrelevantComplex()))
    @test isempty(BettiNumbers(VoidComplex()))
    @test isempty(PersistenceIntervals(FiltrationOfSimplicialComplexes(VoidComplex()), 2))

    F = FiltrationOfSimplicialComplexes(CodeWord.([[-9,4],[-9,4],[4,7],[-9,7],[-9,4,7]]),
                                        [3,1,1,2,4], CodeWord([-9,4,7]))
    bars = PersistenceIntervals(F, 3, joinpath("unused directory", "arbitrary prefix"))
    @test bars[1] == [1.0 Inf]
    @test bars[2] == [2.0 4.0]
    @test size(bars[3]) == size(bars[4]) == (0,0)
    sorted_F = FiltrationOfSimplicialComplexes(CodeWord.([[1,2],[2,3],[1,3],[1,2,3]]), [1,1,2,4])
    curve = Intervals2Bettis(PersistenceIntervals(sorted_F), 4, 1)
    @test curve == [0 1 1 0]
    @test vec(curve) == [BettiNumbers(Sample(sorted_F, t))[2] for t in 1:4]
    @test PersistenceIntervals(F, 0) == bars[1:1]
    @test_throws ArgumentError PersistenceIntervals(F, -1)
    @test_throws ArgumentError PersistenceIntervals(F, NaN)
    @test_throws ArgumentError PersistenceIntervals(F, 1.5)
end

@testset "Explicit F₂ chains and low-level compatibility" begin
    F = FiltrationOfZ2Complexes([0,0,1,1,2], 2,
          [Int[],Int[],[2,1],[1,2],[4,3]], [0,0,1,3,6], 6)
    expected = [[0.0 1.0; 0.0 Inf], [3.0 6.0], zeros(0,2)]
    @test PersistenceIntervals(F) == expected
    @test PersistenceIntervals(F, 1) == expected[1:2]
    A = PHATarray(F)
    @test F.boundaries[5] == [4,3]
    @test phat_compute_betti_numbers(UInt64(5), UInt64(2), A) == [1,0,0]
    # Bundled PHAT returned one-based endpoints. A source build returned zero-based IDs.
    @test compute_PersistenceIntervals_Of_PHAT_array(UInt64(5), UInt64(6), A) == [2,3,4,5,-1,1]
    @test compute_PersistenceIntervals_Of_PHAT_array(UInt64(5), UInt64(6), A; indexbase=0) == [1,2,3,4,-1,0]
    @test_throws ArgumentError compute_PersistenceIntervals_Of_PHAT_array(UInt64(5), UInt64(3), A)
    @test_throws ArgumentError phat_compute_betti_numbers(UInt64(2), UInt64(1), A)
    @test_throws ArgumentError PersistenceIntervals(FiltrationOfDirectedComplexes([DirectedCodeword([1,1])], [2]))
    loop = FiltrationOfZ2Complexes([0,1], 1, [Int[],[1,1]], [2,2], 2)
    @test PersistenceIntervals(loop) == [[2.0 Inf],[2.0 Inf]]
    @test PHAT_BettiNumbers(DirectedComplex([[1,2,3]]), 1) == [1,1]

    for invalid in (
        FiltrationOfZ2Complexes([0,1],1,[Int[],[3]],[1,2],2),
        FiltrationOfZ2Complexes([0,2],2,[Int[],[1]],[1,2],2),
        FiltrationOfZ2Complexes([0,1,2],2,[Int[],[1],[2]],[1,1,1],1),
        FiltrationOfZ2Complexes([0,1],1,[Int[],[1]],[2,1],2),
        FiltrationOfZ2Complexes([0,1],1,[Int[]],[1,2],2),
    )
        @test_throws ArgumentError PersistenceIntervals(invalid)
    end
    tasks = [Threads.@spawn PersistenceIntervals(F) for _ in 1:8]
    GC.gc()
    @test all(task -> fetch(task) == expected, tasks)
end

# The pre-existing signed boundary operators give an independent construction
# of the dual cochain complex. Reduce its transposed integer matrices over F₂.
function binary_rank(matrix)
    A = isodd.(Matrix(matrix))
    rank = 0
    for j in axes(A, 2)
        pivot = findfirst(i -> A[i,j], rank+1:size(A,1))
        isnothing(pivot) && continue
        row = rank + pivot
        rank += 1
        A[[rank,row],:] = A[[row,rank],:]
        for i in rank+1:size(A,1)
            A[i,j] && (A[i,:] .= xor.(A[i,:], A[rank,:]))
        end
    end
    return rank
end

@testset "Directed cohomology dimensions over F₂" begin
    for D in (DirectedComplex([[1,2],[2,1]]), DirectedComplex(orders),
              DirectedComplex(KleinBottle()), DirectedComplex(TwoTorus()))
        P = GradedPoset(D)
        delta = [transpose(BoundaryOperator(P, k)) for k in 1:P.dim]
        @test all(iszero(mod.(delta[i+1] * delta[i], 2)) for i in 1:length(delta)-1)
        # H^k = ker(δ^k) / im(δ^{k-1}); the ordinary complex starts at C^0.
        ranks = [0; binary_rank.(delta); 0]
        cohomology = [P.Nelements[k+2] - ranks[k+1] - ranks[k+2] for k in 0:P.dim]
        @test BettiNumbers(D) == cohomology
    end
end

@testset "Directed vertices and empty skeleta" begin
    K = SimplicialComplex([[1,2]], [1,2,9])
    D = DirectedComplex(K)
    @test vertices(K) == Set([1,2,9])
    @test D.vertices == Set([1,2])
    @test GradedPoset(D).Nelements == [1,2,1]
    @test BettiNumbers(K) == BettiNumbers(D) == BettiNumbers_naive_method(D) == [1,0]
    @test [size(L,1) - rank(Matrix(L)) for L in Laplacians(D)] == [1,0]

    for F in (FiltrationOfDirectedComplexes(DirectedCodeword[], Int[]),
              FiltrationOfDirectedComplexes(DirectedCodeword[[]], [7])), d in (-1, 0, 2)
        Z = FiltrationOfZ2Complexes(F, d)
        @test (Z.dim, Z.depth) == (-2, 0)
        @test isempty(Z.dimensions) && isempty(Z.boundaries) && isempty(Z.birth)
        @test isempty(PersistenceIntervals(Z))
    end
end

@testset "Representable interval endpoints" begin
    t = 2^53
    chain(birth, death) = FiltrationOfZ2Complexes([0,1], 1, [Int[],[1]], [birth,death], death)
    @test PersistenceIntervals(chain(t, t+2))[1] == [Float64(t) Float64(t+2)]
    @test_throws ArgumentError PersistenceIntervals(chain(t, t+1))
    @test_throws ArgumentError PersistenceIntervals(chain(t+1, t+2))
    @test_throws ArgumentError PersistenceIntervals(chain(t, typemax(Int)))
end

@testset "Mutable filtration generator dimensions" begin
    directed = FiltrationOfDirectedComplexes(DirectedCodeword.([[1,2],[2,1]]), [1,2])
    simplicial = FiltrationOfSimplicialComplexes(CodeWord.([[1,2],[2,3],[1,3]]), [1,1,2])
    for F in (directed, simplicial)
        @test PersistenceIntervals(F)[2] == [2.0 Inf]
        F.dimensions .= 0
        @test_throws ArgumentError PersistenceIntervals(F)
        @test_throws ArgumentError PersistenceIntervals(F, 0)
        F.dimensions .= 1
        @test PersistenceIntervals(F)[2] == [2.0 Inf]
        pop!(F.dimensions)
        @test_throws ArgumentError PersistenceIntervals(F)
    end
    @test_throws ArgumentError FiltrationOfZ2Complexes(directed, 0)
    empty_directed = FiltrationOfDirectedComplexes(DirectedCodeword[], Int[])
    push!(empty_directed.dimensions, 0)
    @test_throws ArgumentError FiltrationOfZ2Complexes(empty_directed)
end
