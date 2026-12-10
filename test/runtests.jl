using Simplicial
using Test
using LinearAlgebra: rank

@testset "Modern Julia compatibility" begin
    @test isempty(collect(SimplicialComplex([])))
    @test length(SimplicialComplex([[1, 2]])) == 4
    @test intersection_completion(CombinatorialCode([[1], [2]])) ==
          CombinatorialCode([[], [1], [2]])
    sequences = DirectedCodeword.([[1, 2, 3], [1, 3, 2]])
    @test Set(Tuple.(IntersectionsOfSequences(sequences))) == Set([(1, 2), (1, 3)])
    @test isempty(IntersectionsOfSequences(DirectedCodeword[]))
end

@testset "Codes, complexes, and directed filtrations" begin
    C = CombinatorialCode([[], [2], [4], [2, 4]], [2, 4, 7])
    @test size(matrix_form(C)) == (4, 3)
    @test all(.!matrix_form(C)[:, 3])
    @test size(matrix_form(CombinatorialCode([], [2, 4]))) == (0, 2)
    @test Set(cham(C, [2])) == Set([([4], [7]), (Int[], [4, 7])])
    @test_throws ArgumentError cham(C, [99])
    @test isempty(cham(C, [7]))
    @test cham(C, [2, 4]) == [(Int[], [7])]
    @test Matrix(sparse_matrix_form(C)) == matrix_form(C)

    K = SimplicialComplex([[1, 2, 3], [2, 4]])
    @test fvector(K) == [1, 4, 4, 1]
    @test alexander_dual(alexander_dual(K)) == K
    @test EulerCharacteristic(K) == 1
    @test Sample(FiltrationOfSimplicialComplexes(K), 1) == K

    empty_complex = SimplicialComplex([])
    @test isempty(BettiNumbers(empty_complex))
    filtration = FiltrationOfSimplicialComplexes(empty_complex)
    @test push!(filtration, CodeWord([2]), 1) === filtration
    push!(filtration, CodeWord([2, 4]), 2)
    @test filtration.vertices == Set([2, 4])
    @test filtration.dimensions == [0, 1]
    @test isvoid(empty_complex)
    @test Sample(filtration, [2]).birth == [1]
    @test isvoid(Sample(filtration, 0))

    path = SimplicialComplex([[1, 2], [2, 3]])
    @test Matrix(Laplacians(path)[1]) == [1 -1 0; -1 2 -1; 0 -1 1]
    triangle = DirectedComplex([[1, 2, 3]])
    P = GradedPoset(triangle)
    @test P.Nelements == [1, 3, 3, 1]
    @test iszero(BoundaryOperator(P, 1) * BoundaryOperator(P, 2))
    @test dim(DirectedComplex(DirectedCodeword[])) == -2
    empty_filtration = FiltrationOfDirectedComplexes(DirectedCodeword[], Int[])
    @test isempty(FiltrationOfZ2Complexes(empty_filtration).dimensions)
    @test push!(empty_filtration, DirectedCodeword([1, 2]), 1)
    @test empty_filtration.vertices == Set([1, 2])
    F = FiltrationOfDirectedComplexes(DirectedCodeword.([[1, 2], [2, 3], [1, 3]]), [1, 2, 3])
    @test F.vertices == Set([1, 2, 3])
    @test F.birth == [1, 2, 3]
    Z = FiltrationOfZ2Complexes(F)
    Z0 = SkeletonOfFiltration(Z, 0)
    @test Z0.birth == [1, 1, 2]
    @test all(isempty, Z0.boundaries)
    @test Z.dimensions == [0, 0, 1, 0, 1, 1]
    @test_throws ArgumentError SkeletonOfFiltration(Z, 2)
    @test isempty(BettiNumbers(DirectedComplex(DirectedCodeword[])))
    @test isempty(PersistenceIntervals(FiltrationOfDirectedComplexes(DirectedCodeword[[]], [1])))
    if haskey(ENV, "SIMPLICIAL_PHAT") || (Sys.ARCH == :x86_64 && (Sys.islinux() || Sys.isapple()))
        @test BettiNumbers(DirectedComplex([[1, 2], [2, 3], [1, 3]])) == [1, 1]
        digon = DirectedComplex([[1, 2], [2, 1]])
        @test BettiNumbers(digon) == [1, 1]
        @test BettiNumbers_naive_method(digon) == [1, 1]
        @test [size(L, 1) - rank(Matrix(L)) for L in Laplacians(digon)] == [1, 1]
        orders = [[1,2,3], [1,3,2], [2,1,3], [2,3,1], [3,1,2], [3,2,1]]
        @test BettiNumbers(DirectedComplex(orders)) == [1, 0, 2]
        reversed_edge = FiltrationOfDirectedComplexes(DirectedCodeword.([[1, 2], [2, 1]]), [2, 7])
        @test PersistenceIntervals(reversed_edge) == [[2.0 Inf], [7.0 Inf]]
        @test BettiNumbers(triangle, 0) == [1]
        @test BettiNumbers(triangle, 1) == [1, 0]
        intervals = PersistenceIntervals(F)
        @test intervals[1] == [1.0 Inf]
        @test intervals[2] == [3.0 Inf]
        filled = FiltrationOfDirectedComplexes(
            DirectedCodeword.([[1], [2], [1, 2], [2, 3], [1, 3], [1, 2, 3]]), [1, 2, 3, 4, 5, 6])
        bars = PersistenceIntervals(filled)
        @test Set(Tuple.(eachrow(bars[1]))) == Set([(1.0, Inf), (2.0, 3.0)])
        @test bars[2] == [5.0 6.0]
        @test size(bars[3]) == (0, 2)
        skeleton = SkeletonOfFiltration(FiltrationOfZ2Complexes(filled), 1)
        @test PersistenceIntervals(skeleton)[2] == [5.0 Inf]
        @test isempty(PersistenceIntervals(FiltrationOfZ2Complexes(FiltrationOfDirectedComplexes(DirectedCodeword[], Int[]))))
    else
        @info "PHAT runtime tests skipped: no compatible native library"
    end
end

C1 = CombinatorialCode([[], [1], [1,2], [2,3]])
C2 = CombinatorialCode([[], [1], [1,2],[2,3], [2,1]])

@test C1 == C2

CF1 = [Pseudomonomial([1,3],[]), Pseudomonomial([3],[2]), Pseudomonomial([2],[1,3])]

@test CF1 == canonical_form(C1)

C3 = CombinatorialCode([[],[1],[1,2],[2,3],[2]])
C4 = CombinatorialCode([[],[1],[1,2],[2,3],[1,2,3]])

@test intersection_completion(C1) == C3
@test union_completion(C2) == C4

K0 = SimplicialComplex([])

@test isvoid(K0)
@test eltype(eltype(K0)) == TheIntegerType
@test dim(K0) < -1

@test isirrelevant(SimplicialComplex([[]]))

K3 = SimplicialComplex([[1,2],[],[1,3],[2,3]])
@test eltype(eltype(K3)) <: Integer

K1 = SimplicialComplex([[1,2],[2,3]])
K2 = SimplicialComplex(C1)
C5 = CombinatorialCode([[],[1],[2],[3],[1,2],[2,3]])
C6 = CombinatorialCode(K1)

@test dim(K1) == 1
@test K1 == K2
@test K1 == C5

K5 = SimplicialComplex([[1,2,3,4],[2,3,4,5]])

@test dim(K5) == 3

D = SimplicialComplex([[1,2,4],[2,4,5],[1,3,4],[3,4,5]])

@test D == del(K5,[2,3])

L = SimplicialComplex([[4,1],[4,5]])

@test L == link(K5, [2,3])

G1 = polar_complex(C1)
G2 = polar_complex(C2)
G = SimplicialComplex([[-1,-2,-3],[1,-2,-3],[1,2,-3],[-1,2,3]])

@test G1 == G
# @test G1 != G2


C_small = CombinatorialCode([[],[1],[2],[3],[1,2,3]])
m_small, T_small = simplexmap(C_small; check_complete=false, check_max=true)
@test m_small == 4
@test C_small == trunksmorphism(delta(m_small), T_small)

C = CombinatorialCode([[], [2],[3],[1,2],[2,3],[3,4],[1,2,3],[2,3,4],[1,2,3,4]])
m, T = simplexmap(C)
@test C == trunksmorphism(delta(m), T)


# test computing Simplicial Homology
Δ=PoincareHomologyThreeSphere();
β=BettiNumbers(Δ);
@test β==[1,0,0,1]

# Test the computation of persistence intervals of a Dowker complex:

@test Simplicial.TestPersistenceComputationsOfDowkerComplex()
