@testset "Homology coefficient fields" begin
    facets = [[1,2,3], [1,2,4], [1,3,5], [1,4,6], [1,5,6],
              [2,3,6], [2,4,5], [2,5,6], [3,4,5], [3,4,6]]
    K = SimplicialComplex(facets)
    D = DirectedComplex(facets)
    F = FiltrationOfSimplicialComplexes(K)
    directed = FiltrationOfDirectedComplexes(D)
    @test BettiNumbers(K) == BettiNumbers(K; field=2) == [1, 1, 1]
    @test BettiNumbers(D) == [1, 1, 1]

    for field in (3, 5, typemax(Int32), :rational)
        @test @inferred(BettiNumbers(K; field)) == [1, 0, 0]
        @test BettiNumbers(D; field) == [1, 0, 0]
        @test BettiNumbers(D, 1; field) == [1, 0]
        @test BettiNumbers_naive_method(D; field) == [1, 0, 0]
        @test PHAT_BettiNumbers(D; field) == [1, 0, 0]
        @test length(PHAT_BettiNumbers(D, 1; field)) == 2
        @test size.(PersistenceIntervals(F; field), 1) == [1, 0, 0]
        @test size.(PersistenceIntervals(directed; field), 1) == [1, 0, 0]
        @test PersistenceIntervals(directed; field) ==
              PersistenceIntervals(FiltrationOfChainComplexes(directed); field)
    end
    @test BettiNumbers_naive_method(D) == [1, 0, 0]
    @test BettiNumbers_naive_method(D; field=2) == [1, 1, 1]

    digon = FiltrationOfDirectedComplexes(DirectedCodeword.([[2,1], [1,2]]), [2, 7])
    triangle = DirectedComplex([[3, 2, 1]])
    for field in (2, 3, :rational)
        @test BettiNumbers(triangle; field) == [1, 0, 0]
        @test PersistenceIntervals(digon; field) == [[2.0 Inf], [7.0 Inf]]
        A = [1 3 1; 1 1 3; 3 1 1]
        dowker, density = DowkerComplex(A)
        @test DowkerPersistentintervals(A; field) == (PersistenceIntervals(dowker; field), density)
    end

    # The 2-cell attaches twice around a loop.
    chain = FiltrationOfChainComplexes([0, 1, 2], [[], [], [2 => -2]], [0, 0, 1])
    @test @inferred(PersistenceIntervals(chain; field=3))[2] == [0.0 1.0]
    @test PersistenceIntervals(chain; field=:rational)[2] == [0.0 1.0]
    @test PersistenceIntervals(chain)[2:3] == [[0.0 Inf], [1.0 Inf]]
    @test size.(PersistenceIntervals(FiltrationOfChainComplexes(F)), 1) == [1, 1, 1]
    empty_chain = FiltrationOfChainComplexes(Int[], [], Int[])
    @test isempty(PersistenceIntervals(empty_chain; field=3))
    @test_throws ArgumentError PersistenceIntervals(empty_chain; field=4)
    incompatible = FiltrationOfChainComplexes([0, 1, 2], [[], [1 => 2], [2 => 1]], [0, 1, 2])
    @test length(PersistenceIntervals(incompatible)) == 3
    @test_throws ArgumentError PersistenceIntervals(incompatible; field=3)
    @test_throws ArgumentError PersistenceIntervals(incompatible; field=:rational)
    @test_throws ArgumentError FiltrationOfChainComplexes([0], [], [0])
    for field in (0, 1, true, 4, 9, 3.0, :real, big(2)^31 + 11)
        @test_throws ArgumentError BettiNumbers(K; field)
        @test_throws ArgumentError BettiNumbers(DirectedComplex(DirectedCodeword[]); field)
    end
    binary = FiltrationOfZ2Complexes(digon)
    A = PHATarray(binary)
    n = UInt64(length(binary.dimensions))
    @test_throws ArgumentError PersistenceIntervals(binary; field=3)
    @test_throws ArgumentError phat_compute_betti_numbers(n, UInt64(1), A; field=3)
    @test_throws ArgumentError compute_PersistenceIntervals_Of_PHAT_array(n, n + 1, A; field=:rational)
end
