@testset "Concrete types and public operations" begin
    @test Base.get_extension(Simplicial, :SimplicialPlotlyBaseExt) === nothing
    for labels in (Int16[1, 2, 3], Int[40001, 40002, 40003])
        a, b, c = labels
        faces = [Set([a, b]), Set([b, c])]
        K = SimplicialComplex(faces)
        @test @inferred(SimplicialComplex{eltype(labels)}(CombinatorialCode(K))) == K
        closure = collect(K)
        @test length(closure) == length(unique(closure)) == 6
        @test fvector(K) == [1, 3, 2]
        @test @inferred(FiltrationOfSimplicialComplexes(K)) isa FiltrationOfSimplicialComplexes{eltype(labels)}
        @test @inferred(BettiNumbers(K)) == [1, 0]
        F = FiltrationOfSimplicialComplexes(faces, [30, 10], Set(labels))
        @test @inferred(birth([b], F)) == 10
        @test birth([a, c], F) == -1
        @test @inferred(PersistenceIntervals(F))[1] == [10.0 Inf]
        @test collect(facets(Sample(F, 10))) == [faces[2]]
        @test Sample(F, [30, 10]).depth == 2
        @test birth([a], Skeleton(F, 0)) == 30
        @test_throws ArgumentError FiltrationOfSimplicialComplexes(Set{eltype(labels)}[], [1])
        @test @inferred(issubsequence([a, c], labels))
        @test !issubsequence([c, a], view(labels, :))
        @test del!(K, [b]) === K
        @test Set(facets(K)) == Set([Set([a]), Set([c])])
    end
    @test which(show, (IO, Set{Int})).module !== Simplicial
    @test which(<, (Vector{Int16}, Vector{Int16})).module !== Simplicial
    @test_throws ArgumentError BoundaryOperator(GradedPoset(DirectedComplex([[1, 2]])), 2)
    @test isempty(BettiNumbers_naive_method(DirectedComplex(DirectedCodeword[])))

    code = CombinatorialCode([[1], [3]], 1:3)
    @test [1] in code
    @test add!(code, [1, 2]) === code
    @test Set(facets(code)) == Set([Set([1, 2]), Set([3])])
    @test link(code, [1], [3]).words == [Set{Int}(), Set([2])]
    @test isvoid(link(code, [2], [1]))
    @test del!(code, [1]) === code
    @test code == CombinatorialCode([[], [2], [3]], 1:3)
    @test occursin("Code on [0] with 0 words", sprint(show, MIME"text/plain"(), CombinatorialCode(Vector{Int}[])))
    @test isirrelevant(IrrelevantCode(4))
    @test vertices(CombinatorialCodeOnThreeNeurons("H1")) == Set(1:3)
    @test_throws ArgumentError CombinatorialCodeOnThreeNeurons("A3")
    @test pseudomonomialtype(Pseudomonomial([1], Int[])) == 1

    large = falses(1, 32768)
    large[end] = true
    @test Set([32768]) in SimplicialComplex(large)
end
