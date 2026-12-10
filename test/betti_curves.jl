import PlotlyBase

@testset "Betti curve plots" begin
    intervals = [[1.0 Inf], [2.0 4.0; 3.0 Inf], [1.0 2.0], zeros(0, 2), [1.0 Inf]]
    density = 0.25:0.25:1.0
    figure = PlotBettiCurves(intervals, density)
    @test figure isa PlotlyBase.Plot
    @test length(figure.data) == 3
    @test figure.data[1][:x] == density
    @test figure.data[1][:y] == [0, 1, 2, 1]
    @test figure.data[2][:y] == [1, 0, 0, 0]
    @test figure.data[3][:y] == [0, 0, 0, 0]
    @test figure.data[1][:line][:shape] == "hv"
    @test length(PlotBettiCurves(intervals, density, 4).data) == 4
    @test_throws ArgumentError PlotBettiCurves(intervals, density, 5)
    @test_throws ArgumentError PlotBettiCurves(intervals, density, -2)
    @test length(PlotBettiCurves(intervals[1:2], density).data) == 1
    @test isempty(PlotBettiCurves(intervals[1:1], density).data)
    @test isempty(PlotBettiCurves(PersistenceIntervalsType(), Float64[]).data)
    html = repr(MIME"text/html"(), figure)
    @test occursin("Plotly.newPlot", html)
    @test occursin("beta_1", html)
end
