import PlotlyBase

"""
    PlotBettiCurves(intervals, graph_density, maxdim)

Return a PlotlyBase plot of the positive-degree Betti numbers at the filtration
steps in `graph_density`. By default, plot the available degrees through three.
Pass the returned figure to `display` in a notebook or save its HTML with
`show(io, MIME"text/html"(), figure)`.
"""
function PlotBettiCurves(intervals::PersistenceIntervalsType, graph_density::AbstractVector{<:Real},
                         maxdim::Int=clamp(length(intervals)-1, 0, 3))
    maxdim >= 0 || throw(ArgumentError("maxdim must be nonnegative"))
    bettis = Intervals2Bettis(intervals, length(graph_density), maxdim)
    traces = [PlotlyBase.scatter(x=graph_density, y=bettis[d, :], name="beta_$d",
                                 mode="lines+markers", line_shape="hv") for d in 1:maxdim]
    layout = PlotlyBase.Layout(title_text="Betti curves", xaxis_title_text="Graph density",
                               yaxis_title_text="Betti number")
    return PlotlyBase.Plot(traces, layout)
end
