"""
    PlotBettiCurves(intervals, graph_density[, maxdim])

Return a PlotlyBase plot of the positive-degree Betti numbers. Give one
`graph_density` value per filtration step, such as the values returned by
[`DowkerPersistentintervals`](@ref). The default plots the available degrees
through three. The plot uses the coefficient field of the supplied intervals.

Install and load `PlotlyBase` to enable this method. Display the returned
figure in a notebook or save it with `show(io, MIME"text/html"(), figure)`.
"""
function PlotBettiCurves end
