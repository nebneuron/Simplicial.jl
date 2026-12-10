module SimplicialPlotlyBaseExt

import PlotlyBase
import Simplicial: PlotBettiCurves, PersistenceIntervalsType, Intervals2Bettis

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

end
