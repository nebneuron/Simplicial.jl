# Package Simplicial

[Documentation](https://nebneuron.github.io/Simplicial.jl/latest)

This package provides data structures and algorithms for combinatorial topology. Currently, it can handle filtered simplicial complexes, directed complexes, and combinatorial codes. The package is written in [Julia](http://julialang.org).  The long-term goal of this project is to be a *"swiss-knife"*  for manipulating (*very* *large*) combinatorial structures, with an eye towards topological data analysis.

This software is free under the terms of the GNU General Public License ([GPLv3](http://www.gnu.org/licenses/gpl.html)).
The work was supported by the ARO award W911NF-15-1-0084 and NIH R01GM117592.

DISCLAIMER: This software is still in development. The documentation is currently very sparse. Use at your own risk! Please let us know if you'd like to contribute.  


## Installation

Simplicial requires Julia 1.10 or later. Install the repository version from the Julia REPL with

```julia
import Pkg
Pkg.add(url="https://github.com/nebneuron/Simplicial.jl")
```

Prebuilt OAT libraries are supplied for Intel and ARM64 macOS, and for
Intel and ARM64 Linux using glibc. Julia downloads the matching artifact
automatically; no Python, Rust compiler, or separate homology executable is
needed. Other platforms, including Linux musl and Windows, do not yet have
prebuilt artifacts. The repository version is newer than the version currently
available from Julia's General registry.

## Homology and persistence

`BettiNumbers`, `PersistenceIntervals`, and `DowkerPersistentintervals` use the Rust Open Applied Topology (OAT) library. They default to `field=2`. Pass a prime `field=p` up to `2^31 - 1` to compute over Fₚ, or pass `field=:rational` for exact rational coefficients.

```julia
using Simplicial
F = FiltrationOfDirectedComplexes(DirectedCodeword.([[1,2], [2,1]]), [2,7])
PersistenceIntervals(F)  # H₀ = [2, ∞), H₁ = [7, ∞)
PersistenceIntervals(F; field=3)
PersistenceIntervals(F; field=:rational)
```

Simplicial filtrations use the earliest birth of each face. Directed filtrations preserve vertex order, so adding the edge `[2,1]` after `[1,2]` creates a one-dimensional cycle. Explicit chain inputs use `FiltrationOfZ2Complexes` for binary boundaries or `FiltrationOfChainComplexes` for signed integer boundary coefficients. Order cells by birth and place boundary cells before their cofaces. See the [coefficient field guide](docs/src/man/homology.md) for an example where the choice of field changes the answer.

The interval matrices hold Float64 endpoints. An integer endpoint that cannot be represented exactly raises an error. Each interval is half-open, and `Intervals2Bettis` excludes a class at its death step. Degree-zero homology is unreduced. For a finite complex, homology and cohomology dimensions agree over the same field. The signed boundary operators and real combinatorial Laplacians retain their original coefficient conventions.

The positional `baseFileName` argument remains accepted for existing calls. The native backend operates in memory. The legacy PHAT cell-array format is binary and supports only `field=2`. The raw pair helper returns one-based IDs by default. Pass `indexbase=0` for the source-built PHAT convention. Native development instructions are in [native/README.md](native/README.md).

Install `PlotlyBase` in your Julia environment and load it to enable
`PlotBettiCurves(intervals, graph_density)`. The function returns an interactive Plotly figure of
the positive-degree Betti numbers. It plots the available degrees through three
by default. Pass a third argument to select a different maximum degree. This
example saves the curves of a Dowker filtration as HTML.

```julia
using Simplicial, PlotlyBase

A = [1 3 1; 1 1 3; 3 1 1]
intervals, graph_density = DowkerPersistentintervals(A)
figure = PlotBettiCurves(intervals, graph_density)
open("betti-curves.html", "w") do io
    show(io, MIME"text/html"(), figure)
end
```

The HTML loads Plotly.js from its CDN when opened.

## Updating from 0.3

- Use `issubsequence(a, b)` for directed containment. An existing strict
  subsequence check `a < b` becomes `length(a) < length(b) && issubsequence(a, b)`.
- `show` on ordinary integer sets and interval arrays uses Julia's standard
  display. The topology types retain their own display methods.
- A simplicial filtration now retains the integer type of its vertex labels.

Build the documentation locally with
`julia --project=docs -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate(); include("docs/make.jl")'`.
