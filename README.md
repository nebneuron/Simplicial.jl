# Simplicial.jl

[Stable documentation](https://nebneuron.github.io/Simplicial.jl/stable/) · [Development documentation](https://nebneuron.github.io/Simplicial.jl/dev/)

Simplicial.jl is a Julia package for working with simplicial complexes,
directed complexes, and combinatorial codes. It computes Betti numbers and
persistence intervals over finite prime fields and the rationals with
[`oat_rust` 0.2.0](https://crates.io/crates/oat_rust/0.2.0), the Rust
homology engine from the [Open Applied Topology (OAT) developers](https://openappliedtopology.github.io/).
See the [project credits](docs/src/credits.md) for attribution
and citation details.

## Installation

Simplicial 0.4 requires Julia 1.10 or later. To install the 0.4 series from
Julia's General registry once registration is complete, run

```julia
import Pkg
Pkg.add(name="Simplicial", version="0.4")
```

You can also install the tagged GitHub release directly.

```julia
import Pkg
Pkg.add(url="https://github.com/nebneuron/Simplicial.jl", rev="v0.4.0")
```

Use `rev="master"` for the development version.

Julia downloads and verifies the native OAT library automatically on the
platforms listed below. These installations use a prebuilt library and require
only Julia. Follow the [native build instructions](native/README.md) to work
on the Rust bridge.

| System | Julia architecture |
| --- | --- |
| macOS | Intel `x86_64`, Apple Silicon `aarch64` |
| Linux with glibc | `x86_64`, `aarch64` |

## Homology and persistence

`BettiNumbers`, `PersistenceIntervals`, and `DowkerPersistentintervals` use
`field=2` by default. Pass a prime integer `field=p` up to `2^31 - 1` for
homology over Fₚ, or use `field=:rational` for exact rational coefficients.

```julia
using Simplicial

K = SimplicialComplex([[1, 2], [2, 3], [1, 3]])
BettiNumbers(K)           # [1, 1] over F₂
BettiNumbers(K; field=3)  # [1, 1] over F₃

edges = DirectedCodeword.([[1, 2], [2, 1]])
F = FiltrationOfDirectedComplexes(edges, [2, 7])
PersistenceIntervals(F; field=:rational)  # H₀ = [2, ∞), H₁ = [7, ∞)
```

Ordinary filtrations give each face its earliest birth. Directed filtrations
preserve vertex order, so the two edges in the example form a cycle when
the second edge appears.

For explicit chains, use `FiltrationOfZ2Complexes` for binary boundaries or
`FiltrationOfChainComplexes` for signed integer boundary coefficients. The
[coefficient field guide](docs/src/man/homology.md) gives a signed chain
example whose intervals depend on the field.

Each interval is half-open. `Intervals2Bettis` excludes classes at their death
step, and degree-zero homology is unreduced. Interval matrices store endpoints
as `Float64`. Simplicial raises an error for an integer endpoint that cannot
be represented exactly.

## Plotting

Install `PlotlyBase` with `Pkg.add("PlotlyBase")` and load it with `Simplicial`
to enable `PlotBettiCurves`. By default, the plot shows the available positive
degrees through three. Pass a third argument to choose the maximum degree.

```julia
using Simplicial, PlotlyBase

A = [1 3 1; 1 1 3; 3 1 1]
intervals, graph_density = DowkerPersistentintervals(A)
figure = PlotBettiCurves(intervals, graph_density)
open("betti-curves.html", "w") do io
    show(io, MIME"text/html"(), figure)
end
```

The HTML loads Plotly.js from its CDN when opened. In an interactive Julia
session, use `display(figure)`.

## Upgrading to 0.4

- Load `PlotlyBase` to enable Betti curve plotting.
- Use `issubsequence(a, b)` for directed containment and
  `length(a) < length(b) && issubsequence(a, b)` for strict containment.
- A simplicial filtration retains the integer type of its vertex labels.
- Ordinary integer sets and interval arrays use Julia's standard display.
- Persistence runs in memory with OAT. The positional `baseFileName` argument
  is accepted by the [legacy signatures](docs/src/lib/homology.md). The PHAT
  array helpers use binary boundaries. The raw pair helper defaults to
  one-based result indices and also accepts `indexbase=0`.

## Development

From the repository root, run the package tests and build the documentation
with

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia --project=docs -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate(); include("docs/make.jl")'
```

The documentation build writes HTML to `docs/build`.

Simplicial.jl is distributed under the [GNU General Public License version 3](LICENSE.md).
The work was supported by ARO award W911NF-15-1-0084 and NIH award R01GM117592.
