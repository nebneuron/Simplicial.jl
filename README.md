# Package Simplicial

[Documentation](https://nebneuron.github.io/Simplicial.jl/latest)

This package provides data structures and algorithms for combinatorial topology. Currently, it can handle filtered simplicial complexes, directed complexes, and combinatorial codes. The package is written in [Julia](http://julialang.org).  The long-term goal of this project is to be a *"swiss-knife"*  for manipulating (*very* *large*) combinatorial structures, with an eye towards topological data analysis.

This software is free under the terms of the GNU General Public License ([GPLv3](http://www.gnu.org/licenses/gpl.html)).
The work was supported by the ARO award W911NF-15-1-0084 and NIH R01GM117592.

DISCLAIMER: This software is still in development. The documentation is currently very sparse. Use at your own risk! Please let us know if you'd like to contribute.  


This package interfaces with existing TDA software for homology computations. Currently it uses [PHAT](https://github.com/blazs/phat) and [Perseus](http://people.maths.ox.ac.uk/nanda/perseus/index.html).  In the future, `Simplicial` will interface with other TDA software as well.


# Installation:

This version requires Julia 1.10 or higher and uses Graphs.jl in place of
LightGraphs.jl. The CI configuration tests Julia 1.10 (LTS) and current Julia.

Simplicial homology uses the bundled Perseus 4 executable, which is provided
for x86-64 systems. On another architecture, compile a compatible Perseus 4
executable and set `SIMPLICIAL_PERSEUS` to its absolute path before starting
Julia. Perseus 6 uses a different input format and is not a drop-in replacement.
The separate PHAT interfaces also rely on bundled x86-64 libraries. On other
architectures `SIMPLICIAL_PHAT` can point to a compatible PHAT shared library
built from the included source. For example, on Linux, from the checkout root:

```sh
c++ -std=c++11 -O2 -shared -fPIC src/HomologyComputations/phat/src/interface_with_julia.cpp -o /tmp/simplicial-phat.so
export SIMPLICIAL_PHAT=/tmp/simplicial-phat.so
```

`PlotBettiCurves` relies on an undeclared Plotly
interface and is not currently supported.
 

Installing this package is accomplished by
```
import Pkg; Pkg.add("Simplicial");
```


