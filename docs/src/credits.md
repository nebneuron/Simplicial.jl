# [Credits and citations](@id oat-attribution)

Simplicial uses [Open Applied Topology (OAT)](https://openappliedtopology.github.io/)
as the engine for homology and persistent homology. Simplicial constructs the
filtered boundary matrices and formats the results. OAT's Rust library computes
the differential U-match factorization and the birth–death pairings.

When citing computations made with this backend, credit the OAT developers
and cite the implementation and algorithm.

- The OAT Developers. [Open Applied Topology, `oat_rust` version 0.2.0](https://crates.io/crates/oat_rust/0.2.0).
  Simplicial pins [the Rust source revision](https://github.com/OpenAppliedTopology/oat_rust/tree/b4cd29e2bed2b21e19d67d559ba42d5d720e8e8d).
- Haibin Hang, Chad Giusti, Lori Ziegelmeier, and Gregory Henselman-Petrusek.
  [*U-match factorization: sparse homological algebra, lazy cycle representatives, and dualities in persistent (co)homology*](https://arxiv.org/abs/2108.08831).
  arXiv preprint 2108.08831, 2021.

OAT grew out of the [SOLAR library](https://github.com/ExHACT/solar), funded
through the [ExHACT project](https://github.com/ExHACT). Simplicial's native
artifacts include OAT's upstream license and attribution notices.
See [OAT's attribution notice](https://github.com/OpenAppliedTopology/oat_rust/blob/b4cd29e2bed2b21e19d67d559ba42d5d720e8e8d/ATTRIBUTIONS.md).
