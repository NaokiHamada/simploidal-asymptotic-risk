## Claim

`prop-finite-design-bipartite-chart-block-cut` gives an exact capped minimum-cut certificate for unrestricted chart probabilities when each chart is supported by one proportional fitting block or a pair of blocks in a bipartite support graph. Each block contributes its integer local minimum risk. For a pair chart, a reverse requirement jumps to the next distinct threshold.

The reference function takes an explicit block partition with positive rational directions. It returns least feasible block subtotals for the supplied cap or reports infeasibility.

## Verification

- 115 focused tests cover the existing graph and chart allocation solvers and the new block cut.
- 570 exact face-level enumeration comparisons, including 385 feasible instances, match an independently enumerated optimal witness.
- A four-cycle with two faces per block requires 10 rows. A separate case exercises exact transition compression with a subtotal range of order 10^30.
- Strict Sphinx HTML and mypy pass locally.
