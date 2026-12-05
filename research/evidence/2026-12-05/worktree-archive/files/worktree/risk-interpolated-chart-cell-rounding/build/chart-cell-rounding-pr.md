## Claim

`cor-finite-design-proportional-chart-cell-rounding` minimizes the number of rows within the adjacent integer intervals of a feasible interpolated subtotal vector. Unary and pair constraints either force an endpoint increase or give a vertex-cover edge. The resulting feasible rounding certifies the global integer optimum whenever it reaches the ceiling of the relaxed optimum.

The star example shows that restricting the rounding to one interpolation cell may require arbitrarily more added rows. The total-budget factor is at most one plus the reciprocal of the smallest block floor for block floors of at least (k).


The eligible-set corollary also characterizes exactly when a chart with larger support gives a hitting-set constraint. It includes ordered interval sets and laminar families.

## Verification

- 900 exact adjacent-cell enumerations agreed with the reference function.
- 2,300 exact subset enumerations verified the eligible-set condition.
- The tests cover forced endpoint increases, a residual odd-cycle cover, and a feasible global allocation outside the chosen cell.
- Focused evaluation and cut tests, research mypy, and strict Sphinx HTML passed.
