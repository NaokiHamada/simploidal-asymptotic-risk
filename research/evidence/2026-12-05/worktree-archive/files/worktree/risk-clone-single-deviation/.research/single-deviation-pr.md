## Summary

- Allow listed fixed charges on any directed cell, not only the diagonal, in the bounded-deviation algorithm.
- When baseline excess is one, compare keeping the baseline with restoring the unique distinguished cell to its smallest cap through a shortest residual path.
- Handle positive fees at the smallest cap and recover the original directed loads exactly.

## Verification

- Compare the shortest-path algorithm against exhaustive cell-mode clone flows on random integer geometries with rational prices.
- Exercise minimum-cap fee, a nonzero-priced replacement arc, an unavailable replacement path, and 160-bit capacities.

- Match exhaustive flows on 110 additional width-two all-cell instances (53 feasible with radius above one), and pay a mandatory positive fee on a zero-capacity cell at width zero.
