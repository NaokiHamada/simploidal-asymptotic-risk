## Summary

- Compute an optimal half-integral chart-demand cover from an exact weighted assignment on the bipartite double.
- Return a matching certificate accepted by the existing verifier and integer rounding procedure.
- Solve independent demand components separately and skip isolated blocks.

## Verification

- Strict Sphinx HTML, mypy, and 20 targeted tests, including 120 disjoint odd components.
- 720 exact permutation comparisons and 403 independent integer cover checks, with demands through (10^{80}).

