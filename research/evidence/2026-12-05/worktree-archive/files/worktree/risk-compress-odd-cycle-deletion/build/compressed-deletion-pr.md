## Result

- Search for a two-vertex odd-cycle deletion set using one representative from each consecutive run of degree-two vertices on the observed odd cycle.
- Preserve the exact deletion-set size because a cycle containing one vertex of such a run contains the entire run.
- Charge the search allowance only for representatives whose deletion is tested.

## Verification

- All 36 graph-cover tests and the type check passed.
- Compared against exhaustive deletion on all 33,868 simple graphs with up to six vertices.
- Added a regression for three disjoint 11-cycles that needs one first-deletion test.
