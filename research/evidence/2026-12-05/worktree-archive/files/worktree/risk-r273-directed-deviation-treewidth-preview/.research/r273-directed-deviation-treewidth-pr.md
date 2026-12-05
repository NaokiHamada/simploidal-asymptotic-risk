## Summary

- Find a maximum-diagonal baseline minimizing the amount above the smallest offered caps.
- Use a closest fixed-mode witness to bound both partial clone deviations by that amount, and solve exactly by a tree-decomposition dynamic program.
- For fixed treewidth and diagonal spreads of at most two, the running time is polynomial in the binary input length even for large margins and capacities.

## Verification

- Historical replay covers 160 instances and 2,503 fixed modes, including asymmetric and nonbipartite supports.
- A two-vertex separator requires separate row and column deviation states before the join. The pinned exact case improves fee 7/3 to 2/5 with baseline deviation radius one.
- 96 additional join checks and a case with 161-bit capacities and large coprime rational fee denominators preserve the exact optimum.
- The fixed-width constructive decomposition is cited to the original SIAM paper.
