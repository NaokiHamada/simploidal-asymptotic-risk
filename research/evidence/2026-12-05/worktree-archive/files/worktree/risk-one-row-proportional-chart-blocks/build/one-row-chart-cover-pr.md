## Claim

`cor-finite-design-proportional-block-cover` identifies a minimum vertex-cover reduction when adding one row to either endpoint suffices for each pair chart still binding at the unary-raised floors. The equivalence holds for any pair-support graph. For bipartite graphs the reference solver reuses maximum matching before evaluating cap scores or enumerating cut labels.

## Verification

- 13 targeted cut tests, strict Sphinx HTML, and research type checking passed.
- 570 exact face-level enumerations matched.
- On a complete bipartite graph with 35 blocks per side and two fitted faces per block, the same exact optimum took about 0.013 seconds with matching and 0.410 seconds through the threshold cut.
