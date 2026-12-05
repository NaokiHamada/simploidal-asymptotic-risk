## Summary

- Bound the connected components of the joint chord-net projection on general reciprocal support by a blockwise product of capacity and imbalance grid sizes.
- Refine the factor for a simple cycle by clipping its offset interval against all of its edge caps.
- Minimize the stated product over the remaining chord choices by selecting maximum spanning trees by the edge factors.

## Verification

- 1,497 exact fixed-mode comparisons on named and seeded graphs containing a diamond and a triangle sharing an articulation. Of these, 882 modes are feasible.
- 60 integral witnesses replayed with exact cycle cancellation. All resulting loads respect the original clone margins, diagonals and caps, and all projected points land in the chosen grids.
- Exhaustive spanning-tree enumeration confirms the named diamond factor of nine. The companion triangle's offset interval clips to a single integer candidate.
- An independent review checked another 3,072 fixed modes on a four-clique with a bridge, separate edge and isolated vertex. All 564 feasible modes lifted within their capacities.
