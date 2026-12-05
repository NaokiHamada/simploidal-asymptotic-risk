## Result

Solve a unit-price bipartite residual cover by a rectangular assignment. Normalize its integral dual potentials to get nonnegative row counts. For color classes of sizes k and m with k no greater than m, the augmenting search uses O(k²m) arithmetic operations and avoids expanding individual demand levels.

## Verification

- In the coprime weak-link ring, the raw cut quote is 1,049,823, while the 40 by 40 assignment has 67,240 scan and predecessor steps. Adding a right vertex gives a 40 by 41 problem with a bound of 68,880 steps.
- Exact checks included 350 small cover enumerations and a 121-bit coprime weight example. Independent review checked another 840 cases and reproduced both worked bounds. Strict LaTeX passed.
- For the 5-by-100 example, the exact demand minimum is 91. The rectangular scan and predecessor bound is 3,030, compared with 1,179,780 for a square assignment on all 105 copies per shore.
