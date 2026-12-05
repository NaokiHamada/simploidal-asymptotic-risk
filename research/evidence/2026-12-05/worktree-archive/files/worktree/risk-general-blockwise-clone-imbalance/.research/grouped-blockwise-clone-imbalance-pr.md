## Result

For integer clone transport with equal opposite capacities and at most two effective units per diagonal, localize vertex imbalances to the original blocks of the support. Every block receives its own divergence vector, including at an articulation whose physical row and column margins agree.

In a bipartite block with its nonzero divergences concentrated on an adjacent pair, reserve up to the capacity of that pair. Compute the signed net choices of all original blocks from their residual divergences, including blocks where no reservation is made. For each combined choice, one reciprocal equal-margin matching yields the exact fee and an integer original witness.

The search factor is the product of (2k_B+1)^β'_B over original blocks, with k_B their positive residual imbalance and β'_B the cycle rank of their residual support. It is bounded by the original global factor (2K+1)^β, even when the sum of positive residual physical imbalances increases. If every block admits complete reservation, one reciprocal matching suffices.

## Exact controls

- Complete reservation across two blocks sharing an articulation with zero physical imbalance. Its common margin drops from three to one. Balanced attached odd blocks are allowed.
- Partial reservation can increase the global positive imbalance from three to four. The illustrated residual blocks are forests.
- A qualifying four-cycle glued to a nonqualifying triangle reduces the search factor from 25 to 5. Forcing the triangle's net onto its direct edge would change feasibility.
- An unreserved bipartite block with two local sources and two local sinks exercises general divergence vectors.
- Independent fixed-mode checks: 5,777 on the complete block reduction, 1,028 on the partial product, and 732 on mixed qualifying and nonqualifying blocks.
