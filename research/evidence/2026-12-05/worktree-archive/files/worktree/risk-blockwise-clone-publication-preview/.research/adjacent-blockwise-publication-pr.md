## Results

This group extends exact clone transport with integer symmetric off-diagonal capacities and at most two effective paid diagonal units per label.

- Reserve adjacent directed net across a bipartite block, or across an even bypass when a free endpoint diagonal can absorb the needed load change.
- For any concentrated integer imbalance K, reserve the smaller of K and the direct pair capacity without changing the feasible fee modes. Full reservation leads to one equal-margin reciprocal matching.
- Derive the divergence of each original block from its block-side component sums, including at vertices that are globally balanced. Perform eligible reservations independently. Enumerate remaining signed nets block by block and solve one reciprocal matching per combined choice.

For the block enumeration the search factor is the product of (2k_B+1)^β'_B over original blocks, where k_B is the residual positive block imbalance and β'_B its residual cycle rank. It never exceeds (2K+1)^β for the original support, even if the global positive imbalance grows after partial reservation. Unselected blocks may have arbitrary divergence vectors.

## Exact controls

- Odd and even bypasses, finite rational tiers, positive-margin failures outside the hypotheses, and 161-bit imbalance.
- Two imbalanced blocks sharing a physically balanced articulation, with an attached balanced odd block.
- A three-block chain where the positive physical imbalance rises from three to four although all residual blocks are forests.
- A mixed square and triangle where the search factor drops from 25 to 5. The forced triangle reservation is infeasible in the entire glued graph.

Independent exact replays compare the original and reduced fixed-mode feasible families, and check integral witness recovery. The seven proofs are staged in source order after the directed two-unit theorem.
