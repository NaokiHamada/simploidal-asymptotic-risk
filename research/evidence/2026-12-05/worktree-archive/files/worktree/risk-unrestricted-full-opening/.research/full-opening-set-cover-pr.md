## Summary

- Reduce Set Cover to full leaf openings on a complete bipartite hub–leaf graph with symmetric positive integer capacities and equal clone margins. A balancing hub gives a common positive leaf margin.
- The reduction preserves every feasible opening set and its cost. It gives strong NP-completeness and transfers the `(1−ε) log h` Set Cover approximation lower bound with variable hub count.
- At a fixed opening count, the shortfall in the closed-leaf flow is exactly `(B−k)` times the number of uncovered elements. [Dinur and Steurer, Corollary 1.5 and Section 6.2](https://www.dsteurer.org/paper/productgames.pdf)

## Verification

- Independent exact clone-flow checks on 343 exhaustive and 120 seeded set systems, in both leaf-margin variants.
- Validated 8,344 opening modes and independently constructed 3,682 feasible symmetric witnesses.

