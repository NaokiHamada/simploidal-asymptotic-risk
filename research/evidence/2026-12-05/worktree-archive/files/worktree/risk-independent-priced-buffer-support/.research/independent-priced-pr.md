## Summary

- Optimize arbitrary listed rational fee modes at independent priced vertices when other vertices have sufficiently large free diagonals and can absorb all possible incident mean loads.
- Use local interval projection and an endpoint sweep for unicyclic supports, including unrestricted reciprocal runs. The number of connected components of each budget-feasible parameter set is at most `2L+2` for `L` listed modes.
- At fixed cycle rank use a polynomial-size partition and enumerate active intersections. Fees are compared exactly, with no budget dimension or rounding.

## Verification

- Compare exact rational parameter algorithms and reconstructed directed witnesses against exhaustive fixed-mode clone flows.
- Check a long reciprocal run, an optimal singleton in ambient rank two, and a counterexample when the free-diagonal capacity condition holds but the incident capacity bound fails.

