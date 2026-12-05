## Summary

- Prove that opening relief is monotone submodular for arbitrary rational capacity profiles and nonnegative rational opening prices in the symmetric equal-clone-margin model.
- Give polynomial-time weighted greedy using exact max flow, with fee at most `H_Q` times optimum. Here `Q` is the numeric initial deficit after opening zero-price sites and clearing denominators. [Wolsey, greedy submodular cover](https://doi.org/10.1007/BF02579435)

## Verification

- Compared upper/lower flow feasibility with exact directed clone saturation for eligible openings in 160 seeded rational instances.
- Exhaustively checked the submodular inequality and the greedy price bound against exact optimum fees for all 52 feasible instances. Two had a strict greedy–optimum gap.

