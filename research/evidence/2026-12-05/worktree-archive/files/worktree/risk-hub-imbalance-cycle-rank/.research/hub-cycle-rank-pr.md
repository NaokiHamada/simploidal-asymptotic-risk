## Summary

- Cancel directed net cycles while preserving both clone margins and all realized leaf diagonals.
- For a fixed signed net, trim reciprocal capacities and solve the symmetric residual using the existing matching method for paid increments of at most two.
- Enumerate only nonforest-edge amounts, giving `(2K+1)^β` times a polynomial in the binary input length. Forests have one forced net even with large integer imbalance.

## Verification

- Compared exact directed clone-flow optima with signed chord enumeration over exhaustive tiny and seeded cases.
- Checked a directed cycle with half-integer intermediate entries and the resulting integral symmetric witness.
- Checked feasible and infeasible forests with total imbalance `2**90`.

