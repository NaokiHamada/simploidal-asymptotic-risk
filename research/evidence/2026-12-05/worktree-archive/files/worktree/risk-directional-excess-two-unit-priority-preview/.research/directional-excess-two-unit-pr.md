## Result

For integer clone transport with directed capacities and at most two effective diagonal activation units per label, directional excess and signed nets can be enumerated before solving the remaining equal-margin reciprocal problem by capacitated matching. This gives a runtime factor of 2^D (2(K+D)+1)^β times a polynomial in the binary input length. Explicit monotone rational one- and two-unit fee tiers are supported.

The proof gives the excess split, cycle cancellation, and forest-cut reconstruction directly. It lifts the matching solution inside the original directional caps, then uses fixed-mode maximum flow to recover an integer transport.

## Verification

- Independent fixed-mode comparison on 504 instances, 10,320 mode choices, and 108,047 branch-mode choices.
- Verified 575 fractional lifts against every original row, column, and capacity. Includes an asymmetric triangle, a 160-bit forest, rational fee tiers, and an infeasible unequal-total case.
- Strict Sphinx HTML, LaTeX, and doctest builds passed. All nine doctests passed.
