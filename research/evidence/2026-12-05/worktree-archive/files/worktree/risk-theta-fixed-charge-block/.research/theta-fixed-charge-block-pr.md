## Summary

- Give a polynomial-size exact relation for the two external loads of a path with nested budget-indexed degree bands.
- Use the sign-transformed endpoint recurrence to refine activation cells by every state's cap switches, and evaluate boundary slices separately.
- Combine three path pieces and two hub bands by fixed-dimensional exact linear feasibility, including open-cell slack.
- Use the theta block as a local oracle in the articulation algorithm for uniform fixed charges. The root articulation may lie at a hub or inside a path.

## Verification

- Compare 13,966 exact port pairs across 138 ordinary and nested-band paths to independently enumerated budget allocations and rational doubled flow.
- Compare 32 exact theta optima, 96 budget probes, and one direct-edge theta to uncollapsed opening-subset enumeration. Check the nonconvex example at ordinary and 151-bit scales.
- Compare 24 articulation-load queries with a child triangle to uncollapsed flow. Recover and check all 20 feasible witnesses.
- Strict Sphinx LaTeX and Git whitespace checks.
- Exact-head Codex review passed after explicitly excluding empty local bands from activation. The checker includes the empty-band regression.
