## Summary

- Reduce Exact Cover by 3-Sets to exact fee-budget decision for full diagonal openings, with one unit-margin hub and unit capacities on all incident edges.
- Every leaf has positive margin and can open a full diagonal. The reduction has polynomial size even if each reduced rational numerator and denominator is encoded separately in unary.
- The common-profile FPTAS still applies. Individual small denominators can have a large common multiple, so their sizes do not bound the integer budget after exact scaling.

## Verification

- Compared all original opening modes with exact clone-flow and lower-flow oracles over 31 seeded and three hand instances.
- Checked the normalized all-eligible, unit-hub case independently, including a fixed coverable instance, a fixed noncoverable instance with attainable saturation, and expensive complementary openings.

- Replayed 7,908 seeded and 1,318 hand opening modes in the normalized model. The two six-element optima were 2 and 112/55.
- Strict Sphinx HTML, LaTeX and doctest builds passed.
