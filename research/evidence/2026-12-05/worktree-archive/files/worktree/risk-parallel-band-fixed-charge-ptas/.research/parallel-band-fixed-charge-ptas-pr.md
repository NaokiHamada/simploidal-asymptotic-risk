## Summary

- Use a path-column relaxation and the hub-load constraints to bound the number of mixed paths at an optimal extreme point by the number of hubs.
- Round each mixed path by taking the union of its opening modes and averaging its loads. This gives additive O(hL) openings for uniform fees and a PTAS with an exact small-count search.
- Give a PTAS for rational nonuniform fees by guessing the modes of the few expensive paths and restricting the remaining mode fees before the same rounding.

## Verification

- Compare exact rational LP vertices, rounded witnesses, and weighted approximation decisions against exhaustive opening subsets and rational doubled flow.
- Cover 28 additive-rounding examples, 16 nonuniform approximation examples, the length-four band integrality gap, a heavy fixed mode that still mixes load vertices, mandatory zero fee, and a loop.
- Strict Sphinx LaTeX and Git whitespace checks.
- Exact-head Codex review passed with independent rational checks of the union rounding and two-port loop accounting.
