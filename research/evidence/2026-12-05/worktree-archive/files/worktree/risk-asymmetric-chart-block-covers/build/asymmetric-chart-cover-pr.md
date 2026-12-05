## Claim

`cor-finite-design-asymmetric-chart-block-cover` classifies when the two solo thresholds give an exact alternative for a pair chart. If both are finite, at least one threshold must be one row. When both exceed one, the two penultimate increments together already satisfy the chart by diminishing marginal gains.

The reference solver builds one implication per binding pair chart in the asymmetric case. Blocks may have several distinct retained thresholds. An alternative above its individual cap forces the other block to meet its threshold. Uniform per-block thresholds give a weighted vertex-cover problem.

## Verification

- 15 focused tests, strict Sphinx HTML, and research mypy passed.
- 2,799 exact rational classifications included 860 joint penultimate witnesses.
- 570 independent face-level enumerations matched the cut.
- A star with different center thresholds tests both capped alternatives and a forced endpoint.
