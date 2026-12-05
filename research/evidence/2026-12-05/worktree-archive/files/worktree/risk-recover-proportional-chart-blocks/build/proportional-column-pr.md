## Claim

`cor-finite-design-bipartite-chart-column-blocks` recovers a proportional block partition by normalizing every active face's chart-coefficient column. If an admissible partition with bipartite two-block supports exists, this canonical partition is admissible. Merging distinct admissible blocks with identical normalized columns can only contract an isolated edge component.

The reference function returns an exact per-face allocation within the cap and keeps unused fitted faces at their floors.

## Verification

- 15 focused bipartite solver tests passed.
- 570 deterministic face-level enumerations matched the recovered solver, including feasible per-face witnesses for 385 cases.
- Strict Sphinx HTML and research Python type checking passed locally.
