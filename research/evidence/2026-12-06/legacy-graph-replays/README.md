# Legacy graph-design research replays

This package recovers 60 Python sources, 12 mathematical notes, and eight logs from 12 scratch directories. The original paths, filenames, and file bytes are preserved in `snapshot/`. [SHA256SUMS.txt](SHA256SUMS.txt) identifies every captured file. The original proof revisions were not uniformly recorded. The archive was assembled against monograph revision `9bfa6eabae61ade10224245f46c71907f339becd`.

## Replay

Run these commands from the repository root with Python 3.12.4 and its standard library.

```sh
python -B research/evidence/2026-12-06/legacy-graph-replays/replay.py
python -B research/evidence/2026-12-06/legacy-graph-replays/replay.py --verify-only
python -B research/evidence/2026-12-06/legacy-graph-replays/replay.py --group risk-theta-fixed-charge-scratch
```

The runner verifies all 80 original inputs before executing the selected programs. It uses each script's own directory so that adjacent oracles can be imported. Use `--timeout` to lengthen the per-program limit and `--jobs 1` to run sequentially. The R275 checker runs through [a path-only port](replay_r275_controls.py) that loads the tracked [two-deviation checker](../../2026-12-05/risk-clone-two-deviations/scratch/two-deviation-check.py). The original R275 bytes remain in the snapshot. The [December 5 instructions](../../2026-12-05/README.md#historical-allocation-and-transport-checks) also give three replays whose missing oracle paths were repaired.

## Scope of the results

The following are the principal statements in the [finite-design monograph](../../../../docs/advanced/finite_design_risk.rst). The checks exercise finite models and include both positive instances and counterexamples.

| Scratch group suffix | Related theorem label or result |
| --- | --- |
| `bounded-branch-grid` | `prop-finite-design-bounded-branch-fixed-charge-grid`. Exact grid with a bounded number of branching vertices. |
| `cactus-fixed-charge`, `cactus-fixed-charge-fptas` | `prop-finite-design-cactus-fixed-charge-saturation` and `cor-finite-design-cactus-fixed-charge-fptas`. Exact uniform fees and the rational-fee approximation scheme on the stated symmetric cactus model. |
| `fixed-path-block`, `theta-fixed-charge` | `prop-finite-design-two-port-path-fixed-charge-relation` and `cor-finite-design-theta-block-fixed-charge`. Nested degree bands and finite edge caps; theta recombination retains each path's two-port relation. |
| `hub-component-ptas` | `prop-finite-design-separator-fixed-charge-ptas`, `prop-finite-design-one-hub-fixed-charge-interval`, and `prop-finite-design-directed-one-hub-fixed-charge-hardness`. Bounded separator and opening lists for rounding; separate directed counterexamples. |
| `parallel-band-fixed-charge`, `parallel-band-ptas` | `prop-finite-design-parallel-band-fixed-charge-hardness` and `prop-finite-design-separator-fixed-charge-ptas`. Parallel-band hardness and restricted approximation checks. |
| `positive-clone-margin` | Includes `cor-finite-design-positive-clone-margin-hardness`, `cor-finite-design-two-hub-partial-diagonal-hardness`, `cor-finite-design-ordered-capacity-profiles-fptas`, `cor-finite-design-asymmetric-unit-increment-threshold`, and `cor-finite-design-bounded-reciprocal-cycle-arrangement`. Each has distinct capacity, fee, or graph hypotheses. The search scripts retain witnesses and diagnostics for follow-up. |
| `pseudoforest-fixed-charge`, `unicyclic-fixed-charge` | `prop-finite-design-unicyclic-fixed-charge-search` and `cor-finite-design-pseudoforest-fixed-charge-fptas`. Uniform fees for the exact unicyclic result; nonnegative rational fees for the approximation result. |
| `treewidth-fixed-charge` | `prop-finite-design-treewidth-fixed-charge-grid`. Exact integral-grid checks on bounded-width instances. |

When a path is split, adjacent relations must share the same load on the joining edge. In a theta block, the three port loads at each hub are summed and tested against its degree band. The [theta checker](snapshot/risk-theta-fixed-charge-scratch/check_theta_fixed_charge.py) compares the resulting decisions against exact small cases, including one-short budgets. The directed one-hub checks preserve counterexamples to interval filling. Approximation factors and polynomial-time domains come from the monograph's proofs. An exit status of zero for a search script records successful execution of that search.

The eight archived logs give historical observations. The [new replay record](replay-results.json) lists stdout and successful exit statuses for all 60 programs, including the path-only R275 port. The three repaired December 5 replays also passed.
