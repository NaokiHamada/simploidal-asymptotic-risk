## Result

For integer hub–leaf clone transport, a fixed fee on a one-unit leaf diagonal increment is represented exactly by a parallel unit arc in min-cost flow.

At increment two, perfect three-dimensional matching gives strong NP-completeness with a variable number of hubs and unit fees. One construction preserves equal row and column margins at every vertex while allowing asymmetric off-diagonal capacities. A separate reciprocal-capacity construction permits unequal hub clone margins. In both constructions every clone margin is one or two, all nonzero off-diagonal capacities are one, and all-open saturation is feasible. The proof identifies how closed triple leaves consume two prescribed unit arcs on each side and uses filler leaves to meet all remaining margins.

The corollary `cor-finite-design-asymmetric-unit-increment-threshold` appears immediately before the symmetric-capacity and equal-clone matching threshold.

## Validation

- An independent checker compared 11,056 opening modes for 292 three-dimensional matching instances across each of the directed, reciprocal, and positively padded reciprocal transports.
- The same checker compared the one-unit min-cost reductions against exact max flow for 400 instances and their 2,138 reference opening modes.
- Strict Sphinx LaTeX and `git diff --check` passed at `e2a4ca65f8d0b93f0a03450e3774f45672d818a7`.
- Independent Codex review at that commit found no defect and replayed 224 exact fixed-mode flows across both tracked reductions.
