## Result

Solve signed weighted rounding by two-state messages on the block-cut tree. Each block enumerates only its local polarity deletion set, then uses minimum cuts for the rest. The resulting assignment costs and infeasible states are passed through each articulation.

## Verification

- Exact exhaustive comparisons passed on 650 clause systems, including 200 infeasible systems and 411 articulation messages with exactly one infeasible state.
- In a chain of 100 disjoint triangles joined by bridges, the exact optimum is 200 and the decomposition uses 398 local cuts. A global polarity deletion set needs 100 vertices.

For the weighted-triangle review example, the two branch totals are 2 and 5/2 after adding the fixed unary costs. A branch with an infeasible fixed unary state is discarded. Strict Sphinx LaTeX and independent proof review passed on this revision.
