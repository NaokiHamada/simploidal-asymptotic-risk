## Result

Extend signed weighted rounding to a supplied tree decomposition with local polarity deletion sets. When adjacent bags share at most two variables, a child cost table can be incorporated as a binary cut term if its polarity can be reconciled with the surviving clauses. If polarity constraints conflict, refine that branch by fixing the remaining shared variables.

## Verification

- Exact comparisons on 450 signed systems, including 236 infeasible systems and 24 actual fallback refinements.
- 5,760 extended binary-table, polarity, and pin checks.
- A 2-connected crown example with 60 disjoint private triangles needs 60 global polarity deletions. The decomposition returns integer cost 240 using 481 local cuts, including one at the center. The example retains a feasible central state where each child penalty is nonzero.
- Strict Sphinx LaTeX and the independent proof review passed.
