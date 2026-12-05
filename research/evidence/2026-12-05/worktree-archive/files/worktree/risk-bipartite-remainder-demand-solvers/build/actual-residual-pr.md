## Result

- Solve weighted row demands when one supplied vertex leaves a forest or a bipartite graph.
- Find vertices meeting every odd cycle and enumerate the remaining candidates for small deletion sets.
- Use the exact residual graph to meter each conditional solve. This keeps the linear tree solver available when a root count removes the edges of a cycle.
- Reconstruct minimum covers and handle empty tight rounding graphs.

## Verification

- All 35 focused graph tests and the type check passed.
- Compared the residual search with exhaustive covers on 500 small graphs.
- The 40-cycle example has optimum 22 and fits a 3,300-unit allowance.
