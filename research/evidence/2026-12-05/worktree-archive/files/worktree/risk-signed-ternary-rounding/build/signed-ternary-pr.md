## Result

Extend separator-tree rounding to intersections of at most three variables. A ternary child table with infeasible states can be represented by a directed cut exactly when it is submodular in the chosen polarities. A finite Hamming extension handles the costs, while hard implications and pins enforce the finite support. The construction uses at most one auxiliary vertex per ternary table.

## Verification

- Exact checks of 6,561 exhaustive and 500 rational tables exercised 50,112 pinned network cuts.
- Independent proof enumeration covered all 65,535 nonempty ternary tables with entries in {0, 1, 2, infinity} and the example at r = 1 and 2.
- A 3-connected example with r = 20 has exact integer cost 100 and one root cut with 20 auxiliary vertices, even though there are 2^(3r) feasible central interface states.
- Strict Sphinx LaTeX passed.
