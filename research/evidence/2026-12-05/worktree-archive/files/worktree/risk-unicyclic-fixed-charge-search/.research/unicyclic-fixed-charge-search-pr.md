## Summary

- Give a binary-polynomial algorithm for uniform fixed charges on a symmetric core with one cycle and arbitrary rational margins and bounds.
- Partition the cut-edge load at the activation endpoints of prefix budget splits. Use the forest interval theorem to compute those activation domains and recover a transport.
- On each open interval, Lipschitz bounds make both closure comparisons monotone. Binary search therefore retains the exact cut-edge grid guarantee while depending only logarithmically on the scaled range.
- Bound the number of feasible load components by \(O(dn^2)\) and solve tree or unicyclic connected components independently.

## Verification

- Independent exact doubled max flow and opening-subset enumeration on 134 unicyclic instances, with additional fixed-load comparisons and a mixed-denominator normalization case.
- The square example scaled by \(2^{150}+1\) took 161 fixed-load evaluations across the two budget decisions in the checker.
- Strict Sphinx LaTeX build and Git whitespace check.
- Exact-head Codex review passed and independently compared the recurrence and grid search on 244 additional instances.
