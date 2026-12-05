## Result

For a directed rational clone transport, parameterize signed off-diagonal flow by the chord nets of the underlying support. A one-way pair then has a determined mean load. Only reciprocal pairs need additional flow variables, and those variables are confined to individual reciprocal components.

At fixed support cycle rank and bounded reciprocal component size, projecting every local diagonal mode gives a polynomial-sized rational hyperplane enumeration. A vertex of some optimal mode intersection appears among the candidates, including when that intersection has smaller affine dimension. The accepted modes and transport witness are recovered componentwise.

The algorithm allows arbitrary explicit rational diagonal price and capacity lists, unequal clone margins, and nonbipartite support. The corollary is `cor-finite-design-bounded-reciprocal-cycle-arrangement`.

## Validation

- Exact projection, hyperplane enumeration and rational witness reconstruction were compared with exhaustive fixed-mode max flow on 193 instances. The replay checked 15,831 fixed modes and 611,946 rational intersections, with support cycle rank up to three and reciprocal components of size up to five.
- The cases include a rank-two parameter space with a singleton feasible set, a rank-three directed tournament, and a rational margin with a 158-bit denominator.
- Strict Sphinx LaTeX, `git diff --check`, and independent Codex review passed on `6fbd0ca6081a08890cf091fa7d99032d17f7ac46`. The review found no defects.
