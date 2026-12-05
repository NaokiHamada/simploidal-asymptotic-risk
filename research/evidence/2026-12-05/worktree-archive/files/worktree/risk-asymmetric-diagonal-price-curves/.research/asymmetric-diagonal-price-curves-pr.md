## Result

A nondecreasing price list for purchasable diagonal capacity separates into two cases. Nondecreasing marginal prices give an exact min-cost flow formulation. A binary-length run of constant marginal prices uses one parallel arc, so the formulation also works on compressed convex lists.

Any strict marginal drop in a fixed common list gives strong NP-completeness. The reduction forces the diagonal flow below the two affected increments, then recovers the established two-tier discounted problem by subtracting the forced flow and its fixed cost. It preserves positive equal row and column margins, unit directed edge capacities, zero free diagonal caps, eligibility at every leaf, and feasibility when all leaves buy their largest cap.

The result follows the two-tier price threshold under label `cor-finite-design-asymmetric-diagonal-price-curves`.

## Validation

- Exact replay compared 58,507 capacity modes across 65 instances with strict marginal drops at five different positions.
- Independent min-cost flow and exact capacity enumeration agreed on 340 convex cases and 13,439 reference modes. A further test used a 152-bit run length without expanding it into unit arcs.
- Strict Sphinx LaTeX, `git diff --check`, and independent Codex review passed at `60b4ddda6eef44c90c725247d3e148123c9b7890`. The review separately replayed 56 convex marginal lists and 1,536 strict-drop positions without finding a defect.
