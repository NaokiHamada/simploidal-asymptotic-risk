## Result

When an eligible leaf can buy one or two extra units of diagonal capacity at total prices \(p_1\) and \(p_2\), the condition \(p_2\ge 2p_1\) gives an exact reduction to min-cost flow. The two marginal prices are \(p_1\) and \(p_2-p_1\).

In the strict regime \(p_2<2p_1\), the asymmetric saturation problem is strongly NP-complete, even at fixed prices 2 and 3. In the reduction, the required total diagonal flow and budget together rule out all singly used upgrades. The zero diagonals then encode a perfect three-dimensional matching. The directed-capacity construction has equal positive clone margins, every leaf eligible, and all-open feasibility. A second construction preserves reciprocal symmetric edge capacities and uses unequal positive hub clone margins and ineligible auxiliary leaves.

The corollary `cor-finite-design-asymmetric-tiered-diagonal-prices` follows the asymmetric paid increment threshold.

## Validation

- Independent exact transportation replay checked 68,691 level assignments for 277 directed three-dimensional matching instances and 14,292 assignments for 184 reciprocal instances. Three common discounted price pairs were evaluated.
- Independent min-cost flow matched exact level enumeration for 400 convex-tier examples and their 5,940 reference assignments.
- Strict Sphinx LaTeX, `git diff --check`, and independent Codex review passed on `2a7a5ce6f83c82b15c9e7ae9ae15a4d84b20e5b7`. The review found no defects.
