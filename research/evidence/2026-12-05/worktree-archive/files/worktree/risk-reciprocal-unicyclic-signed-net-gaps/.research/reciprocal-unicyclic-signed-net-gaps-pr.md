## Result

The signed chord-net budget region of a single cycle can have arbitrarily many components with perfectly reciprocal, equal edge capacities. Unequal clone margins occur only at ineligible vertices with free diagonals. A direct saturation witness realizes every net in the specified intervals.

One family bounds the imbalance per label by four on rational data and gives positive interval lengths with integral data and imbalance at most eight after scaling. A second rational family uses only two imbalanced vertices, has total positive imbalance one, and gives arbitrarily many positive-length intervals. Both have strictly positive clone margins that can be made arbitrarily close in ratio.

The corollary is `cor-finite-design-reciprocal-unicyclic-signed-net-gaps`.

## Validation

- Exact original clone extrema checked 788 fixed modes across 19 bounded-local-imbalance configurations and 1,684 modes across seven two-transition configurations. The replay covered integer and rational data, up to 166-bit capacities, and the original clone and diagonal witness at endpoints and midpoints.
- Strict Sphinx LaTeX, `git diff --check`, and independent Codex review passed on `a6484088ab34a36b63c80eeeb2c67626e0f23b87`. The review independently checked endpoints, gaps and original-flow bounds through nine anchors per group.
