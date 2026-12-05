## Result

The bipartite-backbone reduction remains exact when each single-root attachment has total paid diagonal increment at most two. This includes two separately priced unit sites in an arbitrary nonbipartite attachment.

At most four private modes determine a central load interval and two integer tails of length at most two. Their exact prices are represented by lower and upper degree gadgets, with a separate fixed charge if the cheapest feasible local mode already opens a site. A capacitated matching on the backbone composes all attachment costs and recovers an integral original transport.

The corollary is `cor-finite-design-bipartite-backbone-two-unit-attachments`.

## Validation

- Exact clone-flow replay checked 120 whole-backbone cases and all 3,840 fixed opening modes.
- Additional checks exercised a forced singleton, two forced sites, both tails, concave local gadget prices, and binary-wide root intervals.
- Strict Sphinx LaTeX, `git diff --check`, and independent Codex review passed on `a15f30a9075073986d0ba240bf786ac2c0515434`. The review found no defect and independently checked the two-unit gadget prices for 49 rational fee pairs.
