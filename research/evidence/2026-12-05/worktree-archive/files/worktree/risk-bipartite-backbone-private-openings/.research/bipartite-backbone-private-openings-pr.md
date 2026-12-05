## Result

A reciprocal graph with a supplied bipartite backbone and private single-root attachments admits exact minimum-fee saturation when each attachment has at most one paid site and every paid diagonal increment is at most two. The attachments can have arbitrary size and topology.

For a fixed attachment mode, the common load at its root is an integer-endpoint interval. One paid site can extend each endpoint by at most its capacity increase. Separate lower and upper degree gadgets reproduce the exact single fee on that interval. Combining them with capacitated matching on the backbone gives an integer transport and permits nonuniform rational fees, even when the backbone has unbounded treewidth and the graph has arbitrarily many odd cycles.

The corollary `cor-finite-design-bipartite-backbone-private-openings` also gives a triangle whose interval extends by two at both ends.

## Validation

- An independent exact clone-flow replay checked 143 whole-backbone examples and 2,378 fixed opening modes against the composed minimizing model.
- Root interval endpoints, simultaneous two-sided expansion, forced modes, the root-margin-three gadget regression, and a 160-bit cap example were checked independently.
- Strict Sphinx LaTeX, `git diff --check`, and independent Codex review passed on `e6c93b2a4b05d48c97bb7442891bf4e685b2ddb7`. The review found no defects and independently enumerated the triangle's intervals and both two-unit gadget cost profiles.
