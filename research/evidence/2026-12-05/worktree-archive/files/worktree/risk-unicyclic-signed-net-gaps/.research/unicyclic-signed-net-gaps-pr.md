## Result

An opening budget on a single cycle can leave gaps in the signed chord net. A four-cycle with reciprocal caps 1 and 2 gives two isolated feasible net values at budget one.

For each \(m\ge2\), a cycle of length \(2m\) gives exactly \(m\) disjoint intervals at budget \(m-1\). A single parameter covers singleton components and intervals of positive length, including after scaling to integer input data. The construction has equal positive clone margins and positive capacities in both directions. Its capacities can be arbitrarily close to reciprocal symmetry. The proof gives original clone flows for every rational net in every interval.

The corollary `cor-finite-design-unicyclic-signed-net-gaps` follows the bounded reciprocal component result.

## Validation

- Exact min-cost clone transport checked both extrema of each fixed-mode interval in two four-cycle examples and 19 family configurations with up to seven separated regions. The family replay covered 788 fixed modes, rational inputs and 163-bit cap data.
- Strict Sphinx LaTeX, `git diff --check`, and independent Codex review passed on `15c5c67fb6520e914d1c19d141f501813cb71dee`. The review found no defects.
