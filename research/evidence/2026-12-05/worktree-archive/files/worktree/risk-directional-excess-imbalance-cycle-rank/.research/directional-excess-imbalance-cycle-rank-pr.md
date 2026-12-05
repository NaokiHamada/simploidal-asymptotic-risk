## Result

Split each directed capacity pair into a reciprocal minimum and an excess in the larger direction. Enumerate the excess loads first. The remaining positive imbalance is at most the original \(K\) plus the total directional excess capacity \(D\).

On the reciprocal support, the signed net cycle cancellation also applies when leaf clones have unequal margins. Removing the net balances both clone margins at every vertex. The realized leaf diagonals stay integral and the symmetric off-diagonal loads can be replaced by integral ones while preserving those diagonals. The known capacitated b-matching solver handles each residual with paid increments of at most two.

The enumeration takes \(2^D(2(K+D)+1)^\beta\) times polynomial work, with sharper branch-specific capacity and imbalance bounds for the nonforest edges. On a reciprocal forest the net is recovered directly, even for binary-encoded margins. The corollary is `cor-finite-design-directional-excess-imbalance-cycle-rank`.

## Validation

- Independent replay compared 734 fixed opening modes across 243 cases with exact clone transport. It reconstructed integer flows from the reciprocal branches and exercised 820 valid split-net branches.
- The replay includes a cycle whose cancellation yields half-integral intermediate loads while preserving integer diagonals, a one-way support case, and a forest with a 181-bit imbalance.
- Strict Sphinx LaTeX, `git diff --check`, and independent Codex review passed on `1229264d27e00ea53ee0c6afa103b12afd57284b`. The review independently replayed 1,504 attainable margin pairs and found no defect.
