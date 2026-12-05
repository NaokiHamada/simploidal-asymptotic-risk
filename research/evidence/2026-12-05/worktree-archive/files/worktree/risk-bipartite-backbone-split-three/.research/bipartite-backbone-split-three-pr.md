## Result

Single-root attachments of a bipartite backbone remain tractable when up to three private paid units are split among sites with increments at most two. The result also permits monotone one-unit and two-unit private price levels.

The feasible mode intervals have pairwise overlap. A cheapest feasible interval therefore gives a central interval with monotone prices on both tails. Short tails use the existing degree gadgets. A three-unit tail must use all available capacity to reach its end, which forces the exact endpoint movement to equal the sum of the selected increments in every mode. Its prices can then be built from independent site contributions. Mixing contributions from the two tails cannot lower the exact price.

The corollary is `cor-finite-design-bipartite-backbone-split-three`.

## Validation

- Exact replay checked 3,840 original fixed modes across 144 backbone cases, including forced modes and a 172-bit load profile.
- A separate check compared 870 private modes on 145 monotone tier lists, including both three-unit tails and intermediate capacity levels.
- Strict Sphinx LaTeX, `git diff --check`, and independent Codex review passed on `68196fa27359858c5bf1792b1e1112701f988dd4`. The review found no defects after explicitly replacing the private-site restrictions, and separately checked 480 pricing cases for both three-unit splits.
