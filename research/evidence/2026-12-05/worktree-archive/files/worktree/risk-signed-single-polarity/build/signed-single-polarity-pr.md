## Result

Test unknown polarities for an explicit signed cost table by solving the joint XOR constraints from its finite support and finite Hamming extension. On admissible polarities, the finite cost separates across parity components. Flipping a whole component preserves its cut representation, so one admissible polarity needs one finite representability test. A separate corollary gives a finite, potentially very large LP using known monotone cut patterns and flow witnesses.

## Verification

- 6,064 exact polarity comparisons, 3,185 additive separation identities, and 1,288 pinned network contraction comparisons.
- Three positive finite LP cases independently certified by exact rational networks.
- Independent proof review checked all 6,650 small tables with nonempty support on up to three bits and finite costs in {0, 1}.
- Strict Sphinx LaTeX passed.
