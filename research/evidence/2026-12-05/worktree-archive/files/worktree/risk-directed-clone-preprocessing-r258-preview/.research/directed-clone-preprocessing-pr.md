## Result

Two polynomial preprocessing steps preserve every fixed diagonal mode before directional net enumeration:

- In a weak component of the SCC condensation with zero total imbalance at each SCC, remove all arcs between its SCCs.
- In the resulting union support, mirror the tighter layer only in orientation-consistent bipartite blocks with zero block-local divergence.

These steps leave the margins and positive reciprocal support unchanged, so K and β are unchanged while directional excess D can decrease. The existing exact integer theorem then uses (D', K, β).

## Verification

- 383 instances and 7,850 exact fixed-mode comparisons, including 1,660 feasible modes.
- Nonzero within-SCC imbalances with a removable 161-bit crossing capacity.
- A balanced asymmetric square next to a nonzero-divergence asymmetric bridge.
- A zero-imbalance SCC on a directed transit path whose other SCCs are unbalanced. Its crossing arcs are necessary.
- Fresh independent enumeration checks 45,927 attainable off-diagonal margin pairs over 729 capacity matrices. A reciprocal cycle fixture preserves exact diagonal-load sets for 243 opening modes and the minimum fee of 1/6.
- Strict Sphinx HTML, LaTeX and all nine doctests pass on the release commit.
