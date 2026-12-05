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
