## Result

Normalize each connected component of a bipartite residual demand graph by its own greatest common divisor, then restore the original integer allocation after solving the separate cuts. The sum of the component arc and scan bounds improves the overall network bound and can use distinct local divisors when the overall divisor is one.

## Verification

- Two weak-link rings with scales two and three have exact combined demand minimum 624 when each ring has length 12. The extra demand-four bridge vanishes at the shifted floors. The component arc and scan bound is 85,608, compared with 1,049,220 on the joint network.
- Exact enumeration checked 240 randomly generated component decompositions and 39 ring lengths. Strict LaTeX and independent review passed.
