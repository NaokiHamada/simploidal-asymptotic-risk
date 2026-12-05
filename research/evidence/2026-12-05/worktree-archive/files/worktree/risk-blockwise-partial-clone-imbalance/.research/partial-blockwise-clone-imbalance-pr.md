## Result

Reserve as much of each prescribed adjacent block net as its edge can carry. Enumerate signed chord nets independently on the residual edges of each original block, then solve one equal-margin matching problem per combined choice. This preserves exact mode fees and integer witness recovery with search factor ∏_B (2k_B+1)^β'_B.

A three-block chain shows that the global positive imbalance can grow after the reservations, even as the residual block cycle ranks drop to zero.

## Verification

- 143 instances and 1,028 fixed-mode comparisons against direct original and residual max flow, including 992 feasible modes.
- 58 instances have two simultaneous nontrivial residual block chord spaces. Also covers a disconnected residual block with a nonzero component imbalance and a negative articulation margin.
