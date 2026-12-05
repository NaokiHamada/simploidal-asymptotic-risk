## Summary

- Bound each aggregate arc on the SCC condensation by its ancestor and descendant divergence sums, and tighten that bound by optimizing the corresponding coordinate of a capacitated condensation flow.
- Use these bounds to clip original intercomponent capacities while preserving every feasible transport and its projected chord coordinates.
- Use the smaller directional excess range in the geometric component bound, preserving the original coordinate basis when an arc is clipped to zero.

## Verification

- Exact replay on 155 instances, 2,452 fixed-mode comparisons and 12,000 pinned one-way chord checks. The directional excess drops on 97 instances with positive reciprocal support unchanged.
- Controls cover a balanced transit SCC, a 161-bit cap, an aggregate bottleneck missed by the reachability cuts, and a removed chord whose original coordinate is zero.
