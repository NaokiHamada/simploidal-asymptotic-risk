## Summary

- Compute each larger-direction arc's maximum in a relaxed clone transport with all diagonal caps set to their largest offered values.
- Reuse one feasible relaxed transport. A residual return max flow with both copies of the target arc removed gives the exact increase allowed on that arc.
- Cap each larger direction at its relaxed maximum with the old reciprocal minimum as a floor. This preserves all original transports and their chord projections while reducing directional excess.

## Verification

- 186 exact instances compared 706 residual maxima with literal pinned enumeration, including 344 baselines that did not already maximize the target.
- Original and trimmed caps agreed for 2,072 allowed modes and 38,440 pinned rational arc loads. Directional excess fell in 128 instances, and the reciprocal floor was active in 46.
- Target-reverse and opposite-original-arc controls distinguish the two residual edges to remove. A restricted joint mode family and a 161-bit cap exercise the relaxation and integer scope.
