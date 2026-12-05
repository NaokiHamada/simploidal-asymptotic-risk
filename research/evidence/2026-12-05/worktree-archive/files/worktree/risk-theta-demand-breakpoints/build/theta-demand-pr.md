## Result

- Characterize the cost of each internally disjoint path conditional on the counts of its two endpoints.
- Choose the optimal second endpoint from the largest conditional threshold.
- Search either numeric adjacent costs or at most two structural breakpoints per path, whichever requires less arithmetic.
- Reconstruct the interior counts and verify the total against exhaustive small cases and an independent numeric search on large demands.

## Verification

- Focused graph-cover tests, research mypy, and strict Sphinx HTML.
- Independent tests include 3,000 wide-scale cases covering both common endpoints and all reconstructed path counts.
