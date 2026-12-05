## Claims

- `prop-finite-design-mixed-cover-rounding` reduces the integer optimum to a vertex cover on tight edges between the half-integral vertices of an optimal relaxation. The proof covers positive row prices.
- `cor-finite-design-half-integral-cover-matching-certificate` verifies the real optimum with a doubled matching. Integer row-price capacities give the weighted version.
- The reference tools check the certificate and recover optimal integer increments.

## Verification

- 7,898 half-integral optima across 380 graph enumerations agreed with exhaustive integer rounding and clamping.
- 200 heterogeneous-price graph minima and 160 weighted doubled matching values agreed with exact enumeration.
- 300 independently generated primal-and-matching certificates verified. All 65 fractional residual graphs found in another 300 cases had a perfect matching in the bipartite double.
- Twenty-five focused tests, strict Sphinx HTML, and the research type check passed.
- The recovered budget for the 110-vertex bipartite certificate is 55 rows. Matching computed the cover in less than a millisecond locally.
