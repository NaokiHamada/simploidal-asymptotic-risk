## Summary

- Solve small-value nonlinear integral flows by processing all arrivals to one strongly connected component at a time.
- Pin the actual signed changes at exposed clone cells and solve the remaining nonnegative-cost repair using that component algorithm.
- Obtain exact fixed-excess polynomial time for acyclic residual support and for residual support with bounded strongly connected component sizes.

## Verification

- Compare against exhaustive nonlinear flow and fixed-mode clone saturation with integer data and rational prices.
- Exercise radius three, a required internal arc of a size-two strongly connected component, positive and negative pinned changes, and the acyclic case.

- Exact replay covered 260 smaller nonlinear networks and 204 applicable priced clone instances. Strict Sphinx HTML, LaTeX and doctest passed.
