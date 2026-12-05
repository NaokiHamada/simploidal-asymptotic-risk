## Summary

- Reduce a nonlinear integral flow of value k to DAG transshipments by pinning loads incident to supplied directed feedback vertex sets.
- Combine the local reductions across strongly connected components. Their sizes can grow while the feedback sets remain bounded.
- Apply the resulting solver to priced clone repairs after pinning the exposed cells. The runtime is polynomial for fixed baseline excess and feedback-set size.

## Verification

- Compare the feedback reduction and component solver against exhaustive nonlinear directed flows and original priced clone transports.
- Include reciprocal-star components, a chain of multiple components, mixed-sign pins, and binary-large clone geometry.

