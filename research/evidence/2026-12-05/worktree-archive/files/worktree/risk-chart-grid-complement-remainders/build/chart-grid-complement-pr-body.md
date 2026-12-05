## Result

Extend `prop-finite-design-chart-box-separation` with a bounded exact comparison of complemented remainders for rounding reflected chart masses near one. Complementation reverses strict order and preserves ties. The fast pass charges each pair of products before multiplication and forms them only when both complements fit in 256 bits. A declined pass replays the same knot slice with the existing allowances and factor caches.

## Evidence

- On the four-reflected-knot case, the original pass reached its work limit in about 0.29 s. The complement pass returned the exact rounded total `2041694201525629704080689550311500546045` in about 0.005 s. The matching public call aggregates the repeated profiles and returns `(12, 12)` with either version.
- A frontier with distinct proportional chart profiles and two reflected maximizing knots on 1.1-million-bit grids gives the exact rounded total `1361129467683753853853498429727072845822` in about 0.003 s after the original pass reaches its work limit. Both public versions return `(128, 320, 320, 128)` on that fixture, certifying the result before grid fallback.
- Regression tests cover the four-knot case, a strict tie on distinct denominators, original-path replay, and early fallback when a complement would be wide.
- A seeded comparison of 24,000 rational knot schedules matched direct exact rounding for every returned total, preserved all 16,195 original admissions, and admitted 1,680 additional cases.
- Before the docs-only rebase, the whole research suite passed 3,542 tests with 178 skipped and the chart suite passed all 237 tests. Both complement commits match in the rebase range-diff. The rebased tree differs only in the two upstream documentation files.
- On the rebased head, 10 focused tests passed, mypy passed for 188 source files, and strict Sphinx LaTeX completed. Native review confirmed exact ties and replay behavior, and independently checked 1,000 rational slices.

## Remaining work

The original bounded reduction path continues to handle grids outside the short-complement regime.
