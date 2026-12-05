## Result

Determine which child cost tables arise in positive vertex cover. The assigned port-only edges give the exact support. On that support, every nonincreasing table is realizable modulo an additive constant, with a unique all-half relaxed optimum. Rational tables admit a scaled unit-price realization.

A 40-vertex, unit-price construction has a four-port non-cut table, relaxed cover optimum 20 and integer cover optimum 31. The same support gives a finite risk-design example with exact total 391 rows.

## Verification

- 200 exact weighted graphs and 1,326 conditioned comparisons, together with unique-half certificates for the unit-price examples.
- Independent enumeration of all 16 port states and all 16 polarities for the non-cut table.
- PyTorch-BSF public API paired replay on the published baseline and the then-current pendant candidate: all 439 chart risks verified exactly, 71 and 72 allowed additions give the same 391 total, and cap 70 is infeasible. Reversing the labels gives the same result.
