## Result

For integral reciprocal transport on a unicyclic support, each feasible diagonal mode admits an integral signed cycle net in one common interval of width at most the total positive clone imbalance \(K\). Hence an opening-budget region has at most \(K+1\) connected components. A positive integral family has exactly \(K+1\) isolated values.

Enumerating those at most \(K+1\) integer nets leaves symmetric forest or unicyclic fixed-charge problems after reserving their directed loads. This gives an exact uniform-fee algorithm and an approximation scheme for nonnegative rational fees, with \(K+1\) times the relevant polynomial work. For fixed \(K\) the latter is an FPTAS. Both allow arbitrary paid diagonal capacity increments and recover feasible original witnesses.

The result is `cor-finite-design-reciprocal-integer-unicyclic-component-bound`.

## Validation

- Exact clone extrema and residual max flow agreed on 2,966 fixed-net checks over 130 random reciprocal unicyclic cases, including attached trees, and 384 fixed-net checks over nine sharp-family cases. The replay covered the odd triangle and both balanced and imbalanced disconnected supports.
- Strict Sphinx LaTeX, `git diff --check`, and independent Codex review passed on `7ac83800ef70cc0523c6859aa93c633164f580ea`. The review found no defects and separately checked 560 sharp-family witnesses for \(K=1,\ldots,32\).
