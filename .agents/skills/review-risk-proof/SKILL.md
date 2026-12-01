---
name: review-risk-proof
description: Review proofs, conjectures, and computational certificates for asymptotic risk of Bézier skeleton fitting in simploidal-asymptotic-risk. Use for coefficient identities, optimal allocations, recurrence proofs, asymptotic bounds, and comparisons with joint fitting.
---

# Review a risk proof

Locate the theorem, `:label:`, and proof in `docs/`. Restate the precise claim with its quantifiers, assumptions, and dependencies. Keep the review scoped to the requested claims. For a proposed theorem, record exactly which version of the statement you checked.

## Check the proof obligations

- Fix the notation before evaluating an equation. In the simplex CLI, `M` counts vertices and `m` is source-face dimension. Where the nonvertex chapters use `s,q`, translate with `s=m+1` and `M=s+q`. Check per-face versus skeleton coefficients, multiplicities, and the inactive range `D<s`.
- Separate the sample-size limit at fixed model from subsequent large-degree or large-dimension limits. For asymptotic equivalences, identify which variables are fixed, the uniformity range, and an explicit bound or domination argument for each interchange. For risk limits in expectation, look for the needed inverse-Gram moments or uniform integrability.
- In assembled spaces, distinguish sampling fractions from evaluation weights and cell from dimension grouping. Count face occurrences before combining shared global controls. Check cross terms for repeated corners and loops, active zero-risk cells in the allocation problem, and the evaluation measure used in the joint-fit comparison.
- For recurrences and telescoping, verify the operator identity, summand domain, endpoint terms, base values, and leading-coefficient zeros with restart data. If squaring radicals to compare risks, establish the sign of both sides first.

## Test the weakest step

Use [the research-tool guide](../../../tools/risk_research/README.md) from the repository root. Choose cases that exercise a suspected failure. Prefer the first active and last inactive degree, both parities, singular recurrence indices, and nonuniform or zero evaluation weights when they matter. Reconstruct an independent expression from Gram moments or the defining sum before relying on a closed-form evaluator.

- For a simplex coefficient use `python -m tools.risk_research.proof_checks simplex --vertices 3 --degrees 1:4 --skeletons 0:2`. Use `--expected` for a single proposed rational value.
- For a graph claim start with `python -m tools.risk_research.proof_checks graph tools/risk_research/examples/mixed_multigraph.json` and supply a smaller input to isolate any discrepancy. The Gram calculation combines endpoint occurrences belonging to the same global vertex.
- For a saved finite check use `python -m tools.risk_research.proof_checks replay REPORT.json` to recompute its exact rows. Read the recorded mathematical status even when replay succeeds, since it can reproduce a counterexample.
- For an identity or a bound with a saved certificate, use its documented verifier and record exactly which identity, parameter domain, or enclosure was certified. For a guessed recurrence, use disjoint holdout degrees and check exceptional indices separately. Finite agreement supports a conjecture or catches a counterexample. An all-parameter conclusion requires an argument covering the stated domain.

## Report the review

Lead with findings ordered by effect on the theorem. For each finding give the source location, affected claim, missing justification or exact counterexample, and a concrete repair when available. Record commands, checked cases, and any tool failures. Mark the conclusion as established, conditionally established, refuted, or open according to the proof obligations actually checked. If only a restricted claim is established, state its exact domain.
