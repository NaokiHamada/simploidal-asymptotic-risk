"""Replay fixed-depth and sequential repeat tests of omitted support mass."""

from __future__ import annotations

from importlib import import_module
from math import log
from statistics import median
from typing import Any

BUDGET = 4_096
CAP = 96
TRIALS = 512
NULL_EDGE = 0.25
OUTSIDE = 0.65
NOISE_SD = 0.5
SEQUENTIAL_SITES = BUDGET // 16
FIXED_SITES = BUDGET // CAP
SEED = 4_862_441


def _readings(np: Any, rng: Any, sites: int, omitted_mass: float, background: float) -> Any:
    omitted = rng.random(sites) < omitted_mass
    latents = np.where(omitted, OUTSIDE, background)
    return latents[:, None] + rng.normal(0, NOISE_SD, (sites, CAP))


def _first_crossing(np: Any, crossed: Any) -> Any:
    cap = crossed.shape[1]
    steps = np.arange(1, cap + 1)
    return np.where(crossed, steps, cap + 1).min(axis=1)


def _adaptive(
    np: Any,
    readings: Any,
    null_edge: float = NULL_EDGE,
    outside: float = OUTSIDE,
    noise_sd: float = NOISE_SD,
    budget: int = BUDGET,
    opening_cost: int = 0,
    *,
    family_sites: int | None = None,
) -> tuple[bool, int, bool]:
    sites, cap = readings.shape
    midpoint = (null_edge + outside) / 2
    slope = (outside - null_edge) / noise_sd**2
    threshold = log(40 * (sites if family_sites is None else family_sites))

    positive = (slope * (readings - midpoint)).cumsum(axis=1)
    negative = (slope * (-readings - midpoint)).cumsum(axis=1)
    positive_lower = _first_crossing(np, positive <= -log(8))
    negative_lower = _first_crossing(np, negative <= -log(8))
    positive_upper = _first_crossing(np, positive >= threshold)
    negative_upper = _first_crossing(np, negative >= threshold)
    first_upper = np.minimum(
        np.where(positive_upper < positive_lower, positive_upper, cap + 1),
        np.where(negative_upper < negative_lower, negative_upper, cap + 1),
    )
    first_discard = np.minimum(np.maximum(positive_lower, negative_lower), cap)
    local_cost = np.minimum(first_upper, first_discard)
    hits = np.flatnonzero(first_upper <= cap)
    inspected = len(local_cost) if not len(hits) else int(hits[0]) + 1
    charged_cost = int(local_cost[:inspected].sum()) + opening_cost * inspected
    exhausted = charged_cost > budget
    return exhausted or bool(len(hits)), min(charged_cost, budget), exhausted


def main() -> None:
    np = import_module("numpy")
    adaptive_seed, fixed_seed = np.random.SeedSequence(SEED).spawn(2)
    adaptive_rng = np.random.default_rng(adaptive_seed)
    fixed_rng = np.random.default_rng(fixed_seed)
    midpoint = (NULL_EDGE + OUTSIDE) / 2
    print(f"seed={SEED} trials={TRIALS} raw_budget={BUDGET} cap={CAP}")
    print("omitted_mass background adaptive_reject fixed_reject median_adaptive_cost exhausted")
    for mass, background in ((0.0, NULL_EDGE), (0.003, NULL_EDGE), (0.01, NULL_EDGE), (0.003, 0.45)):
        adaptive_reject = 0
        fixed_reject = 0
        exhausted = 0
        charges = []
        for _ in range(TRIALS):
            adaptive_values = _readings(np, adaptive_rng, SEQUENTIAL_SITES, mass, background)
            reject, cost, overrun = _adaptive(np, adaptive_values)
            adaptive_reject += reject
            exhausted += overrun
            charges.append(cost)

            fixed_values = _readings(np, fixed_rng, FIXED_SITES, mass, background)
            fixed_reject += int(np.any(np.abs(fixed_values.mean(axis=1)) > midpoint))

        print(mass, background, adaptive_reject, fixed_reject, median(charges), exhausted)


if __name__ == "__main__":
    main()
