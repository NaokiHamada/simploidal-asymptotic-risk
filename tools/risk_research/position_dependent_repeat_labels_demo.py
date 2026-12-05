"""Replay repeat-label budgets when information decays near one coordinate."""

from __future__ import annotations

from importlib import import_module
from math import log
from statistics import median
from typing import Any

from tools.risk_research.adaptive_omitted_mass_demo import _first_crossing
from tools.risk_research.position_dependent_chart_labels_demo import _cutoff, _integral

TRIALS = 160
SEED = 6_615_824
KAPPA = 0.5
OMISSION = 0.03
CAP = 2_048
OPENING = 2
BUDGET = 12_000
SITES = 240


def _trial(np: Any, rng: Any, omission: float) -> tuple[bool, bool, int]:
    coordinates = rng.random(SITES)
    cutoff = _cutoff(omission, 2 * KAPPA) if omission else 0.0
    probability_omitted = (cutoff / np.maximum(coordinates, cutoff)) ** (2 * KAPPA) if cutoff else 0.0
    omitted = rng.random(SITES) < probability_omitted
    follow = coordinates >= OMISSION / 2
    gamma = coordinates[follow] ** KAPPA / 2
    baseline = (1 - gamma) / 2
    probabilities = np.where(omitted[follow], 1 - baseline, baseline)
    disagreements = rng.random((len(gamma), CAP)) < probabilities[:, None]
    log_odds = np.log((1 - baseline) / baseline)
    scores = log_odds[:, None] * (2 * disagreements.astype(int) - 1).cumsum(axis=1)
    left_edge = OMISSION / 2
    intervals = np.floor(np.log2(coordinates[follow] / left_edge))
    thresholds = np.log(40 * (intervals + 1) ** 2 * np.maximum(1, SITES * left_edge * 2**intervals))
    upper = _first_crossing(np, scores >= thresholds[:, None])
    lower = _first_crossing(np, scores <= -log(8))
    reads = np.ones(SITES, dtype=int)
    reads[follow] = np.minimum(np.minimum(upper, lower), CAP)
    hits = np.zeros(SITES, dtype=bool)
    hits[follow] = upper < lower
    spent = (reads + OPENING).cumsum()
    affordable = spent <= BUDGET
    accepted_hits = np.flatnonzero(hits & affordable)
    if len(accepted_hits):
        return True, False, int(spent[accepted_hits[0]])
    return bool(spent[-1] > BUDGET), bool(spent[-1] > BUDGET), min(BUDGET, int(spent[-1]))


def main() -> None:
    np = import_module("numpy")
    rng = np.random.default_rng(SEED)
    print("kappa omission inverse_lower_scale upper_cost_proxy ratio")
    for kappa in (0.25, 0.5, 1.0):
        for omission in (0.01, 0.0001):
            cutoff = _cutoff(omission, 2 * kappa)
            lower = 4 / cutoff ** (2 * kappa)
            upper = (1 + 4 * _integral(omission / 2, 2 * kappa)) / omission
            print(f"{kappa:g} {omission:g} {lower:.6g} {upper:.6g} {upper / lower:.6g}")
    print(f"seed={SEED} trials={TRIALS} kappa={KAPPA:g} budget={BUDGET} cap={CAP} planned_sites={SITES}")
    print("omission rejections overruns median_charge")
    for omission in (0.0, OMISSION):
        reject, overrun, charges = zip(*(_trial(np, rng, omission) for _ in range(TRIALS)), strict=True)
        assert max(charges) <= BUDGET
        print(f"{omission:g} {sum(reject)} {sum(overrun)} {median(charges):g}")


if __name__ == "__main__":
    main()
