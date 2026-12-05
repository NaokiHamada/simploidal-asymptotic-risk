"""Replay support tests using independent repeats of a noisy binary proxy label."""

from __future__ import annotations

from importlib import import_module
from math import log
from statistics import median
from typing import Any

from tools.risk_research.adaptive_omitted_mass_demo import _first_crossing

BUDGET = 1_600
OPENING = 1
CAP = 48
ADAPTIVE_SITES = 260
TRIALS = 512
SEED = 2_817_643
ERROR = 0.15
OMISSION = 0.01


def _adaptive(np: Any, rng: Any, omission: float) -> tuple[bool, int, bool]:
    omitted = rng.random(ADAPTIVE_SITES) < omission
    probability = np.where(omitted, 1 - ERROR, ERROR)
    disagreements = rng.random((ADAPTIVE_SITES, CAP)) < probability[:, None]
    log_odds = log((1 - ERROR) / ERROR)
    signed = 2 * disagreements.astype(int) - 1
    scores = log_odds * signed.cumsum(axis=1)
    upper = _first_crossing(np, scores >= log(20 * ADAPTIVE_SITES))
    lower = _first_crossing(np, scores <= -log(8))
    confirmed = np.flatnonzero(upper < lower)
    used_sites = ADAPTIVE_SITES if not len(confirmed) else int(confirmed[0]) + 1
    visits = np.minimum(np.minimum(upper, lower), CAP)
    charge = int(visits[:used_sites].sum()) + OPENING * used_sites
    overrun = charge > BUDGET
    return len(confirmed) > 0 or overrun, min(charge, BUDGET), overrun


def main() -> None:
    np = import_module("numpy")
    stats = import_module("scipy.stats")
    rng = np.random.default_rng(SEED)
    print(f"seed={SEED} trials={TRIALS} budget={BUDGET} opening={OPENING} cap={CAP} label_error={ERROR}")
    print("omission method depth planned_sites rejections overruns median_charge")
    for omission in (0.0, OMISSION):
        adaptive = [_adaptive(np, rng, omission) for _ in range(TRIALS)]
        decisions, charges, overruns = zip(*adaptive, strict=True)
        assert max(charges) <= BUDGET
        print(f"{omission:.3f} adaptive {CAP} {ADAPTIVE_SITES} {sum(decisions)} {sum(overruns)} {median(charges):g}")
        for depth in (1, 4, 8, 16, 24, CAP):
            sites = BUDGET // (OPENING + depth)
            cutoff = int(stats.binom.isf(0.05 / sites, depth, ERROR)) + 1
            omitted = rng.random((TRIALS, sites)) < omission
            counts = rng.binomial(depth, np.where(omitted, 1 - ERROR, ERROR))
            rejections = int(np.any(counts >= cutoff, axis=1).sum())
            print(f"{omission:.3f} fixed {depth} {sites} {rejections} 0 {sites * (OPENING + depth)}")


if __name__ == "__main__":
    main()
