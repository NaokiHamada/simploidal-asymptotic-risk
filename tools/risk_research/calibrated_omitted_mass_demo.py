"""Replay priced support testing after fresh Gaussian noise calibration."""

from __future__ import annotations

from importlib import import_module
from math import ceil, log
from statistics import median
from typing import Any

from tools.risk_research.adaptive_omitted_mass_demo import NULL_EDGE, OUTSIDE, _adaptive

BUDGET = 12_288
PRICE = 6
CAP = 768
PAIRS = 24
TRIALS = 256
SEED = 3_972_147


def _observations(
    np: Any, rng: Any, depth: int, sites: int, noise: float, mass: float
) -> Any:
    omitted = rng.random(sites) < mass
    latent = np.where(omitted, OUTSIDE, NULL_EDGE)
    return latent[:, None] + rng.normal(0, noise, (sites, depth))


def main() -> None:
    np = import_module("numpy")
    stats = import_module("scipy.stats")
    rng = np.random.default_rng(SEED)
    reserved = PAIRS * (PRICE + 2)
    remaining = BUDGET - reserved
    gap = OUTSIDE - NULL_EDGE
    midpoint = (NULL_EDGE + OUTSIDE) / 2
    chi_square_lower = stats.chi2.ppf(0.05, PAIRS)
    print(f"seed={SEED} trials={TRIALS} budget={BUDGET} opening_price={PRICE} pairs={PAIRS}")
    print("noise_sd omitted_mass noise_upper_coverage adaptive_reject fixed_reject median_charge")
    for noise in (0.25, 0.5, 1.0):
        ratio = (noise / gap) ** 2
        effective = BUDGET / (PRICE + 1 + ratio)
        fixed_depth = min(CAP, ceil(8 * ratio * log(40 * effective)))
        fixed_sites = BUDGET // (PRICE + fixed_depth)
        for mass in (0.0, 0.01):
            covered = adaptive_reject = fixed_reject = 0
            charges = []
            for _ in range(TRIALS):
                # Each coordinate is a fresh pair difference divided by sqrt(2).
                differences = rng.normal(0, noise, PAIRS)
                upper = float((differences @ differences) / chi_square_lower)
                covered += upper >= noise**2
                pilot_ratio = upper / gap**2
                sites = max(1, int(remaining / (PRICE + 12 * (1 + pilot_ratio))))
                depth = min(CAP, ceil(8 * (1 + pilot_ratio) * log(40 * sites)))
                readings = _observations(np, rng, depth, sites, noise, mass)
                reject, charge, _ = _adaptive(
                    np, readings, noise_sd=upper**0.5, budget=remaining, opening_cost=PRICE
                )
                adaptive_reject += reject
                charges.append(reserved + charge)

                fixed = _observations(np, rng, fixed_depth, fixed_sites, noise, mass)
                fixed_reject += int(np.any(np.abs(fixed.mean(axis=1)) > midpoint))
            print(noise, mass, covered, adaptive_reject, fixed_reject, median(charges))


if __name__ == "__main__":
    main()
