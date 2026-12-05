"""Replay weak-width angular validation under axial-only acquisition."""

from __future__ import annotations

from importlib import import_module
from math import ceil, sqrt
from typing import Any

BUDGET = 16_384
DIMENSION = 16
LATENT_VARIANCE = 0.25
TRIALS = 512
SEED = 7_171_639


def _fixed_score(np: Any, rng: Any, cap: int, slope: float) -> float:
    depth = min(cap, ceil(1 / LATENT_VARIANCE))
    sites = BUDGET // depth
    latent = sqrt(LATENT_VARIANCE) * rng.standard_normal(sites)
    axial = latent + rng.standard_normal(sites) / sqrt(depth)
    score = rng.standard_normal(DIMENSION)
    score[0] += sqrt(depth) * slope * (axial @ latent) / np.linalg.norm(axial)
    return float(score @ score)


def _screened_score(np: Any, rng: Any, cap: int, slope: float) -> tuple[float, int, int]:
    screening_depth = ceil(1 / LATENT_VARIANCE)
    screened_sites = BUDGET // (4 * screening_depth)
    available = BUDGET - screening_depth * screened_sites
    retained = max(8, ceil(available / (cap - screening_depth)))
    followup = min(cap - screening_depth, available // retained)
    assert retained <= screened_sites and followup >= 1
    assert screening_depth * screened_sites + retained * followup <= BUDGET

    latent = sqrt(LATENT_VARIANCE) * rng.standard_normal(screened_sites)
    axial = latent + rng.standard_normal(screened_sites) / sqrt(screening_depth)
    selected = np.argpartition(np.abs(axial), -retained)[-retained:]
    latent_average = np.mean(np.sign(axial[selected]) * latent[selected])
    score = rng.standard_normal(DIMENSION)
    score[0] += sqrt(retained * followup) * slope * latent_average
    return float(score @ score), retained, followup


def main() -> None:
    np = import_module("numpy")
    stats = import_module("scipy.stats")
    rng = np.random.default_rng(SEED)
    critical = stats.chi2.ppf(0.95, DIMENSION)
    print(f"seed={SEED} trials={TRIALS} budget={BUDGET} transverse_dimension={DIMENSION}")
    print("cap slope retained followup fixed_rejections screened_rejections")
    for cap in (16, 64, 256, 1_024):
        for slope in (0.0, 0.06):
            fixed_rejections = screened_rejections = 0
            for _ in range(TRIALS):
                fixed_rejections += _fixed_score(np, rng, cap, slope) > critical
                score, retained, followup = _screened_score(np, rng, cap, slope)
                screened_rejections += score > critical
            print(cap, slope, retained, followup, fixed_rejections, screened_rejections)


if __name__ == "__main__":
    main()
