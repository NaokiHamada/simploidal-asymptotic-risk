"""Replay support tests calibrated for anisotropic Gaussian reading errors."""

from __future__ import annotations

from importlib import import_module
from math import log, sqrt
from statistics import median
from typing import Any

from tools.risk_research.adaptive_omitted_mass_demo import _first_crossing

SEED = 5_902_710
TRIALS = 256
PAIRS = 96
SITES = 500
CAP = 32
GAP = 0.12
ALPHA = 0.025


def _check_shift(np: Any, covariance: Any) -> None:
    facet = np.array([1.0, 0.0])
    projected = facet @ covariance @ facet
    shift = GAP * covariance @ facet / projected
    assert np.isclose(facet @ shift, GAP)
    relative_entropy = shift @ np.linalg.solve(covariance, shift) / 2
    assert np.isclose(relative_entropy, GAP**2 / (2 * projected))


def _calibration(np: Any, rng: Any, covariance: Any) -> Any:
    # A normalized fresh within-site pair difference has this covariance.
    differences = rng.multivariate_normal(np.zeros(2), covariance, size=PAIRS)
    b = 1 - sqrt(2 / PAIRS) - sqrt(2 * log(1 / ALPHA) / PAIRS)
    return differences.T @ differences / (PAIRS * b**2)


def _test(np: Any, readings: Any, normals: Any, offsets: Any, variances: Any) -> tuple[bool, int]:
    projections = readings @ normals.T - offsets
    scores = ((projections - GAP / 2) * (GAP / variances)).cumsum(axis=1).transpose(0, 2, 1)
    upper = _first_crossing(np, scores.reshape(-1, CAP) >= log(80 * SITES)).reshape(SITES, -1).min(axis=1)
    lower = _first_crossing(np, scores.reshape(-1, CAP) <= -log(16)).reshape(SITES, -1).max(axis=1)
    hit = np.flatnonzero((upper <= lower) & (upper <= CAP))
    processed = int(hit[0]) + 1 if len(hit) else SITES
    charges = np.minimum(np.minimum(upper, lower), CAP)
    return bool(len(hit)), int(charges[:processed].sum()) + 2 * PAIRS


def main() -> None:
    np = import_module("numpy")
    rng = np.random.default_rng(SEED)
    covariance = np.array([[0.04**2, 0.6 * 0.04 * 0.24], [0.6 * 0.04 * 0.24, 0.24**2]])
    _check_shift(np, covariance)
    normals = np.array([[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]])
    offsets = np.array([0.0, 1.0, 1.0, 1.0])
    print(f"seed={SEED} trials={TRIALS} paired_sites={PAIRS} max_total={SITES * CAP + 2 * PAIRS}")
    print("omission covariance_coverage directional_reject scalar_reject directional_median scalar_median")
    for omission in (0.0, 0.006):
        covers = directional = scalar = 0
        directional_costs = []
        scalar_costs = []
        for _ in range(TRIALS):
            calibrated = _calibration(np, rng, covariance)
            covers += np.linalg.eigvalsh(calibrated - covariance)[0] >= 0
            projected = np.einsum("if,fg,ig->i", normals, calibrated, normals)
            scalar_upper = np.linalg.eigvalsh(calibrated)[-1]
            errors = rng.multivariate_normal(np.zeros(2), covariance, size=(SITES, CAP))
            readings = errors.copy()
            readings[:, :, 0] += 0.20 * (rng.random(SITES) < omission)[:, None]
            reject, cost = _test(np, readings, normals, offsets, projected)
            directional += reject
            directional_costs.append(cost)
            reject, cost = _test(np, readings, normals, offsets, scalar_upper)
            scalar += reject
            scalar_costs.append(cost)
        print(omission, covers, directional, scalar, median(directional_costs), median(scalar_costs))


if __name__ == "__main__":
    main()
