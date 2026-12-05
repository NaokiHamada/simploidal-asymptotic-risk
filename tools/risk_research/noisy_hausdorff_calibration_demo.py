"""Replay an independent noisy-reference Hausdorff allowance for two arcs."""

from __future__ import annotations

from importlib import import_module
from math import log, sqrt
from statistics import median
from typing import Any

from tools.risk_research.parametric_implicit_endpoints_demo import _curve_points
from tools.risk_research.unlabeled_union_support_demo import CAP, PLANNED_SITES, _adaptive, _latent

SEED = 6_134_708
TRIALS = 96
BUDGET = 16_000
OPENING = 2
NOISE = 0.035
NOISE_UPPER = 0.045
FAILURE = 0.025
GRID_SIZE = 2_001


def _speeds(np: Any, charts: Any, spans: Any) -> Any:
    derivative = charts[:, 2, None] + 2 * charts[:, 3, None] * spans
    return np.sqrt(1 + np.max(derivative**2, axis=1))


def _grid(np: Any, charts: Any, spans: Any) -> tuple[Any, float]:
    positions = np.linspace(spans[:, 0], spans[:, 1], GRID_SIZE).T
    grid = np.concatenate([_curve_points(np, chart, points) for chart, points in zip(charts, positions, strict=True)])
    eta = np.max(_speeds(np, charts, spans) * (spans[:, 1] - spans[:, 0])) / (2 * (GRID_SIZE - 1))
    return grid, float(eta)


def _hausdorff(spatial: Any, first: Any, second: Any) -> float:
    forward = spatial.cKDTree(second).query(first)[0].max()
    reverse = spatial.cKDTree(first).query(second)[0].max()
    return float(max(forward, reverse))


def _slack(sites: int, depth: int, lower_mass: float) -> tuple[float, float]:
    radius = (1 + log(2 * sites / FAILURE)) / (sites * lower_mass)
    noise = NOISE_UPPER * sqrt(4 * log(4 * sites / FAILURE) / depth)
    return radius, noise


def _one_sided_replay(np: Any, rng: Any) -> None:
    # Latent support is a singleton under the null and gains one low-mass point outside under the alternative.
    normals = np.array([[[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]]])
    bounds = np.array([[0.0, 1.0, 1.0, 1.0]])
    print("outward_omission confirmations exhausted median_validation_readings")
    for omission in (0.0, 0.008):
        confirmed = exhausted = 0
        charges = []
        for _ in range(TRIALS):
            displaced = rng.random(PLANNED_SITES) < omission
            latent = np.column_stack([0.24 * displaced, np.zeros(PLANNED_SITES)])
            readings = latent[:, None] + rng.normal(0, NOISE, (PLANNED_SITES, CAP, 2))
            reject, cost, overrun = _adaptive(np, readings, normals, bounds, NOISE_UPPER)
            confirmed += reject
            exhausted += overrun
            charges.append(cost)
        print(f"{omission:g} {confirmed} {exhausted} {median(charges):g}")


def main() -> None:
    np = import_module("numpy")
    spatial = import_module("scipy.spatial")
    rng = np.random.default_rng(SEED)
    charts = np.array([[0.0, 0.0, 0.0, 0.55], [0.86, 0.0, 0.0, -0.65]])
    spans = np.array([[-0.8, 0.65], [-0.7, 0.8]])
    candidate = np.array([[0.014, 0.016, 0.0, 0.57], [0.84, -0.018, 0.01, -0.62]])
    candidate_spans = np.array([[-0.79, 0.63], [-0.68, 0.82]])
    true_grid, true_fill = _grid(np, charts, spans)
    candidate_grid, candidate_fill = _grid(np, candidate, candidate_spans)
    true_upper = _hausdorff(spatial, candidate_grid, true_grid) + candidate_fill + true_fill
    lengths = _speeds(np, charts, spans) * (spans[:, 1] - spans[:, 0])
    lower_mass = float(0.5 / max(lengths))
    maximum_radius = float(min(lengths))

    def cost_proxy(sites: int) -> float:
        radius, noise = _slack(sites, BUDGET // sites - OPENING, lower_mass)
        return 2 * radius + noise

    best = min(range(32, BUDGET // (OPENING + 1) + 1), key=cost_proxy)
    print(f"seed={SEED} trials={TRIALS} budget={BUDGET} true_distance_upper={true_upper:.6f}")
    print("sites depth cost covering_slack noise_slack median_allowance misses")
    for sites in sorted({128, 512, best, 2_048}):
        depth = BUDGET // sites - OPENING
        radius, noise_slack = _slack(sites, depth, lower_mass)
        assert radius <= maximum_radius
        allowances = []
        for _ in range(TRIALS):
            latent = _latent(np, rng, charts, spans, sites, 0.0, 0.24)
            # This is exactly the distribution of the average of depth independent readings.
            means = latent + rng.normal(0, NOISE / sqrt(depth), latent.shape)
            empirical = _hausdorff(spatial, candidate_grid, means)
            allowances.append(empirical + candidate_fill + 2 * radius + noise_slack)
        misses = sum(allowance < true_upper for allowance in allowances)
        print(sites, depth, sites * (OPENING + depth), f"{2 * radius:.6f}", f"{noise_slack:.6f}", f"{median(allowances):.6f}", misses)
    _one_sided_replay(np, rng)


if __name__ == "__main__":
    main()
