"""Replay support validation after fitting a projection and an occupied interval."""

from __future__ import annotations

from importlib import import_module
from math import atan2, cos, sin
from statistics import median
from typing import Any

from tools.risk_research.adaptive_omitted_mass_demo import _adaptive

BUDGET = 8_192
CAP = 64
NOISE_SD = 0.22
TANGENT_READINGS = 256
CHART_READINGS = 512
TRAINING_COST = TANGENT_READINGS + CHART_READINGS
VALIDATION_BUDGET = BUDGET - TRAINING_COST
PADDING = 0.065
CHART_HALF_WIDTH = 0.25
CURVATURE = 0.65
MARGIN = 0.18
TRIALS = 256
SEED = 6_428_907


def _fit_projection(np: Any, rng: Any, tangent: Any, normal: Any) -> tuple[Any, float, float]:
    tangent_latents = rng.standard_normal(TANGENT_READINGS)[:, None] * tangent
    observations = tangent_latents + rng.normal(0, NOISE_SD, tangent_latents.shape)
    pilot = np.linalg.eigh(observations.T @ observations)[1][:, -1]

    s = rng.uniform(-CHART_HALF_WIDTH, CHART_HALF_WIDTH, CHART_READINGS)
    curve = s[:, None] * tangent + CURVATURE * s[:, None] ** 2 * normal
    noisy = curve + rng.normal(0, NOISE_SD, curve.shape)
    coordinate = noisy @ pilot
    center = float(coordinate.mean())
    latent_variance = max(0.0, float(coordinate.var(ddof=1)) - NOISE_SD**2)
    padded_radius = (3 * latent_variance) ** 0.5 + PADDING
    return pilot, center, padded_radius


def _projects_inside(pilot: Any, tangent: Any, normal: Any, center: float, radius: float) -> bool:
    linear = float(tangent @ pilot)
    quadratic = CURVATURE * float(normal @ pilot)
    endpoints = [-CHART_HALF_WIDTH, CHART_HALF_WIDTH]
    if quadratic:
        critical = -linear / (2 * quadratic)
        if abs(critical) < CHART_HALF_WIDTH:
            endpoints.append(critical)
    return max(abs(linear * s + quadratic * s**2 - center) for s in endpoints) <= radius


def _validation_readings(
    np: Any, rng: Any, sites: int, mass: float, pilot: Any, tangent: Any, normal: Any, center: float
) -> Any:
    s = rng.uniform(-CHART_HALF_WIDTH, CHART_HALF_WIDTH, sites)
    s[rng.random(sites) < mass] = 0.65
    projected = s * (tangent @ pilot) + CURVATURE * s**2 * (normal @ pilot)
    return projected[:, None] - center + rng.normal(0, NOISE_SD, (sites, CAP))


def main() -> None:
    np = import_module("numpy")
    rng = np.random.default_rng(SEED)
    angle = atan2(4, 3)
    tangent = np.array([cos(angle), sin(angle)])
    normal = np.array([-sin(angle), cos(angle)])
    print(f"seed={SEED} trials={TRIALS} budget={BUDGET} training_cost={TRAINING_COST}")
    print("omitted_mass padded_cover adaptive_reject fixed_reject median_adaptive_total")
    for mass in (0.0, 0.002, 0.006):
        padded_cover = adaptive_reject = fixed_reject = 0
        charges = []
        for _ in range(TRIALS):
            pilot, center, radius = _fit_projection(np, rng, tangent, normal)
            padded_cover += _projects_inside(pilot, tangent, normal, center, radius)
            outside = radius + MARGIN
            adaptive_readings = _validation_readings(
                np, rng, VALIDATION_BUDGET // 12, mass, pilot, tangent, normal, center
            )
            reject, cost, _ = _adaptive(
                np, adaptive_readings, radius, outside, NOISE_SD, VALIDATION_BUDGET
            )
            adaptive_reject += reject
            charges.append(TRAINING_COST + cost)

            fixed_readings = _validation_readings(
                np, rng, VALIDATION_BUDGET // CAP, mass, pilot, tangent, normal, center
            )
            fixed_reject += int(np.any(np.abs(fixed_readings.mean(axis=1)) > (radius + outside) / 2))
        print(mass, padded_cover, adaptive_reject, fixed_reject, median(charges))


if __name__ == "__main__":
    main()
