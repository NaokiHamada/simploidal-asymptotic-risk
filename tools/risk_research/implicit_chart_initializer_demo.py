"""Replay a data-driven initialization for two implicit quadratic charts."""

from __future__ import annotations

from importlib import import_module
from math import atan2, cos, pi, sin
from statistics import median
from typing import Any

from tools.risk_research.parametric_implicit_endpoints_demo import (
    _curve_points,
    _estimate_endpoints,
    _estimate_factors,
    _moments,
)


def _residual(points: Any, chart: Any) -> Any:
    angle, constant, slope, curvature = chart
    tangent = points[:, 0] * cos(angle) + points[:, 1] * sin(angle)
    normal = -points[:, 0] * sin(angle) + points[:, 1] * cos(angle)
    vertical_residual = normal - constant - slope * tangent - curvature * tangent**2
    return vertical_residual / (1 + (slope + 2 * curvature * tangent) ** 2) ** 0.5


def _initializer(np: Any, optimize: Any, points: Any, std: float, rng: Any) -> Any:
    if len(points) < 6:
        return None
    subset = points[rng.choice(len(points), min(2048, len(points)), replace=False)]
    best_score = -1.0
    best = None
    for _ in range(200):
        sample = subset[rng.choice(len(subset), 6, replace=False)]
        for angle in np.arange(12) * pi / 12 - pi / 2:
            tangent = sample[:, 0] * cos(angle) + sample[:, 1] * sin(angle)
            normal = -sample[:, 0] * sin(angle) + sample[:, 1] * cos(angle)
            if np.ptp(tangent) < 0.45:
                continue
            design = np.column_stack([np.ones(len(tangent)), tangent, tangent * tangent])
            coeff = np.linalg.lstsq(design, normal, rcond=None)[0]
            constant, slope, curvature = coeff
            if not (0.15 < abs(curvature) < 1.7 and abs(constant) < 0.45 and abs(slope) < 1):
                continue
            candidate = np.r_[angle, coeff]
            if np.median(np.abs(_residual(sample, candidate))) > 1.8 * std:
                continue
            scaled = _residual(subset, candidate) / (2.8 * std)
            score = float(np.maximum(1 - scaled**2, 0).sum())
            if score > best_score:
                best_score = score
                best = candidate

    if best is None:
        return None
    inliers = subset[np.abs(_residual(subset, best)) < 3.5 * std]
    if len(inliers) < 6:
        return None
    fit = optimize.least_squares(
        lambda chart: _residual(inliers, chart), best,
        loss="soft_l1", f_scale=std, max_nfev=60,
    )
    return fit.x


def _loss(np: Any, optimize: Any, moment: Any, fitted: Any, truth: Any) -> float:
    endpoints = [
        _curve_points(np, fitted[i], np.array(_estimate_endpoints(np, optimize, moment, fitted, i)))
        for i in range(2)
    ]

    def distance(first: Any, second: Any) -> float:
        forward = np.linalg.norm(first - second, axis=1).max()
        reverse = np.linalg.norm(first - second[::-1], axis=1).max()
        return float(min(forward, reverse))

    return min(
        max(distance(endpoints[0], truth[i]), distance(endpoints[1], truth[1 - i]))
        for i in (0, 1)
    )


def main() -> None:
    np = import_module("numpy")
    optimize = import_module("scipy.optimize")
    rng = np.random.default_rng(64_729)
    initializer_rng = np.random.default_rng(62_259)
    charts = np.array([[0, 0, 0, 0.55], [atan2(4, 3), 0, 0, -0.65]])
    spans = np.array([[-0.8, 0.65], [-0.7, 0.8]])
    truth = [_curve_points(np, charts[i], spans[i]) for i in range(2)]
    print("seed=64729 initializer_seed=62259 trials=8")
    print("sites noise_std unresolved initializer_only_error refined_error")
    for sites in (4_096, 32_768):
        for std in (0.015, 0.04):
            before, after = [], []
            unresolved = 0
            for _ in range(8):
                labels = rng.integers(0, 2, sites)
                observations = rng.normal(0, std, (sites, 2))
                for i in range(2):
                    selected = labels == i
                    coordinates = rng.uniform(*spans[i], size=np.count_nonzero(selected))
                    observations[selected] += _curve_points(np, charts[i], coordinates)

                screening, estimating = np.split(observations, 2)
                first = _initializer(np, optimize, screening, std, initializer_rng)
                if first is None:
                    unresolved += 1
                    continue
                remaining = screening[np.abs(_residual(screening, first)) > 3.1 * std]
                second = _initializer(np, optimize, remaining, std, initializer_rng)
                if second is None:
                    unresolved += 1
                    continue

                initial = np.stack([first, second])
                moments = _moments(np, estimating, std**2, 8)
                _, refined = _estimate_factors(np, optimize, moments, initial)
                before.append(_loss(np, optimize, moments, initial, truth))
                after.append(_loss(np, optimize, moments, refined, truth))

            initial_median = f"{median(before):.7g}" if before else "unresolved"
            refined_median = f"{median(after):.7g}" if after else "unresolved"
            print(sites, std, unresolved, initial_median, refined_median, flush=True)


if __name__ == "__main__":
    main()
