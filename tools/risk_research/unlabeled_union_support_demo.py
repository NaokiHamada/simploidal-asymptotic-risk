"""Replay union support validation after fitting two unlabeled crossing arcs."""

from __future__ import annotations

from importlib import import_module
from math import cos, sin, sqrt
from statistics import median
from typing import Any

from tools.risk_research.adaptive_omitted_mass_demo import _first_crossing
from tools.risk_research.implicit_chart_initializer_demo import _initializer, _residual
from tools.risk_research.parametric_implicit_endpoints_demo import _curve_points

SEED = 5_065_019
NOISE = 0.04
TRAINING = 3_072
CALIBRATION_PAIRS = 48
TOTAL_BUDGET = 12_288
TRAINING_CHARGE = TRAINING + 2 * CALIBRATION_PAIRS
VALIDATION_BUDGET = TOTAL_BUDGET - TRAINING_CHARGE
CAP = 72
PLANNED_SITES = 500
FIXED_SITES = VALIDATION_BUDGET // CAP
FIT_TRIALS = 6
VALIDATION_TRIALS = 16
GAP = 0.11


def _latent(np: Any, rng: Any, charts: Any, spans: Any, count: int, omission: float, extension: float) -> Any:
    labels = rng.integers(0, 2, count)
    positions = rng.uniform(spans[labels, 0], spans[labels, 1])
    omitted = rng.random(count) < omission
    positions[omitted] = spans[labels[omitted], 1] + extension
    result = np.empty((count, 2))
    for index in range(2):
        selected = labels == index
        result[selected] = _curve_points(np, charts[index], positions[selected])
    return result


def _noise_calibration(np: Any, stats: Any, rng: Any) -> tuple[float, float]:
    pairs = rng.normal(0, NOISE, (CALIBRATION_PAIRS, 2, 2))
    differences = (pairs[:, 0] - pairs[:, 1]) / sqrt(2)
    sum_squares = float(np.square(differences).sum())
    degrees = differences.size
    return sqrt(sum_squares / degrees), sqrt(sum_squares / float(stats.chi2.ppf(0.025, degrees)))


def _fit_occupied_charts(
    np: Any, optimize: Any, rng: Any, readings: Any, estimated_noise: float
) -> list[tuple[Any, float, float]] | None:
    first = _initializer(np, optimize, readings, estimated_noise, rng)
    if first is None:
        return None
    remaining = readings[np.abs(_residual(readings, first)) > 3.1 * estimated_noise]
    second = _initializer(np, optimize, remaining, estimated_noise, rng)
    if second is None:
        return None
    charts = (first, second)
    residuals = np.column_stack([np.abs(_residual(readings, chart)) for chart in charts])
    winners = np.argmin(residuals, axis=1)
    occupied = []
    for i, chart in enumerate(charts):
        selected = (winners == i) & (residuals[:, i] < 4 * estimated_noise)
        if np.count_nonzero(selected) < 30:
            return None
        angle = float(chart[0])
        axial = np.array([cos(angle), sin(angle)])
        lo, hi = np.quantile(readings[selected] @ axial, [0.01, 0.99]) + np.array([-0.12, 0.12])
        occupied.append((chart, float(lo), float(hi)))
    return occupied


def _fit_regions(np: Any, optimize: Any, rng: Any, readings: Any, estimated_noise: float) -> tuple[Any, Any] | None:
    occupied = _fit_occupied_charts(np, optimize, rng, readings, estimated_noise)
    return _coarse_regions(np, occupied) if occupied is not None else None


def _coarse_regions(np: Any, occupied: list[tuple[Any, float, float]]) -> tuple[Any, Any]:
    normals, bounds = [], []
    for chart, lo, hi in occupied:
        angle, offset, slope, curvature = map(float, chart)
        axial = np.array([cos(angle), sin(angle)])
        transverse = np.array([-sin(angle), cos(angle)])
        projected = [lo, hi]
        if curvature and lo < -slope / (2 * curvature) < hi:
            projected.append(-slope / (2 * curvature))
        ordinates = [offset + slope * x + curvature * x**2 for x in projected]
        normals.append(np.stack([axial, -axial, transverse, -transverse]))
        bounds.append([hi, -lo, max(ordinates) + 0.10, -min(ordinates) + 0.10])
    return np.stack(normals), np.array(bounds)


def _gaps(np: Any, values: Any, normals: Any, bounds: Any) -> Any:
    return np.einsum("...d,ifd->...if", values, normals) - bounds


def _covers_arcs(np: Any, charts: Any, spans: Any, normals: Any, bounds: Any) -> bool:
    for chart, (lo, hi) in zip(charts, spans, strict=True):
        angle, offset, slope, curvature = chart
        tangent = np.array([cos(angle), sin(angle)])
        normal = np.array([-sin(angle), cos(angle)])
        crossings = [lo, hi]
        for facet, bound in zip(normals.reshape(-1, 2), bounds.ravel(), strict=True):
            cross = facet @ normal
            roots = np.polynomial.polynomial.polyroots([offset * cross - bound, facet @ tangent + slope * cross, curvature * cross])
            crossings.extend(float(root.real) for root in roots if abs(root.imag) < 1e-10 and lo < root.real < hi)
        endpoints = np.sort(crossings)
        points = _curve_points(np, chart, np.r_[endpoints, (endpoints[1:] + endpoints[:-1]) / 2])
        if np.any(_gaps(np, points, normals, bounds).max(axis=-1).min(axis=-1) > 1e-9):
            return False
    return True


def _adaptive(np: Any, readings: Any, normals: Any, bounds: Any, upper_noise: float) -> tuple[bool, int, bool]:
    centered = _gaps(np, readings, normals, bounds).transpose(0, 2, 3, 1)
    scores = ((centered - GAP / 2) * GAP / upper_noise**2).cumsum(axis=-1)
    shape = scores.shape[:-1]
    m = normals.shape[1]
    size = len(readings)
    upper = _first_crossing(np, scores.reshape(-1, CAP) >= np.log(20 * m * size)).reshape(shape)
    lower = _first_crossing(np, scores.reshape(-1, CAP) <= -np.log(16 * len(normals))).reshape(shape)
    confirmed = upper.min(axis=-1).max(axis=-1)
    compatible = lower.max(axis=-1).min(axis=-1)
    hits = np.flatnonzero((confirmed <= compatible) & (confirmed <= CAP))
    inspected = len(readings) if not len(hits) else int(hits[0]) + 1
    cost = int(np.minimum(np.minimum(confirmed, compatible), CAP)[:inspected].sum())
    return bool(len(hits)) and cost <= VALIDATION_BUDGET, min(cost, VALIDATION_BUDGET), cost > VALIDATION_BUDGET


def _fixed(np: Any, stats: Any, readings: Any, normals: Any, bounds: Any, upper_noise: float) -> bool:
    limit = float(stats.norm.isf(0.05 / (len(readings) * normals.shape[1]))) * upper_noise / sqrt(CAP)
    return bool(np.any(_gaps(np, readings.mean(axis=1), normals, bounds).max(axis=-1).min(axis=-1) > limit))


def main() -> None:
    np = import_module("numpy")
    scipy = import_module("scipy.optimize")
    stats = import_module("scipy.stats")
    rng = np.random.default_rng(SEED)
    spans = np.array([[-0.8, 0.65], [-0.7, 0.8]])
    print(f"seed={SEED} fit_trials={FIT_TRIALS} validation_trials_per_fit={VALIDATION_TRIALS}")
    print(f"budget={TOTAL_BUDGET} fit_and_calibration={TRAINING_CHARGE} cap={CAP} adaptive_sites={PLANNED_SITES} fixed_sites={FIXED_SITES}")
    print(
        "angle curvature omission extension fit_failures covered_fits calibrated_fits separated_fits "
        "adaptive_reject fixed_reject exhausted adaptive_median_total"
    )
    for angle, curvature in ((0.86, 0.55), (0.86, 0.36), (0.48, 0.55), (0.48, 0.36)):
        charts = np.array([[0, 0, 0, curvature], [angle, 0, 0, -curvature - 0.10]])
        fitted_regions = []
        covered = calibrated = 0
        for _ in range(FIT_TRIALS):
            estimated, upper = _noise_calibration(np, stats, rng)
            training = _latent(np, rng, charts, spans, TRAINING, 0.008, 0.45)
            training += rng.normal(0, NOISE, (TRAINING, 2))
            fitted = _fit_regions(np, scipy, rng, training, estimated)
            if fitted is None:
                continue
            normals, bounds = fitted
            calibrated += upper >= NOISE
            covered += _covers_arcs(np, charts, spans, normals, bounds)
            fitted_regions.append((normals, bounds, upper))
        failures = FIT_TRIALS - len(fitted_regions)
        validation_seed = int(rng.integers(0, 2**63 - 1))

        for omission, extension in ((0.0, 0.45), (0.008, 0.45), (0.008, 0.24)):
            validation_rng = np.random.default_rng(validation_seed)
            extensions = np.stack([
                _curve_points(np, chart, np.array([span[1] + extension]))[0]
                for chart, span in zip(charts, spans, strict=True)
            ])
            separated = adaptive = fixed = exhausted = 0
            costs = []
            for normals, bounds, upper in fitted_regions:
                separated += bool(np.all(_gaps(np, extensions, normals, bounds).max(axis=-1) >= GAP))
                for _ in range(VALIDATION_TRIALS):
                    sites = _latent(np, validation_rng, charts, spans, PLANNED_SITES, omission, extension)
                    readings = sites[:, None, :] + validation_rng.normal(0, NOISE, (PLANNED_SITES, CAP, 2))
                    reject, cost, overrun = _adaptive(np, readings, normals, bounds, upper)
                    adaptive += reject
                    exhausted += overrun
                    costs.append(TRAINING_CHARGE + cost)
                    sites = _latent(np, validation_rng, charts, spans, FIXED_SITES, omission, extension)
                    readings = sites[:, None, :] + validation_rng.normal(0, NOISE, (FIXED_SITES, CAP, 2))
                    fixed += _fixed(np, stats, readings, normals, bounds, upper)
            print(
                angle, curvature, omission, extension, failures, covered, calibrated, separated,
                adaptive, fixed, exhausted, median(costs) if costs else "unresolved", flush=True,
            )


if __name__ == "__main__":
    main()
