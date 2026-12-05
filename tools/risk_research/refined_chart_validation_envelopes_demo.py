"""Replay the effect of subdividing validation envelopes on crossing arcs."""

from __future__ import annotations

from importlib import import_module
from math import cos, sin
from statistics import median
from typing import Any

from tools.risk_research.parametric_implicit_endpoints_demo import _curve_points
from tools.risk_research.unlabeled_union_support_demo import (
    CAP,
    GAP,
    NOISE,
    PLANNED_SITES,
    TOTAL_BUDGET,
    TRAINING,
    TRAINING_CHARGE,
    _adaptive,
    _coarse_regions,
    _covers_arcs,
    _fit_occupied_charts,
    _gaps,
    _latent,
    _noise_calibration,
)

PAD = 0.090
SEED = 3_110_624
FIT_TRIALS = 5
VALIDATION_TRIALS = 12
DIVISIONS = (0, 1, 2, 4)


def _chord_regions(np: Any, occupied: list[tuple[Any, float, float]], pieces: int) -> tuple[Any, Any]:
    normals, bounds = [], []
    for chart, lo, hi in occupied:
        positions = np.linspace(lo, hi, pieces + 1)
        endpoints = _curve_points(np, chart, positions)
        piece_width = (hi - lo) / pieces
        interpolation = abs(chart[3]) * piece_width**2 / 4
        width = PAD + interpolation
        for first, second in zip(endpoints[:-1], endpoints[1:], strict=True):
            difference = second - first
            axial = difference / np.linalg.norm(difference)
            transverse = np.array([-axial[1], axial[0]])
            normals.append(np.stack([axial, -axial, transverse, -transverse]))
            bounds.append([
                float(second @ axial) + width, -float(first @ axial) + width,
                float(first @ transverse) + width, -float(first @ transverse) + width,
            ])
    return np.stack(normals), np.array(bounds)


def _bump_points(np: Any, charts: Any) -> Any:
    return np.stack([
        _curve_points(np, chart, np.array([0.0]))[0]
        + sign * 0.33 * np.array([-sin(chart[0]), cos(chart[0])])
        for chart, sign in zip(charts, (1, -1), strict=True)
    ])


def _bumped_latent(np: Any, rng: Any, charts: Any, spans: Any, bump: Any) -> Any:
    sites = _latent(np, rng, charts, spans, PLANNED_SITES, 0.0, 0.24)
    selected = rng.random(PLANNED_SITES) < 0.008
    labels = rng.integers(0, 2, size=np.count_nonzero(selected))
    sites[selected] = bump[labels]
    return sites


def main() -> None:
    np = import_module("numpy")
    scipy = import_module("scipy.optimize")
    stats = import_module("scipy.stats")
    rng = np.random.default_rng(SEED)
    spans = np.array([[-0.8, 0.65], [-0.7, 0.8]])
    print(f"seed={SEED} fits={FIT_TRIALS} tests_per_fit={VALIDATION_TRIALS} budget={TOTAL_BUDGET} pad={PAD:g}")
    print(
        "angle curvature pieces fit_failures covered endpoint_separated bump_separated "
        "null_reject endpoint_reject bump_reject exhausted null_median_total"
    )
    for angle, curvature in ((0.48, 0.36), (0.86, 0.55)):
        charts = np.array([[0, 0, 0, curvature], [angle, 0, 0, -curvature - 0.10]])
        extension = 0.24
        extensions = np.stack([
            _curve_points(np, chart, np.array([span[1] + extension]))[0]
            for chart, span in zip(charts, spans, strict=True)
        ])
        bump = _bump_points(np, charts)
        fits = []
        for _ in range(FIT_TRIALS):
            estimated, upper = _noise_calibration(np, stats, rng)
            training = _latent(np, rng, charts, spans, TRAINING, 0.008, 0.45)
            training += rng.normal(0, NOISE, (TRAINING, 2))
            fitted = _fit_occupied_charts(np, scipy, rng, training, estimated)
            if fitted is not None:
                fits.append((fitted, upper))
        validation_seed = int(rng.integers(0, 2**63 - 1))
        for pieces in DIVISIONS:
            validation_rng = np.random.default_rng(validation_seed)
            covered = endpoint_separated = bump_separated = exhausted = 0
            null_reject = endpoint_reject = bump_reject = 0
            null_cost = []
            for fitted, upper in fits:
                normals, bounds = _chord_regions(np, fitted, pieces) if pieces else _coarse_regions(np, fitted)
                covered += _covers_arcs(np, charts, spans, normals, bounds)
                endpoint_separated += bool(np.all(_gaps(np, extensions, normals, bounds).max(axis=-1) >= GAP))
                bump_separated += bool(np.all(_gaps(np, bump, normals, bounds).max(axis=-1) >= GAP))
                for _ in range(VALIDATION_TRIALS):
                    for omission in (0.0, 0.008):
                        sites = _latent(np, validation_rng, charts, spans, PLANNED_SITES, omission, extension)
                        readings = sites[:, None, :] + validation_rng.normal(0, NOISE, (PLANNED_SITES, CAP, 2))
                        reject, cost, overrun = _adaptive(np, readings, normals, bounds, upper)
                        if omission:
                            endpoint_reject += reject
                        else:
                            null_reject += reject
                            null_cost.append(TRAINING_CHARGE + cost)
                        exhausted += overrun
                    sites = _bumped_latent(np, validation_rng, charts, spans, bump)
                    readings = sites[:, None, :] + validation_rng.normal(0, NOISE, (PLANNED_SITES, CAP, 2))
                    reject, _, overrun = _adaptive(np, readings, normals, bounds, upper)
                    bump_reject += reject
                    exhausted += overrun
            print(
                angle, curvature, pieces, FIT_TRIALS - len(fits), covered, endpoint_separated, bump_separated,
                null_reject, endpoint_reject, bump_reject, exhausted,
                median(null_cost) if null_cost else "unresolved", flush=True,
            )


if __name__ == "__main__":
    main()
