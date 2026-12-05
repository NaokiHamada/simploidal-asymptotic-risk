"""Replay finite-budget implicit moment fitting near a fixed two-chart initialization."""

from __future__ import annotations

from importlib import import_module
from math import atan2, cos, sin
from statistics import median
from typing import Any

Exponent = tuple[int, int]
Polynomial = dict[Exponent, float]
TRIALS = 24
SEED = 7_402_817


def _multiply(first: Polynomial, second: Polynomial) -> Polynomial:
    terms: Polynomial = {}
    for (i, j), a in first.items():
        for (k, ell), b in second.items():
            exponent = (i + k, j + ell)
            terms[exponent] = terms.get(exponent, 0.0) + a * b
    return terms


def _coordinate(angle: float) -> Polynomial:
    return {(1, 0): cos(angle), (0, 1): sin(angle)}


def _factor(chart: Any) -> Polynomial:
    angle, constant, slope, curvature = map(float, chart)
    coordinate = _coordinate(angle)
    squared = _multiply(coordinate, coordinate)
    terms = {(0, 0): -constant}
    for exponent, value in squared.items():
        terms[exponent] = -curvature * value
    terms[1, 0] = -sin(angle) - slope * cos(angle)
    terms[0, 1] = cos(angle) - slope * sin(angle)
    return terms


def _moments(np: Any, observations: Any, variance: float, degree: int) -> Any:
    def corrections(values: Any) -> Any:
        columns = [np.ones_like(values), values]
        for k in range(1, degree):
            columns.append(values * columns[-1] - k * variance * columns[-2])
        return np.column_stack(columns)

    left = corrections(observations[:, 0])
    right = corrections(observations[:, 1])
    return left.T @ right / len(observations)


def _estimate_factors(np: Any, optimize: Any, moments: Any, initial: Any) -> tuple[Any, Any]:
    basis = [(i, total - i) for total in range(5) for i in range(total + 1)]
    gram = np.array([[moments[i + k, j + ell] for k, ell in basis] for i, j in basis])
    observed = np.linalg.eigh(gram)[1][:, 0]

    def coefficients(charts: Any) -> Any:
        terms = _multiply(_factor(charts[:4]), _factor(charts[4:]))
        vector = np.array([terms.get(exponent, 0.0) for exponent in basis])
        return vector / np.linalg.norm(vector)

    if observed @ coefficients(initial.ravel()) < 0:
        observed = -observed
    estimated = optimize.least_squares(
        lambda charts: coefficients(charts) - observed, initial.ravel(), max_nfev=150
    )
    scale = np.maximum(np.sqrt(np.maximum(gram.diagonal(), 0)), 0.03)
    constrained = optimize.least_squares(
        lambda charts: (gram @ coefficients(charts)) / scale,
        initial.ravel(),
        max_nfev=150,
    )
    return estimated.x.reshape(2, 4), constrained.x.reshape(2, 4)


def _estimate_endpoints(
    np: Any, optimize: Any, moments: Any, charts: Any, index: int
) -> tuple[float, float]:
    angle, constant, slope, curvature = map(float, charts[index])
    other = _factor(charts[1 - index])
    coordinate = _coordinate(angle)
    weighted = other
    observed = []
    for _ in range(7):
        observed.append(sum(factor * moments[i, j] for (i, j), factor in weighted.items()))
        weighted = _multiply(weighted, coordinate)

    poly = np.polynomial.Polynomial
    parameter = poly([0.0, 1.0])
    normal = poly([constant, slope, curvature])
    curve_x = cos(angle) * parameter - sin(angle) * normal
    curve_y = sin(angle) * parameter + cos(angle) * normal
    weight = sum(coefficient * curve_x**i * curve_y**j for (i, j), coefficient in other.items())
    integrals = [(weight * parameter**k).integ() for k in range(7)]

    def residual(params: Any) -> Any:
        center, halfwidth, density = params
        left, right = center - halfwidth, center + halfwidth
        prediction = [density * (integral(right) - integral(left)) for integral in integrals]
        return np.r_[np.asarray(prediction) - observed, max(0.0, abs(center) + halfwidth - 1)]

    fitted = optimize.least_squares(
        residual, (0.0, 0.6, 0.4),
        bounds=([-0.5, 0.1, 0.001], [0.5, 0.99, 5.0]),
        max_nfev=150,
    )
    center, halfwidth, _ = fitted.x
    return float(center - halfwidth), float(center + halfwidth)


def _curve_points(np: Any, chart: Any, coordinate: Any) -> Any:
    angle, constant, slope, curvature = map(float, chart)
    normal = constant + slope * coordinate + curvature * coordinate**2
    return np.column_stack([
        cos(angle) * coordinate - sin(angle) * normal,
        sin(angle) * coordinate + cos(angle) * normal,
    ])


def _loss(np: Any, optimize: Any, moments: Any, charts: Any, truth: Any) -> float:
    endpoints = [
        _curve_points(np, charts[i], np.array(_estimate_endpoints(np, optimize, moments, charts, i)))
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
    rng = np.random.default_rng(SEED)
    charts = np.array([[0, 0, 0, 0.55], [atan2(4, 3), 0, 0, -0.65]])
    spans = np.array([[-0.8, 0.65], [-0.7, 0.8]])
    truth = np.array([_curve_points(np, charts[i], spans[i]) for i in range(2)])
    print(f"seed={SEED} trials={TRIALS} numpy={np.__version__}")
    print("sites noise_std kernel_projection_error constrained_moments_error oracle_factor_error")
    for sites in (4_096, 32_768):
        for std in (0.015, 0.04):
            fitted_losses, constrained_losses, known_losses = [], [], []
            for _ in range(TRIALS):
                labels = rng.integers(0, 2, size=sites)
                observations = rng.normal(0, std, (sites, 2))
                for index in range(2):
                    selected = labels == index
                    coordinate = rng.uniform(*spans[index], size=np.count_nonzero(selected))
                    observations[selected] += _curve_points(np, charts[index], coordinate)
                moments = _moments(np, observations, std**2, 8)
                initial = charts + rng.normal(0, 0.05, charts.shape)
                estimated, constrained = _estimate_factors(np, optimize, moments, initial)
                fitted_losses.append(_loss(np, optimize, moments, estimated, truth))
                constrained_losses.append(_loss(np, optimize, moments, constrained, truth))
                known_losses.append(_loss(np, optimize, moments, charts, truth))
            print(
                sites, std, f"{median(fitted_losses):.7g}", f"{median(constrained_losses):.7g}",
                f"{median(known_losses):.7g}",
            )


if __name__ == "__main__":
    main()
