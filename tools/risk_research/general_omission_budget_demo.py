"""Replay joint geometry and validation beyond the chart-floor regime."""

from __future__ import annotations

from importlib import import_module
from itertools import product
from math import isclose
from typing import Any

COSTS = (1.0, 2.0, 5.0)
RISKS = (9.0, 1.0, 4.0)
WEIGHTS = (0.5, 0.3, 0.2)
EXPOSURE_TARGET = 8.0


def _omission_fraction(tolerance: float) -> float:
    left, right = 0.0, 1 / min(COSTS)
    for _ in range(70):
        middle = (left + right) / 2
        filled = sum(weight * min(1, cost * middle) for cost, weight in zip(COSTS, WEIGHTS, strict=True))
        if filled >= tolerance:
            right = middle
        else:
            left = middle
    return right


def _exposure(counts: Any, tolerance: float) -> tuple[float, float]:
    remaining = tolerance
    exposure = 0.0
    threshold = 0.0
    for chart in sorted(range(len(WEIGHTS)), key=lambda i: counts[i] / WEIGHTS[i]):
        fill = min(remaining, WEIGHTS[chart])
        threshold = counts[chart] / WEIGHTS[chart]
        exposure += threshold * fill
        remaining -= fill
        if remaining <= 0:
            break
    return exposure, threshold



def _dual_lower_bound(
    np: Any, optimize: Any, counts: Any, budget: float, tolerance: float, exposure: float
) -> float:
    costs = np.asarray(COSTS)
    risks = np.asarray(RISKS)
    weights = np.asarray(WEIGHTS)
    active = []
    if isclose(exposure, EXPOSURE_TARGET, abs_tol=1e-8):
        # A vertex has at most one fractional omission. Enumerate the active vertices
        # independently of the optimizer's positive-part representation.
        for pivot in range(len(WEIGHTS)):
            fixed = [i for i in range(len(WEIGHTS)) if i != pivot]
            for values in product((0, 1), repeat=len(fixed)):
                omission = np.zeros(len(WEIGHTS))
                omission[fixed] = values
                fraction = (tolerance - weights @ omission) / weights[pivot]
                if 0 <= fraction <= 1:
                    omission[pivot] = fraction
                    if isclose(float(counts @ omission), exposure, abs_tol=1e-8):
                        active.append(-omission)
    multipliers, _ = optimize.nnls(np.column_stack([costs, *active]), risks / counts**2)
    slopes = multipliers[0] * costs
    for multiplier, column in zip(multipliers[1:], active, strict=True):
        slopes += multiplier * column
    assert np.all(slopes >= 0)
    return float(
        2 * np.sqrt(risks * slopes).sum() - multipliers[0] * budget + multipliers[1:].sum() * EXPOSURE_TARGET
    )

def _optimize(np: Any, optimize: Any, budget: float, tolerance: float) -> tuple[Any, float, float]:
    costs = np.asarray(COSTS)
    risks = np.asarray(RISKS)
    weights = np.asarray(WEIGHTS)
    count = len(weights)
    u = _omission_fraction(tolerance)
    cheapest = np.where(costs * u <= 1, weights, 0)
    corner = budget * cheapest / (costs @ cheapest)
    balanced = budget / (count * costs)
    # A sufficiently small positive mixture retains the corner's exposure slack.
    mixture = (budget * u - EXPOSURE_TARGET) / (2 * budget * u)
    start_counts = (1 - mixture) * corner + mixture * balanced
    _, threshold = _exposure(start_counts, tolerance)
    start = np.r_[start_counts, threshold, np.maximum(weights * threshold - start_counts, 0)]

    # Variables are the site counts, the exposure threshold and the positive-part bounds.
    matrix = np.zeros((count + 2, 2 * count + 1))
    matrix[0, :count] = costs
    matrix[1, count] = tolerance
    matrix[1, count + 1 :] = -1
    matrix[2:, :count] = np.eye(count)
    matrix[2:, count] = -weights
    matrix[2:, count + 1 :] = np.eye(count)
    limits = optimize.LinearConstraint(
        matrix, np.r_[-np.inf, EXPOSURE_TARGET, np.zeros(count)], np.r_[budget, np.full(count + 1, np.inf)]
    )

    def objective(values: Any) -> float:
        return float(np.sum(risks / values[:count]))

    def gradient(values: Any) -> Any:
        return np.r_[-risks / values[:count] ** 2, np.zeros(count + 1)]

    solution = optimize.minimize(
        objective,
        start,
        jac=gradient,
        method="SLSQP",
        constraints=limits,
        bounds=optimize.Bounds(np.r_[np.full(count, 1e-8), np.zeros(count + 1)], np.inf),
        options={"ftol": 1e-12, "maxiter": 1000},
    )
    if not solution.success:
        raise RuntimeError(solution.message)
    counts = solution.x[:count]
    threshold = solution.x[count]
    exposure, _ = _exposure(counts, tolerance)
    witness = float(tolerance * threshold - np.maximum(weights * threshold - counts, 0).sum())
    assert isclose(float(costs @ counts), budget, abs_tol=1e-8)
    assert exposure >= EXPOSURE_TARGET - 1e-8
    assert witness >= EXPOSURE_TARGET - 1e-8
    assert exposure >= witness - 1e-8
    objective_value = objective(solution.x)
    lower = _dual_lower_bound(np, optimize, counts, budget, tolerance, exposure)
    assert isclose(objective_value, lower, abs_tol=1e-8)
    return counts, objective_value, exposure


def main() -> None:
    np = import_module("numpy")
    optimize = import_module("scipy.optimize")
    small = 0.02
    floor_charge = sum(cost * weight * EXPOSURE_TARGET / small for cost, weight in zip(COSTS, WEIGHTS, strict=True))
    assert isclose(EXPOSURE_TARGET / _omission_fraction(small), floor_charge)
    print(f"tolerance={small:g} minimum_charge={floor_charge:g}")

    tolerance = 0.475
    u = _omission_fraction(tolerance)
    assert isclose(u, 0.25)
    minimum = EXPOSURE_TARGET / u
    eligible = tuple(weight if cost * u <= 1 else 0 for cost, weight in zip(COSTS, WEIGHTS, strict=True))
    eligible_charge = sum(cost * weight for cost, weight in zip(COSTS, eligible, strict=True))
    boundary = tuple(minimum * weight / eligible_charge for weight in eligible)
    assert isclose(_exposure(boundary, tolerance)[0], EXPOSURE_TARGET)
    print(f"tolerance={tolerance:g} minimum_charge={minimum:g} positive_counts_at_minimum=False")
    print("budget counts risk exposure")
    for budget in (34.0, 45.0, 90.0):
        counts, risk, exposure = _optimize(np, optimize, budget, tolerance)
        print(f"{budget:g} {','.join(f'{count:.4f}' for count in counts)} {risk:.6f} {exposure:.5f}")


if __name__ == "__main__":
    main()
