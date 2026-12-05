"""Replay the optimal omitted-mass exponent and its integer schedule."""

from __future__ import annotations

from collections.abc import Callable
from math import ceil, exp, expm1, isclose, log1p

WEIGHTS = (0.5, 0.3, 0.2)
COSTS = (1.0, 2.0, 5.0)
BUDGET = 400.0


def _root(omission_at: Callable[[float], tuple[float, ...]], tolerance: float) -> tuple[float, tuple[float, ...]]:
    def mass(rate: float) -> float:
        return sum(weight * value for weight, value in zip(WEIGHTS, omission_at(rate), strict=True))

    left, right = 0.0, 1.0
    while mass(right) < tolerance:
        right *= 2
    for _ in range(70):
        middle = (left + right) / 2
        if mass(middle) >= tolerance:
            right = middle
        else:
            left = middle
    return right, omission_at(right)


def _optimal_counts(
    budget: float, tolerance: float, confirmation: tuple[float, ...], linear: bool = False
) -> tuple[float, tuple[float, ...]]:
    def omission_at(rate: float) -> tuple[float, ...]:
        return tuple(
            min(1.0, (rate * cost if linear else -expm1(-rate * cost)) / chance)
            for cost, chance in zip(COSTS, confirmation, strict=True)
        )

    rate, omission = _root(omission_at, tolerance)
    denominator = tuple(
        weight * (1.0 if linear else exp(-rate * cost)) / chance if omitted < 1 else 0.0
        for weight, cost, chance, omitted in zip(WEIGHTS, COSTS, confirmation, omission, strict=True)
    )
    total = sum(count * cost for count, cost in zip(denominator, COSTS, strict=True))
    return rate, tuple(budget * count / total for count in denominator)


def _worst_exponent(counts: tuple[float, ...], tolerance: float, confirmation: tuple[float, ...]) -> float:
    # For a multiplier on the omission constraint, solve each chart's convex problem independently.
    remaining = tolerance - sum(weight for count, weight in zip(counts, WEIGHTS, strict=True) if count == 0)
    if remaining <= 0:
        return 0.0

    def omission_at(multiplier: float) -> tuple[float, ...]:
        return tuple(
            min(1.0, max(0.0, (1 - count * chance / (multiplier * weight)) / chance)) if count else 0.0
            for count, weight, chance in zip(counts, WEIGHTS, confirmation, strict=True)
        )

    _, omission = _root(omission_at, remaining)
    return -sum(
        count * log1p(-chance * value)
        for count, chance, value in zip(counts, confirmation, omission, strict=True)
        if count
    )


def main() -> None:
    print("tolerance confirmation optimum linear_plan rounded_plan counts")
    for tolerance, confirmation in ((0.02, (1.0, 1.0, 1.0)), (0.475, (1.0, 1.0, 1.0)), (0.65, (0.9, 0.8, 0.6))):
        rate, optimal = _optimal_counts(BUDGET, tolerance, confirmation)
        optimum = BUDGET * rate
        assert isclose(_worst_exponent(optimal, tolerance, confirmation), optimum, abs_tol=1e-8)
        _, linear = _optimal_counts(BUDGET, tolerance, confirmation, linear=True)
        linear_performance = _worst_exponent(linear, tolerance, confirmation)
        rounding_charge = sum(COSTS)
        _, reserved = _optimal_counts(BUDGET - rounding_charge, tolerance, confirmation)
        rounded = tuple(float(ceil(count)) for count in reserved)
        rounded_performance = _worst_exponent(rounded, tolerance, confirmation)
        assert rounded_performance >= (BUDGET - rounding_charge) * rate - 1e-8
        assert sum(count * cost for count, cost in zip(rounded, COSTS, strict=True)) <= BUDGET
        assert max(linear_performance, rounded_performance) <= optimum + 1e-8
        print(f"{tolerance:g} {confirmation} {optimum:.6f} {linear_performance:.6f} {rounded_performance:.6f} {rounded}")


if __name__ == "__main__":
    main()
