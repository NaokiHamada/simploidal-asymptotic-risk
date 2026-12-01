"""Exact robust row budgets for box-constrained evaluation weights."""

from collections.abc import Sequence
from fractions import Fraction
from heapq import heapify, heapreplace


def _threshold_counts(
    coefficients: Sequence[Fraction],
    floors: Sequence[int],
    lower: Sequence[Fraction],
    capacities: Sequence[Fraction],
    remaining: Fraction,
    threshold: Fraction,
    target: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    def cost(i: int, count: int) -> Fraction:
        score = coefficients[i] / count
        return lower[i] * score + capacities[i] * max(Fraction(0), score - threshold)

    counts = list(floors)
    costs = [cost(i, floor) for i, floor in enumerate(floors)]
    risk = remaining * threshold + sum(costs)
    gains = [(cost(i, floor + 1) - costs[i], i) for i, floor in enumerate(floors)]
    heapify(gains)
    for extra in range(allowance + 1):
        if risk <= target:
            return tuple(counts)
        gain, i = gains[0]
        if extra == allowance or gain == 0:
            return None
        risk += gain
        counts[i] += 1
        heapreplace(gains, (cost(i, counts[i] + 1) - cost(i, counts[i]), i))
    raise AssertionError("The final allowance iteration must return.")


def minimum_box_weight_counts(
    coefficients: Sequence[Fraction],
    floors: Sequence[int],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    target: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    """Minimize total rows with at most an allowance above the floors.

    The robust risk is the maximum of sum(w[i]*coefficients[i]/n[i])
    over weights in the specified intervals that sum to one.
    """
    if not floors or not (len(coefficients) == len(floors) == len(lower) == len(upper)):
        raise ValueError(
            "Provide equal nonempty coefficient, floor, and weight bound sequences."
        )
    if any(floor < 1 for floor in floors) or allowance < 0:
        raise ValueError("Floors must be positive and the allowance nonnegative.")
    if any(coefficient < 0 for coefficient in coefficients) or target < 0:
        raise ValueError("Coefficients and target must be nonnegative.")
    if any(
        not 0 <= lo <= hi <= 1 for lo, hi in zip(lower, upper, strict=True)
    ) or not sum(lower) <= 1 <= sum(upper):
        raise ValueError("Weight bounds must admit a probability vector.")

    capacities = [hi - lo for lo, hi in zip(lower, upper, strict=True)]
    remaining = 1 - sum(lower, Fraction())
    thresholds = {Fraction(0)}
    thresholds.update(
        coefficient / count
        for coefficient, floor, capacity in zip(
            coefficients, floors, capacities, strict=True
        )
        if coefficient and capacity
        for count in range(floor, floor + allowance + 1)
    )
    best = None
    floor_total = sum(floors)
    for threshold in sorted(thresholds):
        counts = _threshold_counts(
            coefficients,
            floors,
            lower,
            capacities,
            remaining,
            threshold,
            target,
            allowance,
        )
        if counts is not None:
            best = counts
            allowance = sum(counts) - floor_total - 1
            if allowance < 0:
                break
    return best
