"""Exact robust row budgets for box-constrained evaluation weights."""

from collections.abc import Sequence
from fractions import Fraction
from heapq import heapify, heapreplace
from math import ceil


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


def _box_risk(
    scores: Sequence[Fraction],
    lower: Sequence[Fraction],
    capacities: Sequence[Fraction],
    remaining: Fraction,
) -> Fraction:
    risk = sum(
        (mass * score for mass, score in zip(lower, scores, strict=True)), Fraction()
    )
    if remaining:
        for i in sorted(range(len(scores)), key=scores.__getitem__, reverse=True):
            mass = min(remaining, capacities[i])
            risk += mass * scores[i]
            remaining -= mass
            if not remaining:
                break
    return risk


def _rational(value: Fraction | int) -> Fraction:
    if isinstance(value, bool) or not isinstance(value, (int, Fraction)):
        raise ValueError(
            "Coefficients, weight bounds, and target must be integers or fractions."
        )
    return Fraction(value)


def minimum_box_weight_counts(
    coefficients: Sequence[Fraction | int],
    floors: Sequence[int],
    lower: Sequence[Fraction | int],
    upper: Sequence[Fraction | int],
    target: Fraction | int,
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
    if (
        any(type(floor) is not int or floor < 1 for floor in floors)
        or type(allowance) is not int
        or allowance < 0
    ):
        raise ValueError("Floors must be positive and the allowance nonnegative.")
    costs = tuple(map(_rational, coefficients))
    minimum = tuple(map(_rational, lower))
    maximum = tuple(map(_rational, upper))
    goal = _rational(target)
    if any(cost < 0 for cost in costs) or goal < 0:
        raise ValueError("Coefficients and target must be nonnegative.")
    if any(
        not 0 <= lo <= hi <= 1 for lo, hi in zip(minimum, maximum, strict=True)
    ) or not sum(minimum) <= 1 <= sum(maximum):
        raise ValueError("Weight bounds must admit a probability vector.")

    capacities = [hi - lo for lo, hi in zip(minimum, maximum, strict=True)]
    remaining = 1 - sum(minimum, Fraction())
    floor_scores = [cost / floor for cost, floor in zip(costs, floors, strict=True)]
    if _box_risk(floor_scores, minimum, capacities, remaining) <= goal:
        return tuple(floors)
    if not goal or not allowance:
        return None
    if remaining == 1 and all(cap in (0, 1) for cap in maximum):
        direct = tuple(
            max(floor, ceil(cost / goal)) if cap else floor
            for cost, floor, cap in zip(costs, floors, maximum, strict=True)
        )
        return direct if sum(direct) - sum(floors) <= allowance else None
    active = [i for i, cap in enumerate(maximum) if cap]
    uniform_count = ceil(max(costs[i] for i in active) / goal)
    allowance = min(allowance, sum(max(0, uniform_count - floors[i]) for i in active))
    limit = 1
    while True:
        thresholds = {Fraction(0)}
        thresholds.update(
            coefficient / count
            for coefficient, floor, capacity in zip(
                costs, floors, capacities, strict=True
            )
            if coefficient and capacity
            for count in range(floor, floor + limit + 1)
        )
        best = _minimum_threshold_budget(
            costs, floors, thresholds, minimum, capacities, remaining, goal, limit
        )
        if best is not None or limit == allowance:
            return best
        limit = min(2 * limit, allowance)


def _minimum_threshold_budget(
    costs: Sequence[Fraction],
    floors: Sequence[int],
    thresholds: set[Fraction],
    minimum: Sequence[Fraction],
    capacities: Sequence[Fraction],
    remaining: Fraction,
    goal: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    best = None
    floor_total = sum(floors)
    for threshold in sorted(thresholds):
        counts = _threshold_counts(
            costs,
            floors,
            minimum,
            capacities,
            remaining,
            threshold,
            goal,
            allowance,
        )
        if counts is not None:
            best = counts
            allowance = sum(counts) - floor_total - 1
            if allowance < 0:
                break
    return best
