"""Exact maximizing weights for the continuous point-cell box problem."""

from collections import defaultdict
from collections.abc import Sequence
from fractions import Fraction

from tools.risk_research.robust_box_weights import _rational


def _validated_box(
    coefficients: Sequence[int | Fraction],
    lower: Sequence[int | Fraction],
    upper: Sequence[int | Fraction],
) -> tuple[tuple[Fraction, ...], tuple[Fraction, ...], tuple[Fraction, ...]]:
    if not coefficients or not (len(lower) == len(upper) == len(coefficients)):
        raise ValueError("Provide one coefficient and both bounds for each point.")
    costs = tuple(map(_rational, coefficients))
    lo = tuple(map(_rational, lower))
    hi = tuple(map(_rational, upper))
    if any(c <= 0 for c in costs):
        raise ValueError("Continuous saddle coefficients must be positive.")
    if any(not 0 <= a <= b <= 1 for a, b in zip(lo, hi, strict=True)) or not sum(
        lo
    ) <= 1 <= sum(hi):
        raise ValueError("Weight bounds must admit a probability vector.")
    return costs, lo, hi


def continuous_box_saddle_weights(
    coefficients: Sequence[int | Fraction],
    lower: Sequence[int | Fraction],
    upper: Sequence[int | Fraction],
) -> tuple[Fraction, ...]:
    """Return the exact clipped-proportion evaluation distribution."""
    costs, lo, hi = _validated_box(coefficients, lower, upper)
    mass = sum(lo, Fraction(0))
    if mass == 1:
        return lo
    if sum(hi) == 1:
        return hi

    deltas: defaultdict[Fraction, Fraction] = defaultdict(Fraction)
    for coefficient, a, b in zip(costs, lo, hi, strict=True):
        deltas[a / coefficient] += coefficient
        deltas[b / coefficient] -= coefficient
    slope = Fraction(0)
    left = Fraction(0)
    for right, change in sorted(deltas.items()):
        next_mass = mass + (right - left) * slope
        if next_mass >= 1:
            level = left + (1 - mass) / slope
            return tuple(
                min(b, max(a, coefficient * level))
                for coefficient, a, b in zip(costs, lo, hi, strict=True)
            )
        left, mass, slope = right, next_mass, slope + change
    raise AssertionError("The feasible sum must attain one.")


def continuous_floor_box_weights(
    coefficients: Sequence[int | Fraction],
    floors: Sequence[int | Fraction],
    lower: Sequence[int | Fraction],
    upper: Sequence[int | Fraction],
    penalty: int | Fraction,
) -> tuple[Fraction, ...]:
    """Return maximizing weights for a positive rational row-price penalty."""
    costs, lo, hi = _validated_box(coefficients, lower, upper)
    minima, nu = tuple(map(_rational, floors)), _rational(penalty)
    if len(minima) != len(costs) or any(floor <= 0 for floor in minima) or nu <= 0:
        raise ValueError("Provide positive floors and a positive row penalty.")
    mass = sum(lo, Fraction(0))
    if mass == 1:
        return lo
    if sum(hi) == 1:
        return hi

    activation = [
        nu * (floor / cost) ** 2 for floor, cost in zip(minima, costs, strict=True)
    ]
    changes: defaultdict[Fraction, Fraction] = defaultdict(Fraction)
    jumps: defaultdict[Fraction, list[tuple[int, Fraction]]] = defaultdict(list)
    for i, (cost, a, b, threshold) in enumerate(
        zip(costs, lo, hi, activation, strict=True)
    ):
        start, end = max(threshold, a / cost), b / cost
        if start < end:
            changes[start] += cost
            changes[end] -= cost
        increase = max(a, min(b, cost * threshold)) - a
        if increase:
            jumps[threshold].append((i, increase))

    def before_jumps(level: Fraction) -> list[Fraction]:
        return [
            min(b, max(a, cost * level)) if threshold < level else a
            for cost, a, b, threshold in zip(costs, lo, hi, activation, strict=True)
        ]

    slope = Fraction(0)
    left = Fraction(0)
    for right in sorted(changes.keys() | jumps.keys()):
        before = mass + (right - left) * slope
        if before >= 1:
            return tuple(before_jumps(left + (1 - mass) / slope))
        after = before + sum((increase for _, increase in jumps[right]), Fraction(0))
        if after >= 1:
            weights = before_jumps(right)
            remainder = 1 - before
            for i, increase in jumps[right]:
                added = min(increase, remainder)
                weights[i] += added
                remainder -= added
            return tuple(weights)
        left, mass, slope = right, after, slope + changes[right]
    raise AssertionError("The feasible weights must attain mass one.")
