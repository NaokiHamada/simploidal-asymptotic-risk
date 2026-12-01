"""Exact maximizing weights for the continuous point-cell box problem."""

from collections import defaultdict
from collections.abc import Sequence
from fractions import Fraction

from tools.risk_research.robust_box_weights import _rational


def continuous_box_saddle_weights(
    coefficients: Sequence[int | Fraction],
    lower: Sequence[int | Fraction],
    upper: Sequence[int | Fraction],
) -> tuple[Fraction, ...]:
    """Return the exact clipped-proportion evaluation distribution."""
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
