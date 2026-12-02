"""Exact risk-target counts for two faces under several evaluation profiles."""

from collections.abc import Sequence
from fractions import Fraction
from math import isqrt, lcm
from typing import overload


def _feasible_first_counts(
    budget: int,
    floors: tuple[int, int],
    profiles: Sequence[tuple[int, int, int]],
) -> tuple[int, int] | None:
    lower, upper = floors[0], budget - floors[1]
    for target, first, second in profiles:
        linear = second - first - target * budget
        discriminant = linear**2 - 4 * target * first * budget
        if discriminant < 0:
            return None
        radius = isqrt(discriminant)
        width = 2 * target
        lower = max(lower, -((linear + radius) // width))
        upper = min(upper, (radius - linear) // width)
        if lower > upper:
            return None
    return lower, upper


@overload
def minimum_two_face_robust_counts(
    coefficients: Sequence[tuple[Fraction, Fraction]],
    floors: tuple[int, int],
    target: Fraction,
    *,
    maximum_total: None = None,
) -> tuple[int, int]: ...


@overload
def minimum_two_face_robust_counts(
    coefficients: Sequence[tuple[Fraction, Fraction]],
    floors: tuple[int, int],
    target: Fraction,
    *,
    maximum_total: int,
) -> tuple[int, int] | None: ...


def minimum_two_face_robust_counts(
    coefficients: Sequence[tuple[Fraction, Fraction]],
    floors: tuple[int, int],
    target: Fraction,
    *,
    maximum_total: int | None = None,
) -> tuple[int, int] | None:
    """Return minimum-total counts under the optional row cap."""
    if maximum_total is not None and (
        type(maximum_total) is not int or maximum_total < 0
    ):
        raise ValueError("maximum_total must be a nonnegative integer")
    if len(floors) != 2 or any(type(p) is not int or p < 1 for p in floors):
        raise ValueError("provide two positive integer floors")
    if not isinstance(target, Fraction) or target <= 0:
        raise ValueError("target must be a positive fraction")
    if not coefficients or any(
        len(profile) != 2 or any(not isinstance(c, Fraction) or c < 0 for c in profile)
        for profile in coefficients
    ):
        raise ValueError(
            "each evaluation profile must supply two nonnegative fractions"
        )

    scaled = []
    for first, second in coefficients:
        values = (target, first, second)
        scale = lcm(*(int(value.denominator) for value in values))
        a, b, c = (
            int(value.numerator) * (scale // int(value.denominator)) for value in values
        )
        scaled.append((a, b, c))
    # Each risk contribution individually must meet the target.
    floors = (
        max(floors[0], max(-(-first // target) for target, first, _ in scaled)),
        max(floors[1], max(-(-second // target) for target, _, second in scaled)),
    )
    equal = max(-(-(first + second) // target) for target, first, second in scaled)
    lower, upper = sum(floors), sum(max(floor, equal) for floor in floors)
    if maximum_total is not None and maximum_total < upper:
        upper = maximum_total
        if upper < lower or _feasible_first_counts(upper, floors, scaled) is None:
            return None
    while lower < upper:
        middle = (lower + upper) // 2
        if _feasible_first_counts(middle, floors, scaled) is None:
            lower = middle + 1
        else:
            upper = middle
    counts = _feasible_first_counts(lower, floors, scaled)
    assert counts is not None
    return counts[0], lower - counts[0]
