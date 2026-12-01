"""Exact finite allocations with at most two different per-face counts."""

from collections.abc import Sequence
from fractions import Fraction
from heapq import merge
from itertools import groupby
from math import gcd, isqrt, lcm


def _stationary_floor(budget: int, low: int, radicand: Fraction) -> int:
    """Round the stationary point down using integer square roots."""
    divisor = low**2 - radicand
    if not divisor:
        return budget // (2 * low)
    rational = budget * low / divisor
    radical = -budget / divisor
    denominator = lcm(rational.denominator, radical.denominator)
    scaled_radical = (radical * denominator) ** 2 * radicand
    root = isqrt(scaled_radical.numerator // scaled_radical.denominator)
    signed = root if radical > 0 else -root - (root**2 != scaled_radical)
    return (int(rational * denominator) + signed) // denominator


def minimum_two_count_allocation(
    coefficients: Sequence[Fraction], minima: Sequence[int], budget: int
) -> tuple[int, ...] | None:
    """Minimize the population objective with at most two distinct counts.

    Coefficients must be nonnegative Fractions and per-face minima must be
    positive integers. Return None when no allocation meets the budget.
    """
    size = len(minima)
    if not size or len(coefficients) != size:
        raise ValueError("coefficients and minima must have matching nonzero lengths")
    if any(not isinstance(c, Fraction) or c < 0 for c in coefficients):
        raise ValueError("coefficients must be nonnegative Fractions")
    if any(not isinstance(p, int) or isinstance(p, bool) or p < 1 for p in minima):
        raise ValueError("minima must be positive integers")
    if not isinstance(budget, int) or isinstance(budget, bool) or budget < 0:
        raise ValueError("budget must be a nonnegative integer")
    if budget < sum(minima):
        return None

    total = sum(coefficients, Fraction(0))
    tallest = max(minima)
    equal, remainder = divmod(budget, size)
    best_risk = total / equal if not remainder and equal >= tallest else None
    winner: tuple[int, int, int, int] | None = None
    progressions: list[tuple[int, int] | None] = []
    for small_faces in range(1, size):
        large_faces = size - small_faces
        divisor = gcd(small_faces, large_faces)
        if budget % divisor:
            progressions.append(None)
        else:
            period = large_faces // divisor
            inverse = pow(small_faces // divisor, -1, period)
            progressions.append((period, (budget // divisor * inverse) % period))

    ordered = sorted(range(size), key=minima.__getitem__)
    by_floor = {minimum: list(faces) for minimum, faces in groupby(ordered, key=minima.__getitem__) if minimum <= equal}
    floors = list(by_floor)
    eligible: list[tuple[Fraction, int]] = []
    for threshold, following in zip(floors, [*floors[1:], equal], strict=True):
        incoming = sorted((coefficients[face], face) for face in by_floor[threshold])
        eligible = list(merge(eligible, incoming)) if eligible else incoming
        small_cost = Fraction(0)
        for small_faces, ((coefficient, _), progression) in enumerate(zip(eligible, progressions), start=1):
            small_cost += coefficient
            if progression is None:
                continue
            period, residue = progression
            large_faces = size - small_faces
            upper = min(following, equal, (budget - large_faces * tallest) // small_faces)
            first = threshold + (residue - threshold) % period
            last = upper - (upper - residue) % period
            if first > last:
                continue
            large_cost = total - small_cost
            if not small_cost:
                station = first
            elif not large_cost:
                station = last
            else:
                station = _stationary_floor(budget, small_faces, small_faces * large_faces * large_cost / small_cost)
            before = station - (station - residue) % period
            for small in (max(first, min(last, before)), max(first, min(last, before + period))):
                large = (budget - small_faces * small) // large_faces
                risk = small_cost / small + large_cost / large
                if best_risk is None or risk < best_risk:
                    best_risk = risk
                    winner = threshold, small_faces, small, large

    if winner is None:
        return None if best_risk is None else (equal,) * size
    threshold, small_faces, small, large = winner
    cheapest = sorted((coefficients[i], i) for i, minimum in enumerate(minima) if minimum <= threshold)
    counts = [large] * size
    for _, i in cheapest[:small_faces]:
        counts[i] = small
    return tuple(counts)
