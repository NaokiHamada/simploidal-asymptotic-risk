"""Partition aligned faces under a fixed row-budget and risk penalty."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from itertools import accumulate, pairwise
from math import isqrt

from tools.risk_research.minimum_count_budget import _validate_budget_floors
from tools.risk_research.penalized_pooling import _radical_order

_Interval = tuple[int, int]


@dataclass(frozen=True, slots=True)
class _Path:
    previous: _Path | None
    end: int
    term: Fraction
    exact: Fraction | None
    lower: int
    upper: int

    def terms(self, stop: _Path | None) -> list[Fraction]:
        result = []
        current: _Path | None = self
        while current is not stop:
            assert current is not None
            result.append(current.term)
            current = current.previous
        return result


def _extend(previous: _Path | None, end: int, term: Fraction, bits: int) -> _Path:
    numerator, denominator = isqrt(term.numerator), isqrt(term.denominator)
    exact = (
        Fraction(numerator, denominator)
        if numerator**2 == term.numerator and denominator**2 == term.denominator
        else None
    )
    scaled = term.numerator << (2 * bits)
    lower = isqrt(scaled // term.denominator)
    upper = lower + (lower**2 * term.denominator != scaled)
    if previous is not None:
        exact = exact + previous.exact if exact is not None and previous.exact is not None else None
        lower += previous.lower
        upper += previous.upper
    return _Path(previous, end, term, exact, lower, upper)


def _less(left: _Path, right: _Path, max_bits: int) -> bool:
    if left.previous is right.previous:
        return left.term < right.term
    if left.exact is not None and right.exact is not None:
        return left.exact < right.exact
    if left.upper < right.lower:
        return True
    if left.lower > right.upper:
        return False
    a: _Path | None = left
    b: _Path | None = right
    while a is not b:
        assert a is not None and b is not None
        a, b = a.previous, b.previous
    return _radical_order(left.terms(a), right.terms(b), max_bits) < 0


def _floor_segment_radicand(size: int, total: Fraction, floor: int, penalty: Fraction) -> Fraction:
    weighted = penalty * total
    if weighted >= size * floor**2:
        return 4 * size * weighted
    return (size * floor + weighted / floor) ** 2


def _next_layer(
    previous: list[_Path],
    first_end: int,
    last_end: int,
    floors: Sequence[int],
    prefix: Sequence[Fraction],
    penalty: Fraction,
    max_bits: int,
) -> list[_Path]:
    values: list[_Path | None] = [None] * (last_end - first_end + 1)
    bits = min(max_bits, 32)

    def fill(low: int, high: int, first: int, last: int) -> None:
        if low > high:
            return
        end = (low + high) // 2
        best: _Path | None = None
        split = -1
        for cut in range(first, min(last, end - 1) + 1):
            base = previous[cut - (first_end - 1)]
            weight = _floor_segment_radicand(end - cut, prefix[end] - prefix[cut], floors[end - 1], penalty)
            candidate = _extend(base, end, weight, bits)
            if best is None or _less(candidate, best, max_bits):
                best, split = candidate, cut
        assert best is not None
        values[end - first_end] = best
        fill(low, end - 1, first, split)
        fill(end + 1, high, split, last)

    fill(first_end, last_end, first_end - 1, last_end - 1)
    return [value for value in values if value is not None]


def minimum_penalized_floor_partition(
    coefficients: Sequence[Fraction],
    floors: Sequence[int],
    max_distinct_counts: int,
    penalty: Fraction,
    *,
    max_bits: int = 4096,
) -> tuple[_Interval, ...]:
    """Return half-open groups minimizing rows plus penalty times relaxed risk.

    Floors and coefficients must be nondecreasing in a common order.
    Radical comparisons may raise ArithmeticError at the precision cap.
    """
    _validate_budget_floors(floors, max_distinct_counts)
    size = len(floors)
    if len(coefficients) != size or any(not isinstance(cost, Fraction) or cost < 0 for cost in coefficients):
        raise ValueError("coefficients must supply one nonnegative fraction per floor")
    if any(a > b for a, b in pairwise(floors)) or any(a > b for a, b in pairwise(coefficients)):
        raise ValueError("floors and coefficients must have a common nondecreasing order")
    if not isinstance(penalty, Fraction) or penalty < 0:
        raise ValueError("penalty must be a nonnegative fraction")
    if type(max_bits) is not int or max_bits < 1:
        raise ValueError("max_bits must be a positive integer")
    limit = min(max_distinct_counts, size)
    if limit == size:
        return tuple((i, i + 1) for i in range(size))
    prefix = list(accumulate(coefficients, initial=Fraction(0)))
    width = size - limit + 1
    bits = min(max_bits, 32)
    values = [
        _extend(None, end, _floor_segment_radicand(end, prefix[end], floors[end - 1], penalty), bits)
        for end in range(1, width + 1)
    ]
    for group in range(2, limit + 1):
        values = _next_layer(values, group, width + group - 1, floors, prefix, penalty, max_bits)
    intervals = []
    path: _Path | None = values[-1]
    while path is not None:
        previous = path.previous
        intervals.append((0 if previous is None else previous.end, path.end))
        path = previous
    return tuple(reversed(intervals))
