"""Partition aligned faces under a fixed row-budget and risk penalty."""

from collections.abc import Sequence
from fractions import Fraction
from itertools import accumulate, pairwise

from tools.risk_research.minimum_count_budget import _validate_budget_floors
from tools.risk_research.penalized_pooling import _radical_order

_Interval = tuple[int, int]
_Radicals = tuple[Fraction, ...]


def _floor_segment_radicand(size: int, total: Fraction, floor: int, penalty: Fraction) -> Fraction:
    weighted = penalty * total
    if weighted >= size * floor**2:
        return 4 * size * weighted
    return (size * floor + weighted / floor) ** 2


def _next_layer(
    previous: list[_Radicals | None],
    first_end: int,
    last_end: int,
    floors: Sequence[int],
    prefix: Sequence[Fraction],
    penalty: Fraction,
    max_bits: int,
) -> tuple[list[_Radicals | None], list[int]]:
    size = len(floors)
    values: list[_Radicals | None] = [None] * (size + 1)
    parents = [-1] * (size + 1)

    def fill(low: int, high: int, first: int, last: int) -> None:
        if low > high:
            return
        end = (low + high) // 2
        best: _Radicals | None = None
        split = -1
        for cut in range(first, min(last, end - 1) + 1):
            base = previous[cut]
            assert base is not None
            weight = _floor_segment_radicand(end - cut, prefix[end] - prefix[cut], floors[end - 1], penalty)
            candidate = (*base, weight)
            if best is None or _radical_order(candidate, best, max_bits) < 0:
                best, split = candidate, cut
        assert best is not None
        values[end], parents[end] = best, split
        fill(low, end - 1, first, split)
        fill(end + 1, high, split, last)

    fill(first_end, last_end, first_end - 1, last_end - 1)
    return values, parents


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
    values: list[_Radicals | None] = [None] * (size + 1)
    for end in range(1, width + 1):
        values[end] = (_floor_segment_radicand(end, prefix[end], floors[end - 1], penalty),)
    parents = [[0] * (size + 1)]
    for group in range(2, limit + 1):
        values, row = _next_layer(values, group, width + group - 1, floors, prefix, penalty, max_bits)
        parents.append(row)
    intervals = []
    end = size
    for row in reversed(parents):
        left = row[end]
        intervals.append((left, end))
        end = left
    return tuple(reversed(intervals))
