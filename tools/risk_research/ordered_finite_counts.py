"""Exact finite allocation when risk coefficients and floors are ordered together."""

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from itertools import accumulate, pairwise


@dataclass(frozen=True, slots=True)
class _Interval:
    start: int
    stop: int
    count: int
    previous: "_Interval | None"


_Layer = list[dict[tuple[int, int], tuple[Fraction, _Interval | None]]]


def _next_group_layer(
    previous: _Layer, levels: Sequence[int], floors: Sequence[int], floor_sums: Sequence[int], risk_sums: Sequence[Fraction], slack: int
) -> _Layer:
    """Sweep floor-relative budgets for one more distinct count."""
    layer: _Layer = [{}]
    for r, count in enumerate(levels):
        costs = layer[-1].copy()
        starts: dict[int, tuple[Fraction, int, _Interval | None]] = {}
        for start, floor in enumerate(floors):
            if floor > count:
                break
            stop = start + 1
            prefix_shift = floor_sums[start] - start * count
            end_shift = floor_sums[stop] - stop * count
            prefix_risk = risk_sums[start] / count
            end_risk = risk_sums[stop] / count
            for used in range(slack + 1):
                prefix = previous[r].get((start, used))
                if prefix is None:
                    continue
                key = used + prefix_shift
                value = prefix[0] - prefix_risk
                known = starts.get(key)
                if known is None or value < known[0]:
                    starts[key] = value, start, prefix[1]
            for used in range(slack + 1):
                key = used + end_shift
                candidate = starts.get(key)
                if candidate is None:
                    continue
                adjusted, first, path = candidate
                value = adjusted + end_risk
                best = costs.get((stop, used))
                if best is None or value < best[0]:
                    costs[(stop, used)] = value, _Interval(first, stop, count, path)
        layer.append(costs)
    return layer


def minimum_ordered_count_allocation(
    coefficients: Sequence[Fraction], minima: Sequence[int], budget: int, max_distinct_counts: int
) -> tuple[int, ...] | None:
    """Return an exact integer optimum for nondecreasing coefficients and floors.

    Coefficients are nonnegative Fractions and the minima are positive integers.
    Return None if the budget and the permitted count limit are incompatible.
    """
    size = len(minima)
    if not size or len(coefficients) != size:
        raise ValueError("coefficients and minima must have matching nonzero lengths")
    if any(not isinstance(c, Fraction) or c < 0 for c in coefficients):
        raise ValueError("coefficients must be nonnegative Fractions")
    if any(type(p) is not int or p < 1 for p in minima):
        raise ValueError("minima must be positive integers")
    if any(a > b for a, b in pairwise(minima)) or any(a > b for a, b in pairwise(coefficients)):
        raise ValueError("coefficients and minima must be ordered together")
    if type(budget) is not int or budget < 0 or type(max_distinct_counts) is not int or max_distinct_counts < 1:
        raise ValueError("budget must be nonnegative and max_distinct_counts must be positive")
    floor_sums = list(accumulate(minima, initial=0))
    slack = budget - floor_sums[-1]
    if slack < 0:
        return None
    if not slack:
        return tuple(minima) if len(set(minima)) <= max_distinct_counts else None
    risk_sums = list(accumulate(coefficients, initial=Fraction(0)))
    levels = sorted({count for floor in minima for count in range(floor, floor + slack + 1)})
    layer: _Layer = [{(0, 0): (Fraction(0), None)}] * (len(levels) + 1)
    best: tuple[Fraction, _Interval | None] | None = None
    for _ in range(min(max_distinct_counts, size, len(levels))):
        layer = _next_group_layer(layer, levels, minima, floor_sums, risk_sums, slack)
        candidate = layer[-1].get((size, slack))
        if candidate is not None and (best is None or candidate[0] < best[0]):
            best = candidate
    if best is None:
        return None
    path = best[1]
    counts = [0] * size
    while path is not None:
        counts[path.start : path.stop] = [path.count] * (path.stop - path.start)
        path = path.previous
    return tuple(counts)
