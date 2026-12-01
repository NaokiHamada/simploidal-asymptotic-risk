"""Certify a finite search window for any count-limited target risk."""

from collections import Counter
from collections.abc import Iterator, Sequence
from fractions import Fraction
from itertools import combinations, pairwise
from math import ceil

from tools.risk_research.capped_target_budget import _first_sufficient_index
from tools.risk_research.minimum_count_budget import _validate_budget_floors
from tools.risk_research.penalized_pooling import _radical_order
from tools.risk_research.target_risk_budget import _active_budget_bounds


def _partitions(size: int, limit: int, aligned: bool) -> Iterator[tuple[tuple[int, ...], ...]]:
    if limit == 1:
        yield (tuple(range(size)),)
        return
    if limit == size:
        yield tuple((i,) for i in range(size))
        return
    if aligned:
        for groups in range(1, limit + 1):
            for cuts in combinations(range(1, size), groups - 1):
                yield tuple(tuple(range(left, right)) for left, right in pairwise((0, *cuts, size)))
        return

    # Restricted growth strings encode partitions in first-appearance order.
    labels = [0] * size
    prefix_max = [0] * size
    while True:
        blocks: list[list[int]] = [[] for _ in range(prefix_max[-1] + 1)]
        for face, label in enumerate(labels):
            blocks[label].append(face)
        yield tuple(tuple(block) for block in blocks)

        for position in range(size - 1, 0, -1):
            if labels[position] < min(prefix_max[position - 1] + 1, limit - 1):
                labels[position] += 1
                maximum = max(prefix_max[position - 1], labels[position])
                prefix_max[position:] = [maximum] * (size - position)
                labels[position + 1 :] = [0] * (size - position - 1)
                break
        else:
            return


def _active_budget_ceiling(terms: tuple[Fraction, ...], target: Fraction, max_bits: int) -> int:
    lower, upper = _active_budget_bounds(terms, target, max_bits)

    def sufficient(rows: int) -> bool:
        return _radical_order(terms, (rows * target,), max_bits) <= 0

    return _first_sufficient_index(lower, upper, sufficient)


def _partition_window(groups: Sequence[tuple[int, Fraction, int]], target: Fraction, max_bits: int) -> tuple[int, int]:
    inactive_rows = sum(size * floor for size, _, floor in groups)
    remaining_target = target - sum(cost / floor for _, cost, floor in groups)
    if remaining_target >= 0:
        return inactive_rows, inactive_rows
    scale = max(cost for _, cost, _ in groups)
    remaining_target /= scale
    ordered = sorted(
        ((size, cost / scale, floor) for size, cost, floor in groups if cost), key=lambda g: g[0] * g[2] ** 2 / g[1]
    )
    active_faces = 0
    radicands: Counter[Fraction] = Counter()
    for size, cost, floor in ordered:
        if remaining_target > 0:
            terms = tuple(value * count**2 for value, count in radicands.items())
            if _radical_order(terms, (remaining_target**2 * size * floor**2 / cost,), max_bits) <= 0:
                break
        active_faces += size
        inactive_rows -= size * floor
        remaining_target += cost / floor
        radicands[size * cost] += 1
    terms = tuple(value * count**2 for value, count in radicands.items())
    lower = inactive_rows + _active_budget_ceiling(terms, remaining_target, max_bits)
    return lower, lower + active_faces - 1


def capped_target_budget_window(
    coefficients: Sequence[Fraction],
    floors: Sequence[int],
    target: Fraction,
    max_distinct_counts: int,
    *,
    max_bits: int = 4096,
) -> tuple[int, int]:
    """Return inclusive bounds containing the least count-limited target budget.

    Raise ArithmeticError if a comparison cannot be certified at max_bits.
    """
    _validate_budget_floors(floors, max_distinct_counts)
    if len(coefficients) != len(floors) or any(not isinstance(cost, Fraction) or cost < 0 for cost in coefficients):
        raise ValueError("coefficients must supply one nonnegative fraction per floor")
    if not isinstance(target, Fraction) or target <= 0:
        raise ValueError("target must be a positive fraction")
    if type(max_bits) is not int or max_bits < 1:
        raise ValueError("max_bits must be a positive integer")

    ordered = sorted(zip(floors, coefficients, strict=True))
    minima, costs = zip(*ordered, strict=True)
    aligned = all(left <= right for left, right in pairwise(costs))
    size, reserved = len(floors), sum(floors)
    if (
        len(set(floors)) <= max_distinct_counts
        and sum(cost / floor for cost, floor in zip(costs, minima, strict=True)) <= target
    ):
        return reserved, reserved
    lower = upper = size * max(max(floors), ceil(sum(costs, Fraction(0)) / target))
    for partition in _partitions(size, min(max_distinct_counts, size), aligned):
        groups = [
            (len(block), sum((costs[i] for i in block), Fraction(0)), max(minima[i] for i in block)) for block in partition
        ]
        start, stop = _partition_window(groups, target, max_bits)
        lower, upper = min(lower, start), min(upper, stop)
        if upper == reserved:
            return upper, upper
    return lower, upper
