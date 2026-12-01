"""Compute the least finite budget compatible with a row-count limit."""

from collections import Counter, deque
from collections.abc import Sequence
from itertools import accumulate


_Line = tuple[int, int]


def _redundant(first: _Line, middle: _Line, last: _Line) -> bool:
    """Check whether adjacent intersections are in decreasing order."""
    first_slope, first_cost = first
    middle_slope, middle_cost = middle
    last_slope, last_cost = last
    return (middle_cost - first_cost) * (middle_slope - last_slope) >= (last_cost - middle_cost) * (first_slope - middle_slope)


def _value(line: _Line, count: int) -> int:
    slope, cost = line
    return slope * count + cost


def minimum_count_budget(minima: Sequence[int], max_distinct_counts: int) -> int:
    """Return the minimum total over allocations that meet the given floors and count limit."""
    if not minima or any(type(count) is not int or count < 1 for count in minima):
        raise ValueError("minima must be a nonempty sequence of positive integers")
    if type(max_distinct_counts) is not int or max_distinct_counts < 1:
        raise ValueError("max_distinct_counts must be a positive integer")
    groups = Counter(minima)
    size = len(groups)
    if max_distinct_counts >= size:
        return sum(minima)
    if max_distinct_counts == 1:
        return len(minima) * max(groups)
    floors = sorted(groups)
    sums = list(accumulate((groups[floor] for floor in floors), initial=0))
    previous: list[int | None] = [0] + [None] * size
    for _ in range(max_distinct_counts):
        row: list[int | None] = [None] * (size + 1)
        envelope: deque[_Line] = deque()
        for j, floor in enumerate(floors, start=1):
            cost = previous[j - 1]
            if cost is not None:
                line = (-sums[j - 1], cost)
                while len(envelope) > 1 and _redundant(envelope[-2], envelope[-1], line):
                    envelope.pop()
                envelope.append(line)
            while len(envelope) > 1 and _value(envelope[1], floor) <= _value(envelope[0], floor):
                envelope.popleft()
            if envelope:
                row[j] = sums[j] * floor + _value(envelope[0], floor)
        previous = row
    total = previous[-1]
    assert total is not None
    return total
