"""Compute the least finite budget compatible with a row-count limit."""

from bisect import bisect_right
from collections import Counter, deque
from collections.abc import Iterator, Sequence
from itertools import accumulate
from math import gcd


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


class _LowerEnvelope:
    """Minimum of lines with decreasing slopes at nondecreasing queries."""

    def __init__(self) -> None:
        self.lines: deque[_Line] = deque()

    def add(self, slope: int, cost: int) -> None:
        line = (slope, cost)
        while len(self.lines) > 1 and _redundant(self.lines[-2], self.lines[-1], line):
            self.lines.pop()
        self.lines.append(line)

    def minimum(self, count: int) -> int | None:
        while len(self.lines) > 1 and _value(self.lines[1], count) <= _value(self.lines[0], count):
            self.lines.popleft()
        return _value(self.lines[0], count) if self.lines else None


def _validate_budget_floors(minima: Sequence[int], max_distinct_counts: int) -> None:
    if not minima or any(type(count) is not int or count < 1 for count in minima):
        raise ValueError("minima must be a nonempty sequence of positive integers")
    if type(max_distinct_counts) is not int or max_distinct_counts < 1:
        raise ValueError("max_distinct_counts must be a positive integer")


def minimum_count_budget(minima: Sequence[int], max_distinct_counts: int) -> int:
    """Return the minimum total over allocations that meet the given floors and count limit."""
    _validate_budget_floors(minima, max_distinct_counts)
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
        envelope = _LowerEnvelope()
        for j, floor in enumerate(floors, start=1):
            cost = previous[j - 1]
            if cost is not None:
                envelope.add(-sums[j - 1], cost)
            best = envelope.minimum(floor)
            if best is not None:
                row[j] = sums[j] * floor + best
        previous = row
    total = previous[-1]
    assert total is not None
    return total


def guaranteed_count_budget(minima: Sequence[int], max_distinct_counts: int) -> int | None:
    """Find the least budget from which one designated face can take any extra rows.

    Other faces may use at most one fewer count than the given limit. Return
    None when a single allowed count must serve multiple faces, since then
    feasible budgets are separated by gaps.
    """
    _validate_budget_floors(minima, max_distinct_counts)
    groups = Counter(minima)
    size = len(groups)
    if len(minima) == 1 or max_distinct_counts > size:
        return sum(minima)
    if max_distinct_counts == 1:
        return None
    floors = sorted(groups)
    multiplicities = [groups[floor] for floor in floors]
    sums = list(accumulate(multiplicities, initial=0))
    ordinary_before: list[int | None] = [0] + [None] * size
    reserved_before: list[int | None] = [None] * (size + 1)
    if multiplicities[0] == 1:
        reserved_before[1] = floors[0]
    for _ in range(max_distinct_counts - 1):
        ordinary: list[int | None] = [None] * (size + 1)
        reserved: list[int | None] = [None] * (size + 1)
        ordinary_starts = _LowerEnvelope()
        reserved_starts = _LowerEnvelope()
        reserved_inside = _LowerEnvelope()
        for t, floor in enumerate(floors, start=1):
            prefix_size = sums[t]
            if (cost := ordinary_before[t - 1]) is not None:
                ordinary_starts.add(-sums[t - 1], cost)
            if (cost := reserved_before[t - 1]) is not None:
                reserved_starts.add(-sums[t - 1], cost)
            if t >= 2 and (cost := ordinary_before[t - 2]) is not None:
                reserved_inside.add(-sums[t - 2], cost + floors[t - 2])

            if (cost := ordinary_starts.minimum(floor)) is not None:
                ordinary[t] = prefix_size * floor + cost
            choices = []
            multiplicity = multiplicities[t - 1]
            last_prefix = ordinary if multiplicity == 1 else ordinary_before
            if (cost := last_prefix[t - 1]) is not None:
                choices.append(cost + multiplicity * floor)
            if (cost := reserved_starts.minimum(floor)) is not None:
                choices.append(prefix_size * floor + cost)
            if (cost := reserved_inside.minimum(floor)) is not None:
                choices.append((prefix_size - 1) * floor + cost)
            reserved[t] = min(choices, default=None)
        ordinary_before, reserved_before = ordinary, reserved
    result = reserved_before[-1]
    assert result is not None
    return result


def exact_two_count_budget_threshold(minima: Sequence[int]) -> int:
    """Return the first total from which every budget allows at most two counts."""
    _validate_budget_floors(minima, 2)
    floors = sorted(minima)
    size = len(floors)
    maximum = floors[-1]
    if floors[0] == maximum:
        return size * maximum

    residue_minima: list[int | None] = [size * maximum] + [None] * (size - 1)
    for small_faces, lower_floor in enumerate(floors[:-1], start=1):
        large_faces = size - small_faces
        period = size // gcd(size, large_faces)
        kink = maximum - lower_floor
        for first_gap in range(1, period + 1):
            residue = (large_faces * first_gap) % size
            gap = first_gap + max(0, (kink - first_gap) // period) * period
            lower = max(lower_floor, maximum - gap)
            cost = size * lower + large_faces * gap
            if gap < kink:
                cost = min(cost, size * lower_floor + large_faces * (gap + period))
            previous = residue_minima[residue]
            if previous is None or cost < previous:
                residue_minima[residue] = cost

    # A single high-count face yields every residue, even for large floor gaps.
    return max(cost for cost in residue_minima if cost is not None) - size + 1


def _candidate_counts(floors: list[int], width: int, ceiling: int) -> Iterator[int]:
    """Generate the union of equal-width integer intervals in increasing order."""
    stop = 0
    for floor in floors:
        start = max(floor, stop)
        stop = min(floor + width, ceiling + 1)
        yield from range(start, stop)


def _include_count(allocations: list[list[list[int | None]]], count: int, eligible: int) -> None:
    """Append this level on an eligible final interval of each floor prefix."""
    size = len(allocations[0]) - 1
    for groups in range(min(eligible, len(allocations) - 1), 0, -1):
        shifted_best: list[int | None] = [None] * size
        previous, row = allocations[groups - 1], allocations[groups]
        for end in range(groups, eligible + 1):
            start_charge = (end - 1) * count
            for residue, cost in enumerate(previous[end - 1]):
                if cost is None:
                    continue
                shifted_residue = (residue - start_charge) % size
                shifted_cost = cost - start_charge
                incumbent = shifted_best[shifted_residue]
                if incumbent is None or shifted_cost < incumbent:
                    shifted_best[shifted_residue] = shifted_cost

            end_charge = end * count
            for shifted_residue, minimum in enumerate(shifted_best):
                if minimum is None:
                    continue
                residue = (shifted_residue + end_charge) % size
                cost = minimum + end_charge
                incumbent = row[end][residue]
                if incumbent is None or cost < incumbent:
                    row[end][residue] = cost


def exact_count_budget_threshold(minima: Sequence[int], max_distinct_counts: int) -> int | None:
    """Return the first budget from which every total permits the count limit."""
    _validate_budget_floors(minima, max_distinct_counts)
    size = len(minima)
    floor_classes = sorted(set(minima))
    if max_distinct_counts >= size or max_distinct_counts > len(floor_classes):
        return sum(minima)
    if max_distinct_counts == 1:
        return None
    if max_distinct_counts == 2:
        return exact_two_count_budget_threshold(minima)

    floors = sorted(minima)
    limit = max_distinct_counts
    sufficient = guaranteed_count_budget(minima, limit)
    assert sufficient is not None
    if sufficient == minimum_count_budget(minima, limit):
        return sufficient
    ceiling = sufficient + size - 1 - (sum(floors) - floors[-1])
    allocations: list[list[list[int | None]]] = [
        [[None] * size for _ in range(size + 1)]
        for _ in range(limit + 1)
    ]
    allocations[0][0][0] = 0
    for count in _candidate_counts(floor_classes, limit * size, ceiling):
        _include_count(allocations, count, bisect_right(floors, count))

    residue_minima = (
        min(cost for layer in allocations if (cost := layer[size][residue]) is not None)
        for residue in range(size)
    )
    return max(residue_minima) - size + 1
