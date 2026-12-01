"""Check the integer minimum-budget hull against exhaustive allocations."""

from itertools import product
from random import Random

import pytest

from tools.risk_research.minimum_count_budget import (
    exact_count_budget_threshold,
    exact_two_count_budget_threshold,
    guaranteed_count_budget,
    minimum_count_budget,
)


def test_minimum_count_budget_matches_exhaustive_search():
    generator = Random(628)
    for case in range(400):
        floors = tuple(generator.randrange(1, 8) for _ in range(generator.randrange(1, 7)))
        limit = generator.randrange(1, len(floors) + 1)
        choices = (range(floor, max(floors) + 1) for floor in floors)
        expected = min(sum(rows) for rows in product(*choices) if len(set(rows)) <= limit)
        offset = 10**20 if case % 3 == 0 else 0
        shifted = tuple(floor + offset for floor in floors)
        assert minimum_count_budget(shifted, limit) == expected + len(floors) * offset


def test_minimum_budget_groups_identical_minima():
    assert minimum_count_budget((1, 2), 1) == 4
    assert minimum_count_budget((3, 3, 3, 1, 1, 4), 2) == 18
    assert minimum_count_budget((3, 3, 3, 1, 1, 4), 3) == 15


def test_minimum_budget_rejects_invalid_floors_and_limits():
    with pytest.raises(ValueError, match="minima must be"):
        minimum_count_budget((0, 1), 2)
    with pytest.raises(ValueError, match="max_distinct_counts must"):
        minimum_count_budget((1, 2), 0)


def test_guaranteed_budget_matches_trying_each_reserved_face():
    generator = Random(2931)
    for case in range(480):
        size = generator.randrange(2, 13)
        limit = generator.randrange(2, size + 1)
        offset = 10**20 if case % 3 else 0
        floors = tuple(generator.randrange(1, 20) + offset for _ in range(size))
        expected = min(
            floor + minimum_count_budget(floors[:i] + floors[i + 1 :], limit - 1)
            for i, floor in enumerate(floors)
        )
        assert guaranteed_count_budget(floors, limit) == expected


def test_guaranteed_budget_handles_single_count_and_strict_gap():
    assert guaranteed_count_budget((3,), 1) == 3
    assert guaranteed_count_budget((1, 2), 1) is None
    assert guaranteed_count_budget((1, 1, 4, 4), 2) == 13
    assert minimum_count_budget((1, 1, 4, 4), 2) == 10


def test_exact_two_count_threshold_matches_enumerating_allocations():
    generator = Random(733)
    for case in range(400):
        size = generator.randrange(1, 7)
        floors = tuple(sorted(generator.randrange(1, 8) for _ in range(size)))
        upper = (size - 1) * max(floors) + min(floors)
        feasible = set(range(size * max(floors), upper + 1, size))
        for split, floor in enumerate(floors[:-1], start=1):
            for low in range(floor, upper + 1):
                for high in range(max(low + 1, floors[-1]), upper + 1):
                    total = split * low + (size - split) * high
                    if total > upper:
                        break
                    feasible.add(total)
        expected = 1 + max(total for total in range(upper + 1) if total not in feasible)
        offset = 10**28 if case % 3 == 0 else 0
        shifted = tuple(floor + offset for floor in reversed(floors))
        assert exact_two_count_budget_threshold(shifted) == expected + size * offset


def test_exact_two_count_threshold_can_improve_the_sufficient_bound():
    assert exact_two_count_budget_threshold((1, 1, 4, 4)) == 12
    assert exact_two_count_budget_threshold((2, 2, 2)) == 6
    assert exact_two_count_budget_threshold((5,)) == 5


def test_exact_count_budget_threshold_matches_exhaustive_allocations():
    def totals(floors, limit, upper, last=0, total=0, used=0):
        if not floors:
            yield total
            return
        for count in range(max(last, floors[0]), upper - total - sum(floors[1:]) + 1):
            next_used = used + (count != last)
            if next_used > limit:
                break
            yield from totals(floors[1:], limit, upper, count, total + count, next_used)

    generator = Random(6019)
    for case in range(160):
        size = generator.randrange(4, 7)
        floors = tuple(generator.randrange(1, 8) for _ in range(size))
        limit = generator.randrange(3, size + 1)
        upper = (size - 1) * max(floors) + min(floors)
        feasible = set(totals(tuple(sorted(floors)), limit, upper))
        expected = max(set(range(upper + 1)) - feasible) + 1
        offset = 10**30 if case % 3 == 0 else 0
        assert exact_count_budget_threshold(tuple(floor + offset for floor in floors), limit) == expected + size * offset


def test_exact_count_budget_threshold_handles_single_counts_and_distant_floors():
    assert exact_count_budget_threshold((6,), 1) == 6
    assert exact_count_budget_threshold((1, 5), 1) is None
    assert exact_count_budget_threshold((1, 1, 4, 4), 2) == 12
    large = 10**30
    assert exact_count_budget_threshold((1, 1, 4, 4, large, large), 3) == 2 * large + 12
