"""Check the integer minimum-budget hull against exhaustive allocations."""

from itertools import product
from random import Random

import pytest

from tools.risk_research.minimum_count_budget import minimum_count_budget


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
