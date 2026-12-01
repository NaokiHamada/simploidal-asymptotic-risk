"""Verify the ordered-floor dynamic program against exhaustive allocations."""

from collections import Counter
from collections.abc import Sequence
from fractions import Fraction
from itertools import combinations_with_replacement
from random import Random

import pytest

from tools.risk_research.ordered_finite_counts import minimum_ordered_count_allocation


def _risk(coefficients: Sequence[Fraction], counts: Sequence[int]) -> Fraction:
    return sum((c / n for c, n in zip(coefficients, counts, strict=True)), Fraction(0))


def test_ordered_count_solver_matches_exhaustive_rational_budgets():
    generator = Random(1892)
    for case in range(360):
        size = generator.randrange(2, 7)
        slack = generator.randrange(8)
        limit = generator.randrange(1, size + 1)
        offset = 10**20 if case % 3 == 0 else 0
        floors = sorted(offset + generator.randrange(1, 8) for _ in range(size))
        coefficients = sorted(Fraction(generator.randrange(0, 50), generator.randrange(1, 12)) for _ in floors)
        budget = sum(floors) + slack
        feasible = []
        for choices in combinations_with_replacement(range(size), slack):
            increments = Counter(choices)
            counts = [floor + increments[i] for i, floor in enumerate(floors)]
            if len(set(counts)) <= limit:
                feasible.append(_risk(coefficients, counts))
        actual = minimum_ordered_count_allocation(coefficients, floors, budget, limit)
        if not feasible:
            assert actual is None
        else:
            assert actual is not None and sum(actual) == budget and len(set(actual)) <= limit
            assert all(n >= p for n, p in zip(actual, floors, strict=True))
            assert _risk(coefficients, actual) == min(feasible)


def test_ordered_counts_check_floor_and_budget_boundaries():
    c = (Fraction(0), Fraction(1), Fraction(2))
    assert minimum_ordered_count_allocation(c, (1, 2, 3), 5, 3) is None
    assert minimum_ordered_count_allocation(c, (1, 2, 3), 6, 2) is None
    assert minimum_ordered_count_allocation(c, (1, 2, 3), 6, 3) == (1, 2, 3)
    with pytest.raises(ValueError, match="ordered together"):
        minimum_ordered_count_allocation(c, (2, 1, 3), 8, 2)
