"""Verify arbitrary-floor finite allocations by exact exhaustive search."""

from collections import Counter
from collections.abc import Sequence
from fractions import Fraction
from itertools import combinations_with_replacement
from random import Random

import pytest

from tools.risk_research.arbitrary_finite_counts import minimum_arbitrary_count_allocation


def _risk(coefficients: Sequence[Fraction], counts: Sequence[int]) -> Fraction:
    return sum((c / n for c, n in zip(coefficients, counts, strict=True)), Fraction(0))


def test_arbitrary_floor_counts_match_exhaustive_rational_budgets():
    generator = Random(5481)
    for case in range(480):
        size = generator.randrange(2, 7)
        slack = generator.randrange(7)
        limit = generator.randrange(1, size + 1)
        floors = [generator.randrange(1, 8) + (10**20 if case % 3 == 0 and i % 2 else 0) for i in range(size)]
        coefficients = [Fraction(generator.randrange(0, 50), generator.randrange(1, 12)) for _ in floors]
        budget = sum(floors) + slack
        feasible = []
        for choices in combinations_with_replacement(range(size), slack):
            increments = Counter(choices)
            counts = [floor + increments[i] for i, floor in enumerate(floors)]
            if len(set(counts)) <= limit:
                feasible.append(_risk(coefficients, counts))
        actual = minimum_arbitrary_count_allocation(coefficients, floors, budget, limit)
        if not feasible:
            assert actual is None
        else:
            assert actual is not None and sum(actual) == budget and len(set(actual)) <= limit
            assert all(n >= p for n, p in zip(actual, floors, strict=True))
            assert _risk(coefficients, actual) == min(feasible)


def test_arbitrary_floor_solver_handles_the_noninterval_edge_and_infeasible_budget():
    coefficients = (Fraction(1, 250), Fraction(1751, 35000), Fraction(4152, 4375))
    assert minimum_arbitrary_count_allocation(coefficients, (4, 1, 1), 10, 2) == (4, 2, 4)
    assert minimum_arbitrary_count_allocation(coefficients, (4, 1, 1), 5, 2) is None
    assert minimum_arbitrary_count_allocation(coefficients, (4, 1, 1), 8, 1) is None
    with pytest.raises(ValueError, match="nonnegative Fractions"):
        minimum_arbitrary_count_allocation((Fraction(-1),), (1,), 1, 1)


def test_arbitrary_floor_solver_can_return_forced_counts_at_a_huge_budget():
    count = 10**30
    assert minimum_arbitrary_count_allocation((Fraction(1),), (1,), count, 3) == (count,)
    assert minimum_arbitrary_count_allocation((Fraction(1), Fraction(2)), (1, 2), 2 * count, 1) == (count, count)
    assert minimum_arbitrary_count_allocation((Fraction(1), Fraction(2)), (1, 2), 2 * count + 1, 1) is None
