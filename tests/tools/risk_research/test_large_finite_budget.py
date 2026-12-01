"""Compare bounded-window allocation with direct searches at finite budgets."""

from fractions import Fraction
from random import Random

import pytest

from tools.risk_research.finite_two_counts import minimum_two_count_allocation
from tools.risk_research.finite_marginals import minimum_marginal_allocation
from tools.risk_research.large_finite_budget import minimum_large_budget_count_allocation, minimum_nonnegative_large_budget_allocation


def _risk(costs, counts):
    return sum(cost / count for cost, count in zip(costs, counts, strict=True))


def test_large_budget_windows_match_the_specialized_two_count_solver():
    generator = Random(408)
    for _ in range(24):
        size = generator.randrange(2, 7)
        coefficients = tuple(Fraction(generator.randrange(1, 10)) for _ in range(size))
        floors = tuple(generator.randrange(1, 7) for _ in range(size))
        budget = 4000 + generator.randrange(30)
        actual = minimum_large_budget_count_allocation(coefficients, floors, 2, budget)
        expected = minimum_two_count_allocation(coefficients, floors, budget)
        assert actual is not None and expected is not None
        assert sum(actual) == budget and len(set(actual)) <= 2
        assert all(count >= floor for count, floor in zip(actual, floors, strict=True))
        assert _risk(coefficients, actual) == _risk(coefficients, expected)


def test_large_budget_windows_match_exhaustive_search_with_three_counts():
    for coefficients, budget in (((1, 2, 1, 3), 51), ((3, 2, 2, 1), 58), ((2, 3, 1, 4), 71)):
        costs = tuple(map(Fraction, coefficients))
        floors = (2, 1, 2, 1)
        expected = min(
            _risk(costs, counts)
            for a in range(2, budget - 3)
            for b in range(1, budget - a - 2)
            for c in range(2, budget - a - b)
            if len(set(counts := (a, b, c, budget - a - b - c))) <= 3
        )
        actual = minimum_large_budget_count_allocation(costs, floors, 3, budget)
        assert actual is not None
        assert sum(actual) == budget and len(set(actual)) <= 3
        assert all(count >= floor for count, floor in zip(actual, floors, strict=True))
        assert _risk(costs, actual) == expected


def test_large_budget_windows_handle_exact_shares_and_nontrivial_rounding():
    costs = tuple(map(Fraction, (1, 1, 4, 9)))
    scale = 10**40
    floors = (2, 1, 3, 1)
    assert minimum_large_budget_count_allocation(costs, floors, 3, 7 * scale) == (scale, scale, 2 * scale, 3 * scale)
    rounded = minimum_large_budget_count_allocation(costs, floors, 3, 7 * scale + 2)
    assert rounded == (scale, scale, 2 * scale + 1, 3 * scale + 1)


def test_large_budget_windows_refine_radical_comparisons_for_huge_budgets():
    costs = tuple(map(Fraction, (1, 2, 3)))
    floors = (1, 1, 1)
    budget = 10**650 + 1
    actual = minimum_large_budget_count_allocation(costs, floors, 3, budget)
    expected = minimum_marginal_allocation(costs, floors, budget)
    assert actual is not None
    assert sum(actual) == budget
    assert _risk(costs, actual) == _risk(costs, expected)


def test_large_budget_windows_validate_budget_regimes():
    costs = tuple(map(Fraction, (1, 1, 4, 9)))
    assert minimum_large_budget_count_allocation(costs, (1, 1, 1, 1), 1, 20) == (5, 5, 5, 5)
    assert minimum_large_budget_count_allocation(costs, (1, 1, 1, 1), 1, 21) is None
    with pytest.raises(ValueError, match="for the large-budget search"):
        minimum_large_budget_count_allocation(costs, (1, 1, 1, 1), 3, 30)


def test_nonnegative_windows_match_two_count_search():
    generator = Random(586)
    for _ in range(30):
        size = generator.randrange(2, 7)
        coefficients = tuple(map(Fraction, (0, 1, *(generator.randrange(0, 9) for _ in range(size - 2)))))
        floors = tuple(generator.randrange(1, 8) for _ in coefficients)
        budget = 10**20 + generator.randrange(200)
        actual = minimum_nonnegative_large_budget_allocation(coefficients, floors, 2, budget)
        expected = minimum_two_count_allocation(coefficients, floors, budget)
        assert actual is not None and expected is not None
        assert sum(actual) == budget and len(set(actual)) <= 2
        assert all(count >= floor for count, floor in zip(actual, floors, strict=True))
        assert _risk(coefficients, actual) == _risk(coefficients, expected)


def test_nonnegative_windows_use_the_least_zero_budget_with_three_counts():
    scale = 10**50
    costs = tuple(map(Fraction, (0, 1, 4, 1)))
    solution = minimum_nonnegative_large_budget_allocation(costs, (3, 2, 2, 1), 3, 4 * scale + 3)
    assert solution == (3, scale, 2 * scale, scale)
    assert minimum_nonnegative_large_budget_allocation((Fraction(0),) * 3, (1, 2, 3), 2, 13) == (5, 4, 4)
