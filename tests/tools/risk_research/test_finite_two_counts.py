"""Cross-check the two-count sweep against exhaustive finite allocations."""

from collections.abc import Iterator
from fractions import Fraction
from random import Random

import pytest

from tools.risk_research.finite_two_counts import minimum_two_count_allocation


def _allocations(minima: tuple[int, ...], total: int) -> Iterator[tuple[int, ...]]:
    if len(minima) == 1:
        if total >= minima[0]:
            yield (total,)
        return
    for first in range(minima[0], total - sum(minima[1:]) + 1):
        for tail in _allocations(minima[1:], total - first):
            yield (first, *tail)


def test_two_counts_match_exhaustive_rational_allocations():
    generator = Random(2601)
    for _ in range(400):
        size = generator.randrange(2, 7)
        minima = tuple(generator.randrange(1, 6) for _ in range(size))
        coefficients = tuple(Fraction(generator.randrange(0, 50), generator.randrange(1, 16)) for _ in minima)
        budget = sum(minima) + generator.randrange(-1, 11)

        def objective(counts: tuple[int, ...]) -> Fraction:
            return sum((coefficient / n for coefficient, n in zip(coefficients, counts, strict=True)), Fraction(0))

        expected = min((objective(counts) for counts in _allocations(minima, budget) if len(set(counts)) <= 2), default=None)
        actual = minimum_two_count_allocation(coefficients, minima, budget)
        if actual is None:
            assert expected is None
        else:
            assert sum(actual) == budget and len(set(actual)) <= 2
            assert all(n >= minimum for n, minimum in zip(actual, minima, strict=True))
            assert objective(actual) == expected


def test_two_counts_find_the_noninterval_bezier_example():
    coefficients = (Fraction(1, 250), Fraction(1751, 35000), Fraction(4152, 4375))
    assert minimum_two_count_allocation(coefficients, (4, 1, 1), 10) == (4, 2, 4)


def test_optimal_smaller_count_can_exceed_every_floor():
    assert minimum_two_count_allocation((Fraction(1), Fraction(4)), (1, 2), 9) == (3, 6)


def test_single_face_zero_risk_and_infeasible_budgets():
    assert minimum_two_count_allocation((Fraction(0),), (2,), 12) == (12,)
    assert minimum_two_count_allocation((Fraction(1),) * 3, (1, 2, 3), 6) is None
    assert minimum_two_count_allocation((Fraction(0),) * 4, (1,) * 4, 8) == (2, 2, 2, 2)


@pytest.mark.parametrize(
    ("coefficients", "minima", "budget"),
    [((), (), 0), ((Fraction(1),), (1, 2), 3), ((Fraction(-1),), (1,), 1), ((Fraction(0),), (True,), 1), ((Fraction(0),), (1,), True)],
)
def test_invalid_two_count_inputs(coefficients, minima, budget):
    with pytest.raises(ValueError):
        minimum_two_count_allocation(coefficients, minima, budget)
