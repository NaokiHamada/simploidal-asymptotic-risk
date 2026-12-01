"""Compare the tie-count dynamic program with all finite allocations."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from random import Random

from tools.risk_research.finite_two_counts import minimum_two_count_allocation
from tools.risk_research.marginal_ties import minimum_distinct_marginal_optimum


def _objective(costs, counts):
    return sum(cost / count for cost, count in zip(costs, counts, strict=True)), len(set(counts))


def test_minimum_distinct_at_marginal_cutoff_matches_exhaustive_search():
    generator = Random(1339)
    for case in range(280):
        size = generator.randrange(1, 7)
        floors = tuple(generator.randrange(1, 9) for _ in range(size))
        if case % 2:
            costs = tuple(Fraction(floor * (floor + 1)) for floor in floors)
        else:
            costs = (Fraction(1), *(Fraction(generator.randrange(10)) for _ in range(size - 1)))
        slack = generator.randrange(8)
        best = None
        for selected in combinations_with_replacement(range(size), slack):
            additions = Counter(selected)
            counts = tuple(floor + additions[i] for i, floor in enumerate(floors))
            result = _objective(costs, counts)
            if best is None or result < best:
                best = result
        budget = sum(floors) + slack
        actual = minimum_distinct_marginal_optimum(costs, floors, budget)
        assert sum(actual) == budget
        assert all(count >= floor for count, floor in zip(actual, floors, strict=True))
        assert _objective(costs, actual) == best


def test_selecting_other_tied_faces_can_reduce_distinct_counts():
    floors = (4, 1, 2)
    costs = tuple(map(Fraction, (20, 2, 6)))
    assert minimum_distinct_marginal_optimum(costs, floors, 8) == (4, 2, 2)
    scale = 10**60
    floors = (scale + 4, scale + 1, scale + 2)
    costs = tuple(Fraction(floor * (floor + 1)) for floor in floors)
    assert minimum_distinct_marginal_optimum(costs, floors, sum(floors) + 1) == (scale + 4, scale + 2, scale + 2)


def test_marginal_gap_bound_can_be_attained():
    costs = tuple(map(Fraction, (1, 3, 6)))
    assert minimum_distinct_marginal_optimum(costs, (1, 1, 1), 6) == (1, 2, 3)
    constrained = minimum_two_count_allocation(costs, (1, 1, 1), 6)
    assert constrained == (2, 2, 2)
    assert _objective(costs, constrained)[0] - _objective(costs, (1, 2, 3))[0] == Fraction(1, 2)


def test_no_tie_table_is_needed_when_all_cutoff_gains_are_forced(monkeypatch):
    floors = tuple(range(1, 257))
    costs = tuple(Fraction(floor * (floor + 1)) for floor in floors)

    def unused(*_):
        raise AssertionError("all tied gains are forced")

    monkeypatch.setattr("tools.risk_research.marginal_ties._tie_class_choices", unused)
    assert minimum_distinct_marginal_optimum(costs, floors, sum(floors) + len(floors)) == tuple(
        floor + 1 for floor in floors
    )
