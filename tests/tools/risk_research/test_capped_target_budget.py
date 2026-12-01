"""Check a target requiring the next feasible parity budget."""

from fractions import Fraction
from random import Random

from tools.risk_research.capped_target_budget import minimum_two_count_risk_budget
from tools.risk_research.finite_two_counts import minimum_two_count_allocation


def test_odd_budget_and_first_even_candidate_miss_the_target():
    costs = tuple(map(Fraction, (1, 1, 100, 100)))
    for scale in (1000, 10**30):
        first = 22 * scale + 2
        target = Fraction(484, first)
        for offset in (0, 1, 2):
            counts = minimum_two_count_allocation(costs, (1, 1, 1, 1), first + offset)
            assert counts is not None
            risk = sum(cost / count for cost, count in zip(costs, counts, strict=True))
            assert (risk <= target) == (offset == 2)
        assert minimum_two_count_risk_budget(costs, (1, 1, 1, 1), target) == first + 2


def test_capped_inverse_matches_searching_every_small_budget():
    generator = Random(948)
    for _ in range(180):
        size = generator.randrange(1, 7)
        floors = tuple(generator.randrange(1, 6) for _ in range(size))
        costs = tuple(Fraction(generator.randrange(12), generator.randrange(1, 8)) for _ in floors)
        uniform = max(floors) + generator.randrange(8)
        upper = size * uniform
        target = sum(cost / uniform for cost in costs) or Fraction(1)
        for budget in range(sum(floors), upper + 1):
            counts = minimum_two_count_allocation(costs, floors, budget)
            if counts is not None and sum(cost / count for cost, count in zip(costs, counts, strict=True)) <= target:
                break
        assert minimum_two_count_risk_budget(costs, floors, target) == budget
