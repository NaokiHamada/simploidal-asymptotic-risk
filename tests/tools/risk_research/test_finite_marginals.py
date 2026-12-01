"""Check batched marginal allocation against direct greedy selection."""

from fractions import Fraction
from random import Random

from tools.risk_research.finite_marginals import minimum_marginal_allocation


def test_marginal_cutoff_agrees_with_direct_tie_ordered_greedy():
    generator = Random(801)
    for case in range(400):
        size = generator.randrange(1, 8)
        costs = tuple(Fraction(generator.randrange(8), generator.randrange(1, 8)) for _ in range(size))
        floors = tuple(generator.randrange(1, 8) + (10**18 if case % 14 == 0 else 0) for _ in range(size))
        slack = generator.randrange(120)
        expected = list(floors)
        for _ in range(slack):
            i = min(range(size), key=lambda i: (-costs[i] / (expected[i] * (expected[i] + 1)), i))
            expected[i] += 1
        assert minimum_marginal_allocation(costs, floors, sum(floors) + slack) == tuple(expected)


def test_marginal_cutoff_handles_large_budgets_and_wide_coefficient_ratios():
    costs = (Fraction(1, 10**600), Fraction(1), Fraction(4), Fraction(4), Fraction(0))
    floors = (7, 2, 11, 13, 5)
    budget = 10**90 + 831
    result = minimum_marginal_allocation(costs, floors, budget)
    assert sum(result) == budget and all(count >= floor for count, floor in zip(result, floors, strict=True))
    assert result[0] == floors[0] and result[-1] == floors[-1]
    last = max((-cost / (count * (count - 1)), i)
               for i, (cost, count, floor) in enumerate(zip(costs, result, floors, strict=True)) if count > floor)
    next_gain = min((-cost / (count * (count + 1)), i)
                    for i, (cost, count) in enumerate(zip(costs, result, strict=True)))
    assert last <= next_gain
