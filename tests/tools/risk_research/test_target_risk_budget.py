"""Compare target budgets with sequential marginal allocation."""

from fractions import Fraction
from random import Random

from tools.risk_research.target_risk_budget import minimum_target_risk_budget


def _risk(coefficients, rows):
    return sum(cost / count for cost, count in zip(coefficients, rows, strict=True))


def test_minimum_target_budget_matches_row_by_row_allocation():
    generator = Random(860)
    for _ in range(350):
        size = generator.randrange(1, 8)
        costs = tuple(
            Fraction(generator.randrange(12), generator.randrange(1, 9))
            for _ in range(size)
        )
        floors = tuple(generator.randrange(1, 12) for _ in range(size))
        target = _risk(
            costs, tuple(floor + generator.randrange(18) for floor in floors)
        ) or Fraction(1)
        rows = list(floors)
        while _risk(costs, rows) > target:
            index = max(range(size), key=lambda i: costs[i] / (rows[i] * (rows[i] + 1)))
            rows[index] += 1
        assert minimum_target_risk_budget(costs, floors, target) == sum(rows)


def test_minimum_target_budget_handles_binding_floors_and_large_quotas():
    assert (
        minimum_target_risk_budget(
            (Fraction(1), Fraction(16)), (100, 1), Fraction(201, 100)
        )
        == 108
    )
    scale = 10**85
    costs = (Fraction(1), Fraction(4))
    assert (
        minimum_target_risk_budget(costs, (1, 1), Fraction(9, 3 * scale)) == 3 * scale
    )
    assert (
        minimum_target_risk_budget(costs, (1, 1), Fraction(9, 3 * scale + 1))
        == 3 * scale + 2
    )
    assert (
        minimum_target_risk_budget(
            (Fraction(0), *costs), (5, 1, 1), Fraction(9, 3 * scale)
        )
        == 3 * scale + 5
    )


def test_minimum_target_budget_can_search_without_radical_comparisons():
    assert (
        minimum_target_risk_budget(
            (Fraction(1), Fraction(2)), (1, 1), Fraction(1, 2), max_bits=1
        )
        == 12
    )


def test_minimum_target_budget_is_invariant_under_tiny_common_scaling():
    scale = Fraction(1, 2**10000)
    budget = 2**512
    assert minimum_target_risk_budget((scale,), (1,), scale / budget) == budget
    assert minimum_target_risk_budget((scale, 2 * scale), (1, 1), scale / 2) == 12


def test_precision_limited_inverse_keeps_a_certified_bracket(monkeypatch):
    from tools.risk_research import target_risk_budget as inverse

    allocations = inverse.minimum_marginal_allocation
    calls = []

    def counted(costs, floors, budget):
        calls.append(budget)
        return allocations(costs, floors, budget)

    monkeypatch.setattr(inverse, "minimum_marginal_allocation", counted)
    costs = (Fraction(1), Fraction(2), Fraction(3))
    target = Fraction(1, 2**90)
    budget = minimum_target_risk_budget(costs, (1, 1, 1), target, max_bits=80)
    assert _risk(costs, allocations(costs, (1, 1, 1), budget)) <= target
    assert _risk(costs, allocations(costs, (1, 1, 1), budget - 1)) > target
    assert 1 <= len(calls) < 20


def test_coarse_budget_enclosure_still_respects_the_floors():
    costs = tuple(map(Fraction, (1, 2, 8)))
    assert minimum_target_risk_budget(costs, (3, 4, 8), Fraction(44, 27), max_bits=1) == 17
