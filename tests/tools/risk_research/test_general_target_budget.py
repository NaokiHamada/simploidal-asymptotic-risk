"""Small exhaustive checks of grouped continuous inverse-budget bounds."""

from fractions import Fraction
from itertools import product
from random import Random

from tools.risk_research.general_target_budget import capped_target_budget_window


def test_grouped_window_contains_the_optimal_budget_for_ordered_and_unordered_floors():
    rng = Random(725)
    for order in (False, True):
        for _ in range(80):
            size = rng.randrange(2, 6)
            floors = [rng.randrange(1, 4) for _ in range(size)]
            costs = [Fraction(rng.randrange(5), 2) for _ in floors]
            if order:
                floors.sort()
                costs.sort()
            limit = rng.randrange(1, size + 1)
            target = Fraction(rng.randrange(3, 8), 3)
            equal = max(max(floors), -(-sum(costs) // target))
            ceiling = size * equal
            expected = min(
                sum(counts)
                for counts in product(*(range(floor, ceiling - sum(floors) + floor + 1) for floor in floors))
                if sum(counts) <= ceiling
                and len(set(counts)) <= limit
                and sum(cost / count for cost, count in zip(costs, counts, strict=True)) <= target
            )
            lower, upper = capped_target_budget_window(costs, floors, target, limit)
            assert lower <= expected <= upper <= lower + size - 1


def test_grouped_window_remains_bounded_at_large_rational_budgets():
    k = 10**65
    costs = tuple(map(Fraction, (1, 1, 100, 100)))
    assert capped_target_budget_window(costs, (1, 1, 1, 1), Fraction(484, 22 * k), 2) == (22 * k, 22 * k + 3)
    assert capped_target_budget_window((Fraction(1),) * 4, (2, 2, 2, 2), Fraction(2), 3) == (8, 8)


def test_unordered_partition_enumeration_has_no_stack_depth_limit():
    from tools.risk_research.general_target_budget import _partitions

    partitions = _partitions(1000, 2, False)
    assert next(partitions) == (tuple(range(1000)),)
    assert next(partitions) == (tuple(range(999)), (999,))

    costs = (Fraction(1),) * 999 + (Fraction(0),)
    floors = (1,) * 999 + (2,)
    assert capped_target_budget_window(costs, floors, Fraction(999), 2) == (1001, 1001)


def test_single_radical_activation_is_exact_at_a_near_tie():
    costs = (Fraction(4), Fraction(9))
    assert capped_target_budget_window(costs, (1, 2), Fraction(15, 2) + Fraction(1, 2**4200), 2) == (4, 4)


def test_feasible_floor_risk_needs_only_the_floor_compatibility_solver(monkeypatch):
    from tools.risk_research import general_target_budget

    def unexpected(*_):
        raise AssertionError("the target is already compatible with every floor-respecting allocation")

    monkeypatch.setattr(general_target_budget, "_partitions", unexpected)
    floors = tuple(range(1, 41))
    assert capped_target_budget_window((Fraction(0),) * 40, floors, Fraction(1), 20) == (840, 840)
    costs = tuple(map(Fraction, floors))
    assert capped_target_budget_window(costs, floors, Fraction(40), 20) == (840, 840)
