"""Compare the Monge partition against independent split enumeration."""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, pairwise
from random import Random

from tools.risk_research.monge_floor_penalty import minimum_penalized_floor_partition


def test_near_full_group_limit_keeps_only_reachable_paths():
    size = 2000
    floors = tuple(range(1, size + 1))
    intervals = minimum_penalized_floor_partition((Fraction(0),) * size, floors, size - 1, Fraction(0))
    assert len(intervals) == size - 1
    assert intervals[0][0] == 0
    assert intervals[-1][1] == size
    assert sum((right - left) * floors[right - 1] for left, right in intervals) == sum(floors) + 1


def _penalty_value(costs, floors, partition, penalty):
    value = Decimal(0)
    with localcontext() as context:
        context.prec = 90
        scale = Decimal(penalty.numerator) / Decimal(penalty.denominator)
        for left, right in partition:
            weight = sum(costs[left:right], Fraction(0))
            coefficient = Decimal(weight.numerator) / Decimal(weight.denominator)
            count = right - left
            minimum = Decimal(floors[right - 1])
            relaxed = max(minimum, (scale * coefficient / count).sqrt())
            value += relaxed * count + scale * coefficient / relaxed
        return value


def test_monge_partitions_minimize_penalized_risk_against_all_cuts():
    generator = Random(6228)
    for _ in range(200):
        size = generator.randrange(1, 10)
        costs = sorted(Fraction(generator.randrange(10), generator.randrange(1, 5)) for _ in range(size))
        floors = sorted(generator.randrange(1, 10) for _ in range(size))
        limit = generator.randrange(1, size + 1)
        penalty = Fraction(generator.randrange(1000), generator.randrange(1, 8))
        result = minimum_penalized_floor_partition(costs, floors, limit, penalty)
        candidates = (tuple(pairwise((0, *splits, size))) for splits in combinations(range(1, size), limit - 1))
        expected = min(_penalty_value(costs, floors, partition, penalty) for partition in candidates)
        assert abs(expected - _penalty_value(costs, floors, result, penalty)) <= Decimal("1e-80")


def test_monge_search_bounds_the_number_of_segment_evaluations(monkeypatch):
    from tools.risk_research import monge_floor_penalty as solver

    segment = solver._floor_segment_radicand
    calls = []

    def observed(*args):
        calls.append(1)
        return segment(*args)

    monkeypatch.setattr(solver, "_floor_segment_radicand", observed)
    size, groups = 128, 5
    costs = tuple(Fraction(0) for _ in range(size))
    floors = tuple(range(1, size + 1))
    result = minimum_penalized_floor_partition(costs, floors, groups, Fraction(0))
    assert len(result) == groups
    assert len(calls) < groups * size * (size.bit_length() + 2)


def test_floor_penalty_bounds_can_leave_an_integer_budget_gap():
    from tools.risk_research.capped_target_budget import minimum_two_count_risk_budget
    from tools.risk_research.general_target_budget import capped_target_budget_window

    costs = tuple(map(Fraction, (1, 1, 9, 9)))
    floors = (12, 12, 12, 36)
    target = Fraction(15, 16)
    assert capped_target_budget_window(costs, floors, target, 2)[0] == 84
    assert minimum_two_count_risk_budget(costs, floors, target) == 84
    penalty = Fraction(48)
    first = 72 + penalty * (Fraction(14, 12) - target)
    second = 96 + penalty * (Fraction(8, 12) - target)
    assert first == second == 83


def test_penalty_search_avoids_unused_near_ties_and_keeps_exact_ties():
    costs = tuple(map(Fraction, (0, 12, 12, 12)))
    penalty = Fraction(1, 3) - Fraction(1, 2**4100)
    assert minimum_penalized_floor_partition(costs, (1, 2, 2, 4), 3, penalty) == ((0, 1), (1, 3), (3, 4))
    costs = tuple(map(Fraction, (0, 3, 3)))
    floors = (1, 2, 4)
    first, second = ((0, 1), (1, 3)), ((0, 2), (2, 3))
    assert minimum_penalized_floor_partition(costs, floors, 2, Fraction(4, 3)) == first
    # The floor-constrained counts are (1, 4) and (2, 4).
    assert 1 + 2 * 4 + Fraction(4, 3) * Fraction(6, 4) == 11
    assert 2 * 2 + 4 + Fraction(4, 3) * (Fraction(3, 2) + Fraction(3, 4)) == 11
    assert abs(
        _penalty_value(costs, floors, first, Fraction(4, 3)) - _penalty_value(costs, floors, second, Fraction(4, 3))
    ) < Decimal("1e-80")
