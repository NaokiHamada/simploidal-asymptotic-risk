"""Check robust lower certificates against exact disjoint designs."""

from fractions import Fraction
from itertools import product
from random import Random

from tools.risk_research.robust_dual_budget import (
    minimum_disjoint_robust_counts,
    robust_budget_dual_lower_bound,
)


def test_robust_integer_rounding_bound_is_sharp():
    size = 7
    costs = tuple(tuple(Fraction(i == j) for i in range(size)) for j in range(size))
    target = Fraction(size, size + 1)
    floors = (1,) * size
    assert robust_budget_dual_lower_bound(costs, floors, (target,) * size, (1 / target**2,) * size) == size + 1
    assert minimum_disjoint_robust_counts(costs, floors, (target,) * size) == (2,) * size


def test_exact_disjoint_counts_and_dual_bound_against_direct_search():
    rng = Random(608)
    for _ in range(65):
        floors = [rng.randrange(1, 4) for _ in range(4)]
        profiles = [[Fraction(rng.randrange(1, 5), 4) if i // 2 == j else Fraction(0) for i in range(4)] for j in range(2)]
        targets = [Fraction(rng.randrange(2, 6), 4) for _ in profiles]
        result = minimum_disjoint_robust_counts(profiles, floors, targets)
        expected = min(
            sum(n)
            for n in product(*(range(floor, floor + sum(result) - sum(floors) + 1) for floor in floors))
            if all(
                sum(cost / count for cost, count in zip(profile, n, strict=True)) <= target
                for profile, target in zip(profiles, targets, strict=True)
            )
        )
        assert sum(result) == expected
        multipliers = [Fraction(rng.randrange(20), 4) for _ in profiles]
        assert robust_budget_dual_lower_bound(profiles, floors, targets, multipliers) <= expected
