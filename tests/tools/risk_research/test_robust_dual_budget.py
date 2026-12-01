"""Check robust lower certificates against exact disjoint designs."""

from fractions import Fraction
from itertools import product
from random import Random

from tools.risk_research.robust_dual_budget import (
    minimum_disjoint_robust_counts,
    minimum_shared_face_robust_counts,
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


def test_shared_face_counts_match_exhaustive_search():
    rng = Random(365)
    for _ in range(120):
        floors = tuple(rng.randrange(1, 4) for _ in range(4))
        profiles = (
            (Fraction(rng.randrange(1, 6), 4), Fraction(rng.randrange(1, 5), 4), Fraction(1, 4), Fraction(0)),
            (Fraction(rng.randrange(6), 4), Fraction(0), Fraction(0), Fraction(rng.randrange(1, 5), 4)),
            (Fraction(1), Fraction(0), Fraction(0), Fraction(0)),
        )
        targets = tuple(Fraction(rng.randrange(3, 7), 4) for _ in profiles)
        counts = minimum_shared_face_robust_counts(profiles, floors, targets, 0)

        def feasible(candidate):
            return all(
                sum(cost / n for cost, n in zip(profile, candidate, strict=True)) <= target
                for profile, target in zip(profiles, targets, strict=True)
            )

        assert feasible(counts)
        slack = sum(counts) - sum(floors)
        assert not any(
            feasible(candidate)
            for candidate in product(*(range(floor, floor + slack) for floor in floors))
            if sum(candidate) < sum(counts)
        )


def test_shared_face_budget_uses_exact_large_integer_bound():
    scale = 10**60
    profiles = ((Fraction(1), Fraction(1, scale**2), Fraction(0)), (Fraction(1), Fraction(0), Fraction(1, scale**2)))
    targets = (Fraction(1, scale),) * 2
    assert minimum_shared_face_robust_counts(profiles, (1, 1, 1), targets, 0) == (scale + 2, 1, 1)


def test_shared_face_budget_reuses_the_single_profile_inverse():
    scale = 10**60
    costs = (Fraction(1, 2), Fraction(1, 2))
    target = Fraction(1, 2 * scale)
    assert minimum_shared_face_robust_counts((costs,), (1, 1), (target,), 0) == (2 * scale, 2 * scale)
    assert minimum_shared_face_robust_counts((costs, (Fraction(1), Fraction(0))), (1, 1), (target, 1 / Fraction(scale)), 0) == (
        2 * scale, 2 * scale
    )
    profiles = ((*costs, Fraction(0)), (Fraction(0), Fraction(0), Fraction(1)))
    assert minimum_shared_face_robust_counts(profiles, (1, 1, 1), (target, Fraction(1, 2)), 0) == (
        2 * scale, 2 * scale, 2
    )


def test_shared_face_budget_certifies_dense_breakpoints_with_a_convex_bound():
    scale = 10**60
    profiles = ((Fraction(1), Fraction(1, 2), Fraction(0)), (Fraction(1), Fraction(0), Fraction(1, 2)))
    assert minimum_shared_face_robust_counts(profiles, (1, 1, 1), (Fraction(1, scale),) * 2, 0) == (
        2 * scale, scale, scale
    )
    zero, tiny, half = Fraction(0), Fraction(1, scale**3), Fraction(1, 2)
    floor_profiles = ((Fraction(1), tiny, half, zero, zero), (Fraction(1), zero, zero, tiny, half))
    target = Fraction(1, scale) + tiny / scale
    assert minimum_shared_face_robust_counts(floor_profiles, (1, scale, 1, scale, 1), (target,) * 2, 0) == (
        2 * scale, scale, scale, scale, scale
    )


def test_shared_face_budget_stops_when_an_improving_integer_meets_the_certificate():
    scale = 10**60
    cost = Fraction(1, 2) + Fraction(1, 8 * scale)
    profiles = ((Fraction(1), cost, Fraction(0)), (Fraction(1), Fraction(0), cost))
    counts = minimum_shared_face_robust_counts(profiles, (1, 1, 1), (Fraction(1, scale),) * 2, 0)
    assert sum(counts) == 4 * scale + 1
    assert all(sum(c / n for c, n in zip(profile, counts, strict=True)) <= Fraction(1, scale) for profile in profiles)
