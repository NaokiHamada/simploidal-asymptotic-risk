"""Check the bounded search against exhaustive finite allocations."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from random import Random

import pytest

from tools.risk_research.robust_bounded_profiles import minimum_bounded_robust_counts


def test_bounded_profile_search_matches_exact_enumeration():
    rng = Random(24681)
    for _ in range(200):
        size = rng.randrange(2, 6)
        floors = tuple(rng.randrange(1, 4) for _ in range(size))
        profiles = tuple(
            tuple(Fraction(rng.randrange(6), 4) for _ in range(size))
            for _ in range(rng.randrange(1, 5))
        )
        targets = tuple(Fraction(rng.randrange(2, 9), 4) for _ in profiles)
        allowance = rng.randrange(6)
        actual = minimum_bounded_robust_counts(profiles, floors, targets, allowance)

        def feasible(counts):
            return all(
                sum(cost / count for cost, count in zip(profile, counts, strict=True))
                <= target
                for profile, target in zip(profiles, targets, strict=True)
            )

        best = None
        for extra in range(allowance + 1):
            for group in combinations_with_replacement(range(size), extra):
                added = Counter(group)
                candidate = tuple(floor + added[i] for i, floor in enumerate(floors))
                if feasible(candidate):
                    best = candidate
                    break
            if best is not None:
                break
        if best is None:
            assert actual is None
        else:
            assert actual is not None
            assert all(n >= floor for n, floor in zip(actual, floors, strict=True))
            assert feasible(actual)
            assert sum(actual) == sum(best)


def test_bounded_profile_search_deducts_unary_floors_before_branching():
    scale = 10**60
    costs = ((Fraction(scale, 2), Fraction(0)), (Fraction(1), Fraction(1, 2)))
    targets = (Fraction(1), Fraction(3, 4))
    floors = (scale // 2 - 1, 1)
    assert minimum_bounded_robust_counts(costs, floors, targets, 0) is None
    assert minimum_bounded_robust_counts(costs, floors, targets, 1) == (scale // 2, 1)
    with pytest.raises(ValueError, match="nonnegative integer"):
        minimum_bounded_robust_counts(costs, floors, targets, -1)


def test_single_binding_profile_search_respects_the_budget_limit(monkeypatch):
    from tools.risk_research import robust_bounded_profiles

    original = robust_bounded_profiles.minimum_marginal_allocation

    def within_allowance(profile, floors, total):
        assert total <= sum(floors) + 1
        return original(profile, floors, total)

    monkeypatch.setattr(
        robust_bounded_profiles, "minimum_marginal_allocation", within_allowance
    )
    profile = (Fraction(1), Fraction(2), Fraction(3))
    assert (
        minimum_bounded_robust_counts((profile,), (1, 1, 1), (Fraction(1, 2**8192),), 1)
        is None
    )
    assert minimum_bounded_robust_counts(
        (profile,), (1, 1, 1), (Fraction(9, 2),), 1
    ) == (1, 1, 2)
