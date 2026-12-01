"""Check exact robust interval covers against subset enumeration."""

from fractions import Fraction
from itertools import combinations
from random import Random

import pytest

from tools.risk_research.robust_interval_cover import minimum_interval_robust_counts


def test_robust_interval_cover_matches_all_subsets_with_unequal_floors():
    rng = Random(5197)
    for _ in range(180):
        size = rng.randrange(2, 10)
        floors = [rng.randrange(1, 5) for _ in range(size)]
        profiles = []
        supports = []
        for _ in range(rng.randrange(1, 6)):
            left = rng.randrange(size)
            right = rng.randrange(left + 1, size + 1)
            width = right - left
            gap = Fraction(1, 2 * width * (1 + max(floors[left:right])))
            share = (1 + gap) / width
            profiles.append([floor * share if left <= v < right else Fraction(0) for v, floor in enumerate(floors)])
            supports.append(set(range(left, right)))
        result = minimum_interval_robust_counts(profiles, floors, Fraction(1))
        expected = next(
            k for k in range(size + 1) if any(all(s.intersection(c) for s in supports) for c in combinations(range(size), k))
        )
        assert sum(result) == sum(floors) + expected
        assert all(sum(c / n for c, n in zip(profile, result, strict=True)) <= 1 for profile in profiles)


def test_robust_interval_cover_checks_its_marginal_condition_and_support():
    one, zero = Fraction(1), Fraction(0)
    data = ((one, zero, one),)
    with pytest.raises(ValueError, match="support must be an interval"):
        minimum_interval_robust_counts(data, (1, 1, 1), Fraction(3, 2))
    with pytest.raises(ValueError, match="one extra"):
        minimum_interval_robust_counts(((one, one),), (1, 1), one)
