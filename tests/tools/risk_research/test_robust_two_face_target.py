"""Exercise exact robust-budget intervals against full allocation enumeration."""

from fractions import Fraction
from random import Random

from tools.risk_research.robust_two_face_target import minimum_two_face_robust_counts


def test_robust_two_face_budget_matches_exhaustive_search():
    rng = Random(21472)
    for _ in range(420):
        coefficients = tuple(
            (Fraction(rng.randrange(10), rng.randrange(1, 7)), Fraction(rng.randrange(10), rng.randrange(1, 7)))
            for _ in range(rng.randrange(1, 6))
        )
        floors = rng.randrange(1, 7), rng.randrange(1, 7)
        target = Fraction(rng.randrange(1, 7), rng.randrange(1, 6))

        def feasible(x, y, coefficients=coefficients, target=target):
            return all(a / x + b / y <= target for a, b in coefficients)

        x, y = minimum_two_face_robust_counts(coefficients, floors, target)
        assert x >= floors[0] and y >= floors[1] and feasible(x, y)
        assert not any(feasible(i, n - i) for n in range(sum(floors), x + y) for i in range(floors[0], n - floors[1] + 1))


def test_mixture_gap_and_very_large_targets_with_zero_coefficients():
    one, zero = Fraction(1), Fraction(0)
    profiles = ((one, zero), (zero, one))
    assert minimum_two_face_robust_counts(profiles, (1, 1), Fraction(3, 4)) == (2, 2)
    budget = 10**80 + 7
    assert minimum_two_face_robust_counts(profiles, (1, 1), Fraction(1, budget)) == (budget, budget)
    assert minimum_two_face_robust_counts(((zero, zero),), (2, 5), Fraction(1, budget)) == (2, 5)
    assert minimum_two_face_robust_counts(((one, one),), (1, 1), Fraction(1)) == (2, 2)
