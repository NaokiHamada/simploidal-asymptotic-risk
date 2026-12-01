"""Check matched robust profiles against the exact single-edge optimum."""

from fractions import Fraction

import pytest

from tools.risk_research.robust_perfect_matching import (
    minimum_matched_evaluation_counts,
)
from tools.risk_research.robust_two_face_target import minimum_two_face_robust_counts


def test_perfect_matching_scales_the_minimum_edge_budget():
    edges = ((0, 1), (1, 2), (2, 3), (3, 0))
    half = Fraction(1, 2)
    for denominator in range(1, 15):
        for numerator in range(1, denominator + 1):
            target = Fraction(numerator, denominator)
            edge = minimum_two_face_robust_counts(((half, half),), (1, 1), target)
            witness = minimum_matched_evaluation_counts(5, edges, target)
            assert witness[4] == 1
            assert sum(witness) == 1 + 2 * sum(edge)
            assert all(half / witness[u] + half / witness[v] <= target for u, v in edges)


def test_matched_target_validation_and_large_counts():
    edges = ((0, 1), (1, 2), (2, 3))
    denominator = 10**80
    assert minimum_matched_evaluation_counts(4, edges, Fraction(1, denominator)) == (denominator,) * 4
    with pytest.raises(ValueError, match="perfect matching"):
        minimum_matched_evaluation_counts(3, edges[:2], Fraction(3, 4))
