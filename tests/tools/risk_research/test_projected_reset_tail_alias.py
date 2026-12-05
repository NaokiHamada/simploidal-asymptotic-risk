from fractions import Fraction

import pytest

from tools.risk_research.projected_reset_tail_alias import (
    absolute_persistent_coefficient,
    chi_squared_leading_coefficient,
    matched_mode_leading_coefficient,
)


@pytest.mark.parametrize(
    "modes, expected",
    [("TR", 0), ("TT", 1), ("TRR", 0), ("TTR", 4), ("TRT", 4), ("RTT", 4), ("TTT", 18)],
)
def test_rare_tail_difference_law(modes: str, expected: int) -> None:
    assert chi_squared_leading_coefficient(modes) == expected


@pytest.mark.parametrize(
    "moment, expected",
    [(2, Fraction(4)), (3, Fraction(1)), (4, Fraction(1, 2))],
)
def test_absolute_persistent_tail_law(moment: int, expected: Fraction) -> None:
    assert absolute_persistent_coefficient(moment) == expected


@pytest.mark.parametrize(
    "modes, expected",
    [
        ("RR", Fraction(0)),
        ("TR", Fraction(1, 4)),
        ("RT", Fraction(1, 4)),
        ("TT", Fraction(20737, 20736)),
    ],
)
def test_matched_mode_difference_law(modes: str, expected: Fraction) -> None:
    assert matched_mode_leading_coefficient(modes) == expected
