"""Replay the four certified proportional crossover constants."""

from fractions import Fraction

from tools.risk_research.proportional_crossover_constants import verify_crossover_constants


def test_proportional_crossover_constants() -> None:
    shift, offset = verify_crossover_constants()
    assert Fraction("-8.294386") < shift[0] <= shift[1] < Fraction("-8.294385")
    assert Fraction("-25.433") < offset[0] <= offset[1] < Fraction("-25.431")
