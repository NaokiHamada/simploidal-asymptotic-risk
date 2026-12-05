from fractions import Fraction
from itertools import product

import pytest

from tools.risk_research.projected_width_reset_schedule import optimize_reset_schedule


@pytest.mark.parametrize("reset_cap, reading_cap", [(2, 20), (20, 1), (12, 10), (10, 12)])
def test_reset_schedule_agrees_with_exhaustive_search(
    reset_cap: int, reading_cap: int
) -> None:
    for baseline, offset, reading, opening, reset_cost in product(
        [Fraction(1, 100), Fraction(1, 4), Fraction(1)],
        [Fraction(0), Fraction(1)],
        [Fraction(0), Fraction(9)],
        [Fraction(0), Fraction(18)],
        [Fraction(0), Fraction(3)],
    ):
        expected = min(
            (
                (opening + resets * (reset_cost + readings))
                * (baseline + (offset + reading / readings) / resets) ** 2,
                resets,
                readings,
            )
            for resets in range(2, reset_cap + 1)
            for readings in range(1, reading_cap + 1)
        )
        assert optimize_reset_schedule(
            reset_cap=reset_cap,
            reading_cap=reading_cap,
            baseline_variance=baseline,
            offset_variance=offset,
            reading_variance=reading,
            site_cost=opening,
            reset_cost=reset_cost,
            reading_cost=Fraction(1),
        ) == expected
