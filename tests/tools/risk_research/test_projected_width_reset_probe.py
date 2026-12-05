from fractions import Fraction

import pytest

from tools.risk_research.projected_width_reset_schedule import cost_tier_probe


@pytest.mark.parametrize("reset_cap, reading_cap", [(2, 20), (20, 1), (12, 10), (10, 12)])
@pytest.mark.parametrize("unit_price", [Fraction(1), Fraction(3, 2)])
def test_probe_dominates_each_legal_cost_tier(
    reset_cap: int, reading_cap: int, unit_price: Fraction
) -> None:
    site, reset = Fraction(7, 2), Fraction(3)
    schedules = [
        (resets, readings, site + resets * (reset + unit_price * readings))
        for resets in range(2, reset_cap + 1)
        for readings in range(1, reading_cap + 1)
    ]
    for budget in {value for _, _, value in schedules}:
        resets, readings, cost = cost_tier_probe(
            budget=budget,
            reset_cap=reset_cap,
            reading_cap=reading_cap,
            site_cost=site,
            reset_cost=reset,
            reading_cost=unit_price,
        )
        assert 2 <= resets <= reset_cap
        assert 1 <= readings <= reading_cap
        assert cost <= 2 * budget
        assert all(
            resets >= feasible_resets and resets * readings >= feasible_resets * feasible_readings
            for feasible_resets, feasible_readings, value in schedules
            if value <= budget
        )
