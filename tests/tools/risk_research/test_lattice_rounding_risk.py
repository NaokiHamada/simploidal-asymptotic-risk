"""Evaluate the third finite-risk term with exact optimal row counts."""

from decimal import Decimal, localcontext
from fractions import Fraction

from tools.risk_research.finite_two_counts import minimum_two_count_allocation


def _finite_risk(costs, budget):
    rows = minimum_two_count_allocation(costs, (1,) * len(costs), budget)
    assert rows is not None
    return sum((cost / count for cost, count in zip(costs, rows, strict=True)), Fraction(0))


def test_rational_shares_give_period_three_rounding():
    costs = tuple(map(Fraction, (1, 4)))
    for budget in range(9000, 9006):
        value = _finite_risk(costs, budget)
        third = budget**3 * (value - Fraction(9, budget))
        target = Fraction(9, 2) if budget % 3 else 0
        assert abs(third - target) < Fraction(10, budget)


def test_irrational_shares_have_distinct_third_order_subsequences():
    costs = tuple(map(Fraction, (1, 2)))
    numerator, denominator = 1, 1
    while denominator < 10**9 or denominator % 2:
        numerator, denominator = numerator + 2 * denominator, numerator + denominator
    with localcontext() as context:
        context.prec = 90
        root = Decimal(2).sqrt()
        leading = 3 + 2 * root
        share = root - 1
        quadratic_weight = 1 / share**3 + 2 / (1 - share)**3

        def third_order(budget):
            risk = _finite_risk(costs, budget)
            return budget**3 * (Decimal(risk.numerator) / risk.denominator - leading / budget)

        assert abs(third_order(denominator)) < Decimal("1e-12")
        assert abs(third_order(denominator // 2) - quadratic_weight / 4) < Decimal("1e-6")


def test_zero_group_budget_contributes_to_the_third_term():
    costs = tuple(map(Fraction, (0, 1, 1)))
    for budget in (10**12, 10**12 + 1):
        reserve = 2 if budget % 2 == 0 else 1
        value = _finite_risk(costs, budget)
        assert value == Fraction(4, budget - reserve)
        third = budget**3 * (value - Fraction(4, budget) - Fraction(4 * reserve, budget**2))
        assert abs(third - 4 * reserve**2) < Fraction(64, budget)
