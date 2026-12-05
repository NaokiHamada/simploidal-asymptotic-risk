from fractions import Fraction

from tools.risk_research.projected_reference_scale_allocation import SiteDesign, round_allocation


def test_fractional_rounding_preserves_budget_and_information() -> None:
    designs = [
        SiteDesign(16, 2, Fraction(50), Fraction(1, 8)),
        SiteDesign(8, 1, Fraction(18), Fraction(1, 4)),
        SiteDesign(2, 1, Fraction(6), Fraction(1)),
    ]
    allocation = list(zip(designs, (Fraction(25, 2), Fraction(27, 2), Fraction(29, 2)), strict=True))
    budget = sum((weight * design.cost for design, weight in allocation), Fraction(0))
    rounded = round_allocation(allocation, budget)
    assert 8 * sum(count * design.cost for design, count in rounded.items()) <= budget
    for scale in (Fraction(1, 8), Fraction(1, 4), Fraction(1, 2), Fraction(1), Fraction(2)):
        weight = {design: min(Fraction(1), (scale / design.variance) ** 2) for design in designs}
        fractional_information = sum(count * weight[design] for design, count in allocation)
        rounded_information = sum(count * weight[design] for design, count in rounded.items())
        assert rounded_information >= fractional_information / 8 - 1


def test_rounding_scales_down_an_over_budget_input() -> None:
    design = SiteDesign(2, 1, Fraction(5), Fraction(1, 2))
    assert round_allocation([(design, Fraction(32))], Fraction(121)) == {design: 3}


def test_two_site_rounding_charges_both_sites_for_mixed_depth_groups() -> None:
    deep = SiteDesign(8, 1, Fraction(8), Fraction(1, 8))
    shallow = SiteDesign(2, 1, Fraction(2), Fraction(1, 2))
    allocation = [(deep, Fraction(3)), (shallow, Fraction(3))]
    rounded = round_allocation(allocation, Fraction(30), group_size=2)
    assert rounded == {deep: 1, shallow: 2}
    assert 2 * sum(count * design.cost for design, count in rounded.items()) <= 30
