"""Cross-check exact grouped product risks and their strict comparisons."""

from fractions import Fraction

import pytest

from tools.risk_research.comparison import radical_sums_equal, rational_radical_square
from tools.risk_research.grouped_product import compare_grouped_product, product_group_coefficients


def test_exact_shape_coefficients_agree_with_independent_oracles():
    factors = ((2, 2), (3, 3))
    labels = (((0, 0), (1, 0)), ((0, 0), (0, 1), (0, 2)))
    segment = (Fraction(1, 2), Fraction(1))
    triangle = (Fraction(41, 280), Fraction(99, 28), Fraction(1))
    expected = {(i, j): left * right for i, left in enumerate(segment) for j, right in enumerate(triangle)}
    for oracle in ("scalar", "gram"):
        assert product_group_coefficients(factors, labels=labels, oracle=oracle) == (expected, 30)


def test_certify_reversal_with_a_separate_dimension_for_each_factor_type():
    factors = ((2, 2), (11, 3)) * 4
    labels = (((0, 0), (1, 0)), ((0, 0), (0, 1), (0, 2))) * 4
    assert compare_grouped_product(factors)["decision"] == "all_at_once_wins"
    assert compare_grouped_product(factors, labels=labels)["decision"] == "inductive_wins"


def test_strict_comparison_does_not_claim_a_winner_in_a_tie():
    factors = ((2, 2), (2, 3), (3, 1))
    labels = (((), ()), ((), ()), ((),))
    grouped, benchmark = product_group_coefficients(factors, labels=labels)
    assert grouped == {(): Fraction(benchmark)}
    assert rational_radical_square(grouped.values()) == benchmark
    with pytest.raises(ArithmeticError, match="equality is possible"):
        compare_grouped_product(factors, labels=labels, max_bits=32)


def test_different_groupings_share_the_same_irrational_optimum():
    factors = ((2, 2), (2, 2))
    separate_labels = (((0, 0), (1, 0)), ((0, 0), (0, 1)))
    separate, _ = product_group_coefficients(factors, labels=separate_labels)
    pooled, _ = product_group_coefficients(factors)
    fully_pooled, _ = product_group_coefficients(factors, labels=(((), ()), ((), ())))
    assert len(separate) == 4 and len(pooled) == 3
    assert rational_radical_square(pooled.values()) is None
    assert radical_sums_equal(separate.values(), pooled.values())
    assert not radical_sums_equal(pooled.values(), fully_pooled.values())


def test_certificate_accepts_benchmarks_beyond_the_decimal_conversion_limit():
    factors = ((2, 2),) + ((2, 1),) * 15000
    result = compare_grouped_product(factors)
    assert result["decision"] == "inductive_wins"
    assert result["target"] == 3 * (1 << 15000)
    assert result["strict_margin_numerator"] > 0


@pytest.mark.parametrize("labels", [(((0,),),), (((0,), (True,)),), (((0,), (1, 0)),)])
def test_reject_inconsistent_face_labels(labels):
    with pytest.raises(ValueError):
        product_group_coefficients(((2, 2),), labels=labels)
