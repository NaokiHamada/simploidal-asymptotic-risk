"""Compare the residue risk recurrence with all assignments to groups."""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from math import gcd
from random import Random

from tools.risk_research.residue_risk import nonnegative_residue_risk_terms, residue_leading_risk_terms


def _root_sum(terms):
    return sum((Decimal(term.numerator) / Decimal(term.denominator)).sqrt() for term in terms)


def test_residue_leading_terms_match_unordered_group_assignments():
    generator = Random(624)
    with localcontext() as context:
        context.prec = 60
        for _ in range(100):
            size = generator.randrange(2, 7)
            limit = generator.randrange(1, min(size, 4) + 1)
            coefficients = tuple(Fraction(generator.randrange(1, 30), generator.randrange(1, 8)) for _ in range(size))
            residue = generator.randrange(size)
            expected = None
            for labels in product(range(limit), repeat=size):
                groups = [[value for index, value in enumerate(coefficients) if labels[index] == group] for group in set(labels)]
                if residue % gcd(*(len(group) for group in groups)):
                    continue
                value = _root_sum(len(group) * sum(group) for group in groups)
                expected = value if expected is None else min(expected, value)
            terms = residue_leading_risk_terms(coefficients, limit, residue)
            if expected is None:
                assert terms is None
            else:
                assert terms is not None
                assert abs(_root_sum(terms) - expected) < Decimal("1e-55")


def test_residue_leading_terms_certify_the_even_and_odd_constants():
    costs = tuple(map(Fraction, (1, 1, 100, 100)))
    assert residue_leading_risk_terms(costs, 2, 0) == (4, 400)
    assert residue_leading_risk_terms(costs, 2, 1) == (1, 603)
    assert residue_leading_risk_terms(costs, 2, 2) == (4, 400)
    assert residue_leading_risk_terms(costs, 2, 3) == (1, 603)


def test_residue_leading_terms_skip_incompatible_near_ties():
    epsilon = Fraction(1, 2**5000)
    costs = (Fraction(1), Fraction(1), Fraction(7, 2), Fraction(7, 2), Fraction(9), 9 + epsilon)
    expected = (Fraction(33, 2), Fraction(129, 2) + 3 * epsilon)
    assert residue_leading_risk_terms(costs, 2, 3) == expected
    assert residue_leading_risk_terms((*costs, Fraction(100), Fraction(100)), 3, 3) == (*expected, Fraction(400))


def test_zero_group_budget_matches_unordered_partitions():
    generator = Random(1934)
    with localcontext() as context:
        context.prec = 60
        for _ in range(120):
            size = generator.randrange(2, 6)
            limit = generator.randrange(1, min(size, 3) + 1)
            coefficients = tuple(map(Fraction, (0, 1, *(generator.randrange(0, 5) for _ in range(size - 2)))))
            floors = tuple(generator.randrange(1, 9) for _ in coefficients)
            budget = generator.randrange(80)
            best = None
            for labels in product(range(limit), repeat=size):
                blocks = [tuple(i for i in range(size) if labels[i] == group) for group in set(labels)]
                positive = []
                zero = []
                for block in blocks:
                    total = sum(coefficients[i] for i in block)
                    if total > 0:
                        positive.append((len(block), len(block) * total))
                    else:
                        zero.append((len(block), max(floors[i] for i in block)))
                divisor = gcd(*(count for count, _ in positive))
                leading = _root_sum(term for _, term in positive)
                possible = (
                    zero_total
                    for counts in product(*(range(floor, floor + divisor) for _, floor in zero))
                    if (zero_total := sum(count * m for count, (m, _) in zip(counts, zero, strict=True))) % divisor == budget % divisor
                )
                zero_budget = min(possible, default=None)
                if zero_budget is None:
                    continue
                if best is None or leading < best[0] - Decimal("1e-55"):
                    best = leading, zero_budget
                elif abs(leading - best[0]) < Decimal("1e-55"):
                    best = best[0], min(best[1], zero_budget)

            result = nonnegative_residue_risk_terms(coefficients, floors, limit, budget)
            if best is None:
                assert result is None
            else:
                assert result is not None
                terms, actual_zero_budget = result
                assert abs(_root_sum(terms) - best[0]) < Decimal("1e-55")
                assert actual_zero_budget == best[1]


def test_second_coefficient_can_depend_on_another_period():
    costs = tuple(map(Fraction, (0, 1, 1)))
    assert nonnegative_residue_risk_terms(costs, (1, 1, 1), 2, 12) == ((4,), 2)
    assert nonnegative_residue_risk_terms(costs, (1, 1, 1), 2, 15) == ((4,), 1)


def test_unrestricted_zero_budget_uses_the_zero_floors_directly():
    tiny = Fraction(1, 2**10000)
    assert nonnegative_residue_risk_terms((Fraction(0), tiny, tiny), (2, 1, 1), 3, 12) == ((tiny, tiny), 2)


def test_zero_budget_uses_certified_equal_coefficient_groups():
    tiny = Fraction(1, 2**10000)
    assert nonnegative_residue_risk_terms((Fraction(0), tiny, tiny), (1, 1, 1), 2, 12) == ((4 * tiny,), 2)
    assert nonnegative_residue_risk_terms((Fraction(0),) * 29 + (Fraction(1),), (1,) * 30, 29, 40) == ((1,), 29)
    costs = (Fraction(0), Fraction(0), Fraction(1), Fraction(1))
    assert nonnegative_residue_risk_terms(costs, (1, 1, 1, 1), 3, 11) == ((1, 1), 2)


def test_zero_budget_search_avoids_combination_enumeration():
    costs = tuple(map(Fraction, range(30)))
    expected = (*map(Fraction, range(1, 28)), Fraction(114))
    assert nonnegative_residue_risk_terms(costs, (1,) * 30, 29, 60) == (expected, 1)


def test_zero_prefix_with_one_group_uses_the_budget_congruence():
    costs = (Fraction(0),) * 99 + (Fraction(1),)
    floors = (*range(1, 100), 1)
    assert nonnegative_residue_risk_terms(costs, floors, 2, 10**9 + 13) == ((Fraction(1),), 99**2)


def test_zero_budget_tables_are_needed_only_for_leading_minimizers():
    costs = (Fraction(0),) * 119 + (Fraction(1),)
    floors = tuple(range(1, 121))
    assert nonnegative_residue_risk_terms(costs, floors, 3, 10**9) == ((Fraction(1),), 10621)


def test_scaled_enclosures_preserve_certifiable_dyadic_comparisons():
    a = Fraction(1, 8) ** 2
    b = (Fraction(1, 8) + Fraction(1, 2**4096)) ** 2
    assert residue_leading_risk_terms((a, b, b), 2, 0) == (a, 4 * b)
