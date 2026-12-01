"""Compare the residue risk recurrence with all assignments to groups."""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from math import gcd
from random import Random

from tools.risk_research.residue_risk import residue_leading_risk_terms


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
