"""Exact checks for the assembled repeated-lattice risk."""

from fractions import Fraction
from math import comb

import pytest

from tools.risk_research.rational_lattice import squared_cardinal_energies
from tools.risk_research.target_risk_budget import minimum_target_risk_budget


def test_quadratic_loop_lattice_energy_and_minimum_budget():
    degree = 2
    controls = (0, 1, 0)
    gram = [[Fraction(0)] * 2 for _ in range(2)]
    for i, row in enumerate(controls):
        for j, column in enumerate(controls):
            gram[row][column] += Fraction(
                comb(i + j, i) * comb(2 * degree - i - j, degree - i), comb(2 * degree, degree) * (2 * degree + 1)
            )
    evaluation = ((Fraction(1), Fraction(0)), (Fraction(1, 2), Fraction(1, 2)))
    energies = squared_cardinal_energies(evaluation, gram)
    independent = (Fraction(1, 5), 16 * (Fraction(1, 3) - Fraction(1, 2) + Fraction(1, 5)))
    assert energies == independent == (Fraction(1, 5), Fraction(8, 15))
    assert minimum_target_risk_budget(energies, (1, 1), Fraction(5, 18)) == 5
    assert minimum_target_risk_budget(energies, (1, 1), Fraction(11, 30)) == 4


def test_point_risk_target_just_below_one_and_singular_validation():
    one = ((Fraction(1),),)
    assert squared_cardinal_energies(one, one) == (Fraction(1),)
    assert minimum_target_risk_budget((Fraction(1),), (1,), 1 - Fraction(1, 2**55)) == 2
    with pytest.raises(ValueError, match="singular"):
        squared_cardinal_energies(((Fraction(0),),), one)
