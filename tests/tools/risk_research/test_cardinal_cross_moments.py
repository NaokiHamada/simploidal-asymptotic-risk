"""Check cardinal cross moments against integration and rational assembly."""

from fractions import Fraction
from itertools import product

from tools.risk_research.cardinal_cross_moments import simplex_cardinal_cross_moment
from tools.risk_research.rational_lattice import squared_cardinal_energies


def test_interval_endpoints_cross_sign_and_exact_loop_energies():
    diagonals = (Fraction(1, 3), Fraction(2, 15), Fraction(8, 105))
    crosses = (Fraction(1, 6), Fraction(-1, 30), Fraction(19, 1680))
    for degree in range(1, 12):
        left, right = (degree, 0), (0, degree)
        cross = simplex_cardinal_cross_moment(degree, left, right)
        assert (-1) ** (degree - 1) * cross > 0
        if degree <= 3:
            assert cross == crosses[degree - 1]
            assert simplex_cardinal_cross_moment(degree, left, left) == diagonals[degree - 1]

    evaluation = ((Fraction(1), Fraction(0)), (Fraction(1, 2), Fraction(1, 2)))
    gram = ((Fraction(7, 15), Fraction(1, 5)), (Fraction(1, 5), Fraction(2, 15)))
    loop = 2 * (diagonals[1] + crosses[1])
    midpoint = simplex_cardinal_cross_moment(2, (1, 1), (1, 1))
    assert (loop, midpoint) == squared_cardinal_energies(evaluation, gram)


def test_triangle_cross_moments_sum_to_the_integral_of_the_cardinal():
    center = (1, 1, 1)
    indices = [index for index in product(range(4), repeat=3) if sum(index) == 3]
    diagonal = simplex_cardinal_cross_moment(3, center, center)
    total = sum(simplex_cardinal_cross_moment(3, center, index) for index in indices)
    assert diagonal == Fraction(81, 280)
    assert total == Fraction(9, 20)
