"""Exact cross moments of barycentric lattice cardinal functions."""

from fractions import Fraction
from functools import cache
from math import factorial, prod


def _polynomial_product(left: tuple[int, ...], right: tuple[int, ...]) -> tuple[int, ...]:
    coefficients = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            coefficients[i + j] += a * b
    return tuple(coefficients)


@cache
def _falling_polynomial(degree: int, order: int) -> tuple[int, ...]:
    result: tuple[int, ...] = (1,)
    for k in range(order):
        result = _polynomial_product(result, (-k, degree))
    return result


def simplex_cardinal_cross_moment(degree: int, left: tuple[int, ...], right: tuple[int, ...]) -> Fraction:
    """Integrate two lattice cardinals against the uniform simplex measure."""
    vertices = len(left)
    if type(degree) is not int or degree < 1 or not vertices or len(right) != vertices:
        raise ValueError("require a positive degree and nonempty compatible multi-indices")
    if any(type(order) is not int or order < 0 for order in (*left, *right)) or sum(left) != degree or sum(right) != degree:
        raise ValueError("each index must sum to the degree and have nonnegative integer entries")

    factorials = [factorial(i) for i in range(vertices + 2 * degree)]
    polynomial: tuple[int, ...] = (1,)
    for a, b in zip(left, right, strict=True):
        pair = _polynomial_product(_falling_polynomial(degree, a), _falling_polynomial(degree, b))
        moments = tuple(coefficient * factorials[p] for p, coefficient in enumerate(pair))
        polynomial = _polynomial_product(polynomial, moments)
    denominator = prod(factorials[order] for order in (*left, *right))
    return sum(
        (
            Fraction(coefficient * factorials[vertices - 1], denominator * factorials[vertices - 1 + p])
            for p, coefficient in enumerate(polynomial)
        ),
        Fraction(0),
    )
