"""Certify optimal or nearly optimal transfer-matching designs with one proper control."""

from fractions import Fraction
from importlib import import_module
from itertools import combinations
from math import comb, factorial, lcm, prod
from typing import Any

from .fifth_degree_fixed_sites_demo import _split_line
from .rational_lattice import _inverse

_DEGREE = 8
_MOMENTS = (Fraction(1), Fraction(1, 3), Fraction(2, 45), Fraction(1, 495), Fraction(37, 330))
_DUAL = tuple(Fraction(value) for value in ("11083.26578", "-62479.92295", "-42021.24324", "-35951.32447", "109153.82358"))
_CAP = Fraction(251, 250)
_ORBITS = ((5, 18, 18, 19), (6, 6, 7, 41), (6, 7, 7, 40), (6, 18, 18, 18), (7, 7, 23, 23))
_Cube = list[list[list[int]]]


def _product_mean(size: int) -> Fraction:
    return Fraction(2**size, prod(range(2 * size, 3 * size)))


def _uniform_product_square(size: int) -> Fraction:
    return Fraction(factorial(size - 1) * 2**size, factorial(3 * size - 1))


def _check_low_dimensions(sympy: Any) -> None:
    x = sympy.Symbol("x")
    for size, expected in ((2, Fraction(5, 6)), (3, Fraction(7, 10))):
        elementary = [
            Fraction(comb(size, j) * 2**j, prod(range(2 * size, 2 * size + j)))
            for j in range(size + 1)
        ]
        polynomial = sympy.Poly.from_list([(-1)**j * moment for j, moment in enumerate(elementary)], x, domain="QQ")
        roots = polynomial.intervals(eps=sympy.Rational(1, 10**10))
        assert len(roots) == size and all(0 < a <= b < 1 and m == 1 for (a, b), m in roots)
        assert elementary[1] == 1 and elementary[-1] == _product_mean(size)
        coefficient = _uniform_product_square(size) / _product_mean(size)**2
        assert coefficient == expected
        print(f"barycentric_coordinates={size} optimal_coefficient={coefficient}")


def _primal() -> Fraction:
    rows = []
    for orbit in _ORBITS:
        point = tuple(Fraction(entry, 60) for entry in orbit)
        assert sum(point) == 1
        e2 = sum((prod(pair) for pair in combinations(point, 2)), Fraction())
        e3 = sum((prod(triple) for triple in combinations(point, 3)), Fraction())
        rows.append((Fraction(1), e2, e3, prod(point), e2**2))
    moment_matrix = list(zip(*rows, strict=True))
    inverse = _inverse(moment_matrix)
    weights = [sum((a * b for a, b in zip(row, _MOMENTS, strict=True)), Fraction()) for row in inverse]
    assert min(weights) > 0 and sum(weights) == 1
    assert [
        sum((entry * weight for entry, weight in zip(row, weights, strict=True)), Fraction())
        for row in moment_matrix
    ] == list(_MOMENTS)
    return sum((weight / row[3] for weight, row in zip(weights, rows, strict=True)), Fraction())


def _dual_net(sympy: Any) -> tuple[_Cube, int]:
    x = sympy.symbols("x0:4")
    a, b, c, d, e = _DUAL
    e1 = sum(x)
    e2 = sum(prod(pair) for pair in combinations(x, 2))
    e3 = sum(prod(triple) for triple in combinations(x, 3))
    e4 = prod(x)
    polynomial = sympy.Poly(e4 * (a * e1**4 + b * e1**2 * e2 + c * e1 * e3 + d * e4 + e * e2**2), *x)
    coefficients = [[[Fraction() for _ in range(_DEGREE + 1)] for _ in range(_DEGREE + 1)]
                    for _ in range(_DEGREE + 1)]
    binomial = [comb(_DEGREE, j) for j in range(_DEGREE + 1)]
    for (i, j, k, ell), coefficient in polynomial.terms():
        assert i + j + k + ell == _DEGREE
        value = Fraction(str(coefficient))
        for shift_j in range(i + 1):
            for shift_k in range(i + j + 1):
                coefficients[i][j + shift_j][k + shift_k] += value * Fraction(
                    comb(i, shift_j) * comb(i + j, shift_k),
                    binomial[i] * binomial[j + shift_j] * binomial[k + shift_k],
                )
    scale = lcm(*(entry.denominator for plane in coefficients for row in plane for entry in row))
    return [[[int(scale * entry) for entry in row] for row in plane] for plane in coefficients], scale


def _split_cube(parent: _Cube) -> tuple[_Cube, _Cube]:
    size = _DEGREE + 1
    children = tuple([[[0] * size for _ in range(size)] for _ in range(size)] for _ in range(2))
    for i, plane in enumerate(parent):
        for j, row in enumerate(plane):
            # Rotate axes so the next bisection uses a different coordinate.
            for child, half in zip(children, _split_line(row), strict=True):
                for k, entry in enumerate(half):
                    child[k][i][j] = entry
    return children[0], children[1]


def _check_dual(control: _Cube, scale: int) -> int:
    todo = [(control, _CAP.numerator * scale, 0)]
    boxes = 0
    while todo:
        grid, limit, depth = todo.pop()
        if max(max(row) for plane in grid for row in plane) * _CAP.denominator <= limit:
            boxes += 1
            continue
        if depth == 42:
            raise ValueError("the dual cap was not certified")
        todo.extend((child, limit << _DEGREE, depth + 1) for child in _split_cube(grid))
    return boxes


def main() -> None:
    sympy = import_module("sympy")
    _check_low_dimensions(sympy)
    scale_factor = _uniform_product_square(4) / _product_mean(4)
    upper = scale_factor * _primal()
    boxes = _check_dual(*_dual_net(sympy))
    lower = scale_factor * sum((w * m for w, m in zip(_DUAL, _MOMENTS, strict=True)), Fraction()) / _CAP
    baseline = scale_factor / _product_mean(4)
    assert baseline == Fraction(33, 56) and lower > baseline and upper / lower < Fraction(201, 200)
    assert upper == Fraction(65580234907450, 99234380584647)
    print(f"certified_boxes={boxes} tetrahedron_lower={float(lower):.9f} tetrahedron_upper={float(upper):.9f}")
    print(f"tetrahedron_relative_gap={float(upper / lower - 1):.6%}")


if __name__ == "__main__":
    main()
