"""Verify the conic-anchor Jacobian and its repeated-line scaling."""

from fractions import Fraction
from importlib import import_module
from itertools import product
from math import log
from typing import Any

from .fifth_degree_hybrid_triangle_demo import _risk, _symbolic_geometry


def _weighted_scaling(sympy: Any) -> None:
    r, x, y, z, u, v, g2, g1, g0 = sympy.symbols("r x y z u v g2 g1 g0")
    poly = (x + r * u * y + r * v) ** 2 + r**2 * (g2 * y**2 + g1 * y + g0)
    weighted = x * y * (1 - x - y) * poly
    near = z * y * (1 - r * z - y) * ((z + u * y + v) ** 2 + g2 * y**2 + g1 * y + g0)
    assert sympy.expand(weighted.subs(x, r * z) - r**3 * near) == 0
    eta0, eta1, q = Fraction(49, 100), Fraction(3, 4), 10
    eta = ((q - 1) * eta0 + eta1) / q
    assert Fraction(1, 2) < eta < Fraction(9, 16) and 8 - 12 * eta > -1
    print("projection_exponent", eta, "radial_exponent", 8 - 12 * eta)


def _uniform_comparison(np: Any, sympy: Any) -> None:
    _, _, gram = _symbolic_geometry(np, sympy)
    rng = np.random.default_rng(20261206)
    points = rng.dirichlet(np.ones(3), size=(4096, 14))[..., :2]
    print("rows median_risk 90th_percentile 99th_percentile")
    previous = np.full(len(points), np.inf)
    for rows in (8, 9, 10, 12, 13, 14):
        risk = _risk(np, points[:, :rows], gram)
        assert np.all(risk <= previous * (1 + 1e-10))
        previous = risk
        print(rows, *(f"{value:.6g}" for value in np.quantile(risk, [0.5, 0.9, 0.99])))

    rows = np.array(list(product((1.0, 1.5, 2.0), (0.15, 0.25, 0.4, 0.55, 0.65)))[:-1])
    radii = (1e-3, 5e-4, 2e-4)
    conditional = []
    for radius in radii:
        design = rows * np.array([radius, 1])
        conditional.append(float(_risk(np, design, gram)))
    slope = log(conditional[-1] / conditional[-2]) / log(radii[-2] / radii[-1])
    assert abs(slope - 6) < 0.02
    print("side_strip_row_count", len(rows), "conditional_growth", f"{slope:.7f}")

    def proved_moments(n: int) -> Fraction:
        return min(Fraction(n - 5, 4) + Fraction(1, 8), Fraction(n, 6))

    assert proved_moments(12) <= 2 < proved_moments(13)
    assert all(proved_moments(n) == Fraction(n, 6) for n in range(14, 31))


def main() -> None:
    sympy = import_module("sympy")
    u, v, g2, g1, g0 = sympy.symbols("u v g2 g1 g0")
    parameters = (u, v, g2, g1, g0)
    y = tuple(sympy.Rational(value, 24) for value in (5, 6, 7, 8, 9))
    signs = (1, 1, 1, -1, -1)
    s = tuple(
        sign * sympy.sqrt(-(g2 * ordinate**2 + g1 * ordinate + g0))
        for ordinate, sign in zip(y, signs, strict=True)
    )
    x = sympy.Matrix([-u * ordinate - v + root for ordinate, root in zip(y, s, strict=True)])
    epsilon = sympy.symbols("epsilon", positive=True)
    substitutions = {u: 0, v: -sympy.Rational(1, 4), g2: 0, g1: 0, g0: -epsilon**2}
    derivative = x.jacobian(parameters).subs(substitutions)
    roots = sympy.Matrix(s).subs(substitutions)
    numerator = sympy.Matrix(
        [[2 * root * ordinate, 2 * root, ordinate**2, ordinate, 1]
         for root, ordinate in zip(roots, y, strict=True)]
    )
    denominator = sympy.prod(-2 * root for root in roots)
    assert derivative == sympy.diag(*[-1 / (2 * root) for root in roots]) * numerator
    jacobian = sympy.factor(numerator.det() / denominator)
    assert sympy.simplify(derivative.det() - jacobian) == 0
    scaled = sympy.simplify(abs(jacobian) * epsilon**3)
    assert scaled.is_Rational and scaled > 0
    print("sqrt_minus_constant absolute_jacobian scaled_jacobian")
    for scale in (sympy.Rational(1, 20), sympy.Rational(1, 200), sympy.Rational(1, 2000)):
        points = x.subs(substitutions).subs(epsilon, scale)
        assert all(xx > 0 and yy > 0 and xx + yy < 1 for xx, yy in zip(points, y, strict=True))
        value = abs(jacobian.subs(epsilon, scale))
        assert value * scale**3 == scaled
        print(scale, value, scaled)
    _weighted_scaling(sympy)
    _uniform_comparison(import_module("numpy"), sympy)


if __name__ == "__main__":
    main()
