"""Replay the limiting interval design with independent endpoint uncertainty."""

from fractions import Fraction
from importlib import import_module
from math import sqrt
from typing import Any


def _exact_polynomial(sympy: Any, degree: int) -> Fraction:
    x = sympy.Symbol("x")
    legendre = sympy.legendre(degree + 1, x)
    derivative = legendre.diff(x)
    previous = sympy.legendre(degree, x).diff(x)
    assert sympy.Poly(sympy.gcd(derivative, previous), x).degree() == 0
    numerator = 1 - derivative**2 / derivative.subs(x, 1) ** 2
    certificate, remainder = sympy.div(numerator, 1 - x**2, x)
    assert remainder == 0 and sympy.Poly(certificate, x).degree() == 2 * degree - 2
    ratio = sympy.integrate(derivative**2, (x, -1, 1)) / (2 * derivative.subs(x, 1) ** 2)
    expected = Fraction(2, (degree + 1) * (degree + 2))
    assert Fraction(str(ratio)) == expected
    return (degree - 1) * (1 - expected)


def _transfer(np: Any, special: Any, degree: int) -> tuple[float, float]:
    node, gaussian_weights = special.roots_jacobi(degree, 1, 1)
    sites = (1 + node) / 2
    gaussian_weights = gaussian_weights / gaussian_weights.sum()
    powers = np.arange(2 * degree - 1)
    np.testing.assert_allclose(gaussian_weights @ (sites[:, None] ** powers),
                               6 / ((powers + 2) * (powers + 3)), atol=1e-13)
    masses = gaussian_weights / (sites * (1 - sites))
    masses = masses / masses.sum()
    order = degree + 1
    coefficients = np.zeros(order + 1)
    coefficients[-1] = 1
    lobatto = 1 / (order * (order + 1) * np.polynomial.legendre.legval(node, coefficients) ** 2)
    np.testing.assert_allclose(lobatto.sum(), 1 - 2 / (order * (order + 1)), atol=1e-13)
    np.testing.assert_allclose(masses, lobatto / lobatto.sum(), atol=1e-13)

    def moments(points: Any, weights: Any) -> tuple[Any, Any]:
        polynomials = np.polynomial.legendre.legvander(2 * points - 1, degree - 2)
        proper = (points * (1 - points))[:, None] * polynomials
        endpoint = np.column_stack((1 - points, points))
        return proper.T @ (weights[:, None] * proper), proper.T @ (weights[:, None] * endpoint)

    quadrature_sites, quadrature_weights = np.polynomial.legendre.leggauss(degree + 2)
    gram, cross = moments((1 + quadrature_sites) / 2, quadrature_weights / 2)
    information, response = moments(sites, masses)
    uniform_transfer = np.linalg.solve(gram, cross)
    chosen_transfer = np.linalg.solve(information, response)
    np.testing.assert_allclose(chosen_transfer, uniform_transfer, atol=1e-10)
    return float(np.trace(np.linalg.solve(information, gram))), float(np.linalg.norm(chosen_transfer - uniform_transfer))


def _quadratic_transition() -> None:
    print("quadratic_endpoint_noise_scale active_sites left_site scaled_centered_risk_gap")
    for scale in (0, 8, 10, 100):
        transfer = max(Fraction(1, 2), Fraction(3 * scale - 4, 4 * scale + 8))
        proper = 1 / (1 + 2 * transfer)
        left = (1 - sqrt(float(1 - 2 * proper))) / 2
        variance = Fraction(2, 15) / proper**2
        penalty = scale * Fraction(4, 15) * (transfer - Fraction(3, 4)) ** 2
        gap = Fraction(5, 6) - variance - penalty
        if scale >= 8:
            assert gap == Fraction(5, 3 * (scale + 2))
        print(scale, 1 if left == 0.5 else 2, f"{left:.8f}", scale * gap)


def main() -> None:
    np = import_module("numpy")
    sympy = import_module("sympy")
    special = import_module("scipy.special")
    print("degree sites exact_interior_coefficient transfer_error")
    for degree in range(2, 11):
        exact = _exact_polynomial(sympy, degree)
        coefficient, error = _transfer(np, special, degree)
        np.testing.assert_allclose(coefficient, float(exact), atol=1e-10)
        print(degree, degree, exact, f"{error:.3g}")
    _quadratic_transition()


if __name__ == "__main__":
    main()
