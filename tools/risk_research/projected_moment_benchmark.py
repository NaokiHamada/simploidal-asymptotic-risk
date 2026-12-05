"""Exact two-chart projected-moment risk comparison."""

from __future__ import annotations

from math import comb, factorial
from typing import Any

import sympy as sp

R = sp.Rational
X = sp.Symbol("x")
CHARTS = (
    (-1, -R(7, 20), R(11, 20), (R(1, 5), R(3, 10), R(1, 5))),
    (R(1, 5), R(17, 20), R(9, 20), (-R(1, 10), R(1, 5), -R(3, 20))),
)
TRANSVERSE_SD = R(3, 20)
ORDERS = 8


def integrate(polynomial: Any, lo: Any, hi: Any, mass: Any) -> Any:
    """Integrate a polynomial against a constant chart density."""
    total = sum(
        coefficient * (hi ** (power + 1) - lo ** (power + 1)) / (power + 1)
        for (power,), coefficient in sp.Poly(polynomial, X).terms()
    )
    return total * mass / (hi - lo)


def risks(projected_sd: Any) -> tuple[Any, Any, Any]:
    """Return the three exact variance coefficients in table order."""
    design = sp.zeros(ORDERS, 6)
    gram = sp.zeros(6)
    second = sp.zeros(ORDERS)
    truth = sp.Matrix([item for _, _, _, row in CHARTS for item in row])
    for i, (lo, hi, mass, coeffs) in enumerate(CHARTS):
        chart = sum(value * X**j for j, value in enumerate(coeffs))
        for k in range(ORDERS):
            for j in range(3):
                design[k, 3 * i + j] = integrate(X ** (k + j), lo, hi, mass)
        for k in range(3):
            for j in range(3):
                gram[3 * i + k, 3 * i + j] = integrate(X ** (k + j), lo, hi, mass)
        for k in range(ORDERS):
            for l in range(k, ORDERS):
                conditional_product = sum(
                    comb(k, j)
                    * comb(l, j)
                    * factorial(j)
                    * projected_sd ** (2 * j)
                    * X ** (k + l - 2 * j)
                    for j in range(1 + min(k, l))
                )
                term = integrate(
                    (chart**2 + TRANSVERSE_SD**2) * conditional_product, lo, hi, mass
                )
                second[k, l] += term
                if k != l:
                    second[l, k] += term

    mean = design * truth
    covariance = second - mean * mean.T
    first_six = design[:6, :]
    square = first_six.inv().row_join(sp.zeros(6, ORDERS - 6))
    equal = (design.T * design).inv() * design.T
    weighted_normal = design.T * covariance.inv()
    gls = (weighted_normal * design).inv() * weighted_normal
    assert all(operator * design == sp.eye(6) for operator in (square, equal, gls))
    return tuple(sp.trace(gram * a * covariance * a.T) for a in (square, equal, gls))


def main() -> None:
    for sd in (R(0), R(1, 20), R(3, 25)):
        values = risks(sd)
        print(f"{float(sd):.2f}", *(f"{float(value):.6f}" for value in values))


if __name__ == "__main__":
    main()
