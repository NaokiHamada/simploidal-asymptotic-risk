"""Exact linearized geometry risk with estimated uniform-interval supports."""

from __future__ import annotations

from math import comb, factorial
from typing import Any

import sympy as sp

from tools.risk_research.projected_moment_benchmark import (
    CHARTS,
    TRANSVERSE_SD,
    R,
    X,
    integrate,
)

MARGINAL_ORDERS = tuple(range(1, 6))
MIXED_ORDERS = tuple(range(6))


def uniform_moment(lo: Any, hi: Any, order: int) -> Any:
    """Return the power moment of a uniform interval."""
    return sum(lo ** (order - j) * hi**j for j in range(order + 1)) / (order + 1)


def influence_matrices() -> tuple[Any, Any, Any]:
    """Return the marginal, mixed, and prediction matrices."""
    a, b, c, d, mass = parameters = sp.symbols("a b c d mass")
    weights = (mass, 1 - mass)
    values = dict(zip(parameters, (*CHARTS[0][:2], *CHARTS[1][:2], CHARTS[0][2])))
    intervals = ((a, b), (c, d))
    marginal = sp.Matrix(
        [
            sum(
                w * uniform_moment(lo, hi, k) for w, (lo, hi) in zip(weights, intervals)
            )
            for k in MARGINAL_ORDERS
        ]
    )
    design = sp.Matrix(
        [
            [
                w * uniform_moment(lo, hi, k + j)
                for w, (lo, hi) in zip(weights, intervals)
                for j in range(3)
            ]
            for k in MIXED_ORDERS
        ]
    )
    truth = sp.Matrix([value for chart in CHARTS for value in chart[3]])
    density_inverse = marginal.jacobian(parameters).subs(values).inv()
    mixed_inverse = design.subs(values).inv()
    design_derivative = (design * truth).jacobian(parameters).subs(values)
    gram = sp.diag(design[:3, :3], design[:3, 3:]).subs(values)
    return -mixed_inverse * design_derivative * density_inverse, mixed_inverse, gram


def hermite_product(k: int, l: int, projected_sd: Any) -> Any:
    """Return the conditional product mean of two deconvolved Hermite polynomials."""
    return sum(
        comb(k, j)
        * comb(l, j)
        * factorial(j)
        * projected_sd ** (2 * j)
        * X ** (k + l - 2 * j)
        for j in range(1 + min(k, l))
    )


def covariance(
    projected_sd: Any,
    marginal_orders: tuple[int, ...] = MARGINAL_ORDERS,
    mixed_orders: tuple[int, ...] = MIXED_ORDERS,
) -> Any:
    """Return the complete per-row covariance of the selected moments."""
    indices = [(k, 0) for k in marginal_orders] + [(k, 1) for k in mixed_orders]
    mean = sp.zeros(len(indices), 1)
    second = sp.zeros(len(indices))
    for lo, hi, mass, coeffs in CHARTS:
        chart = sum(value * X**j for j, value in enumerate(coeffs))
        response = [sp.Integer(1), chart, chart**2 + TRANSVERSE_SD**2]
        for i, (k, transverse) in enumerate(indices):
            mean[i] += integrate(X**k * response[transverse], lo, hi, mass)
            for j in range(i, len(indices)):
                l, next_transverse = indices[j]
                integrand = (
                    hermite_product(k, l, projected_sd)
                    * response[transverse + next_transverse]
                )
                second[i, j] += integrate(integrand, lo, hi, mass)
                if i != j:
                    second[j, i] = second[i, j]
    return second - mean * mean.T


def coefficients(projected_sd: Any) -> tuple[Any, Any, Any, Any]:
    """Return the support, mixed, and same-row covariance contributions."""
    marginal, mixed, gram = influence_matrices()
    sigma = covariance(projected_sd)
    k = len(MARGINAL_ORDERS)
    xx, xy, yy = sigma[:k, :k], sigma[:k, k:], sigma[k:, k:]
    adjusted = yy - xy.T * xx.inv() * xy
    return (
        sp.trace(gram * marginal * xx * marginal.T),
        sp.trace(gram * mixed * yy * mixed.T),
        sp.trace(gram * marginal * xy * mixed.T),
        sp.trace(gram * mixed * adjusted * mixed.T),
    )


def main() -> None:
    print(
        "projected_sd  support  mixed_only  same_rows  optimal_split  known_support_adjusted"
    )
    for projected_sd in (R(0), R(1, 20), R(3, 25)):
        a, b, cross, adjusted = coefficients(projected_sd)
        values = (a, b, a + b + 2 * cross, a + b + 2 * sp.sqrt(a * b), adjusted)
        print(
            f"{float(projected_sd):.2f}", *(f"{float(value):.6f}" for value in values)
        )


if __name__ == "__main__":
    main()
