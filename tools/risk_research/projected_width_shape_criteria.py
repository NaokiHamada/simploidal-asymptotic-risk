"""Exact reciprocal moment diagnostics for compact symmetric shapes."""

from __future__ import annotations

from math import comb, factorial
from typing import Any

import sympy as sp

from tools.risk_research.projected_moment_benchmark import R
from tools.risk_research.projected_width_quadrature_alias import reciprocal_moments


def beta_even(order: int, alpha: Any) -> Any:
    """Return the even moment of the symmetric beta density on [-1, 1]."""
    return sp.rf(R(1, 2), order) / sp.rf(alpha + R(3, 2), order)


def uniform_even(order: int) -> Any:
    """Return the even moment of the unit half-width uniform law."""
    return R(1, 2 * order + 1)


def triangular_even(order: int) -> Any:
    """Return the even moment of the average of two unit uniforms."""
    return sum(
        comb(2 * order, 2 * k) * uniform_even(k) * uniform_even(order - k)
        for k in range(order + 1)
    ) / 2 ** (2 * order)


def narrow_mixture_even(order: int, broad_weight: Any) -> Any:
    """Return the even moment for uniform half-widths one and one tenth."""
    return (broad_weight + (1 - broad_weight) * R(1, 10) ** (2 * order)) * uniform_even(
        order
    )


def diagnostics(even_moments: list[Any], scales: int) -> tuple[list[Any], int]:
    """Return leading Gram determinants and the nonsingular width exponent."""
    moments = reciprocal_moments(
        [R(2**k, factorial(2 * k)) * value for k, value in enumerate(even_moments)]
    )
    determinants = [
        sp.Matrix(r + 1, r + 1, lambda i, j: moments[i + j]).det()
        for r in range(1, scales + 1)
    ]
    for r, determinant in enumerate(determinants, 1):
        if not determinant:
            return determinants, 0
        if determinant < 0:
            return determinants, 8 * r
    return determinants, 8 * scales


def main() -> None:
    scales = 3
    orders = range(2 * scales + 1)
    shapes = (
        ("arcsine", [beta_even(r, R(-1, 2)) for r in orders]),
        ("uniform", [uniform_even(r) for r in orders]),
        ("semicircle", [beta_even(r, R(1, 2)) for r in orders]),
        ("triangular", [triangular_even(r) for r in orders]),
        ("broad_weight_2_3", [narrow_mixture_even(r, R(2, 3)) for r in orders]),
        ("broad_weight_1_10", [narrow_mixture_even(r, R(1, 10)) for r in orders]),
    )
    print(
        "shape reciprocal_det_1 reciprocal_det_2 reciprocal_det_3 exponent_against_gaussian_null"
    )
    for label, moments in shapes:
        determinants, exponent = diagnostics(moments, scales)
        print(label, *(f"{float(value):.8g}" for value in determinants), exponent)


if __name__ == "__main__":
    main()
