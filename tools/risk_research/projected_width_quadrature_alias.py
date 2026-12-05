"""Exact Gaussian-quadrature moment aliases for a vanishing interval."""

from __future__ import annotations

from math import factorial
from typing import Any

import sympy as sp

from tools.risk_research.projected_moment_benchmark import R


def reciprocal_moments(multiplier: list[Any]) -> list[Any]:
    """Turn a reciprocal generating series into formal Laplace moments."""
    inverse = [R(1)]
    for k in range(1, len(multiplier)):
        inverse.append(-sum(multiplier[j] * inverse[k - j] for j in range(1, k + 1)))
    return [
        (-1) ** k * factorial(k) * coefficient for k, coefficient in enumerate(inverse)
    ]


def exponential_sum_moments(order: int) -> list[Any]:
    """Return moments from the reciprocal hyperbolic-sine series."""
    return reciprocal_moments([R(2**k, factorial(2 * k + 1)) for k in range(order + 1)])


def first_gap(scales: int) -> tuple[Any, Any]:
    """Return the quadrature gap and coefficient of the first observed mismatch."""
    moments = exponential_sum_moments(2 * scales)
    low = sp.Matrix(scales, scales, lambda i, j: moments[i + j])
    rhs = -sp.Matrix(moments[scales : 2 * scales])
    coefficients = (low.inv() * rhs).col_join(sp.ones(1, 1))
    high = sp.Matrix(scales + 1, scales + 1, lambda i, j: moments[i + j])
    gap = (coefficients.T * high * coefficients)[0]
    observed = -gap * R(
        factorial(4 * scales), 2 ** (2 * scales) * factorial(2 * scales)
    )
    return gap, observed


def main() -> None:
    assert exponential_sum_moments(3) == [R(1), R(1, 3), R(7, 45), R(31, 315)]
    print("noise_scales matched_through quadrature_gap first_observed_coefficient")
    for scales in (1, 2, 3, 4):
        gap, observed = first_gap(scales)
        assert gap > 0 and observed < 0
        print(scales, 4 * scales - 1, str(gap), str(observed))


if __name__ == "__main__":
    main()
