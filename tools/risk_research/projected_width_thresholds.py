"""Exact Bernstein certificates for Gaussian width moment thresholds."""

from __future__ import annotations

from math import comb, factorial, prod
from typing import Any

import sympy as sp

from tools.risk_research.projected_moment_benchmark import R


def _interval_value(poly: Any, lower: Any, upper: Any) -> tuple[Any, Any]:
    low = high = R(0)
    for coefficient in poly.all_coeffs():
        products = (low * lower, low * upper, high * lower, high * upper)
        low = min(products) + coefficient
        high = max(products) + coefficient
    return low, high


def certify_threshold(k: int) -> tuple[Any, Any]:
    """Enclose the variance floor and verify its supporting polynomial."""
    if k < 1:
        raise ValueError("The moment index must be positive.")

    shape, scale, root = sp.symbols("shape scale root")
    degree = 2 * k + 1
    hermite_squared_nodes = sp.Poly.from_list(
        [
            (-1) ** j * factorial(degree)
            // (2**j * factorial(j) * factorial(degree - 2 * j))
            for j in range(k + 1)
        ],
        shape,
    )
    root_poly = sp.Poly(hermite_squared_nodes.as_expr().subs(shape, root), root)
    (lower, upper), multiplicity = root_poly.intervals(eps=R(1, 10**30))[-1]
    assert multiplicity == 1 and lower > 0

    def reduce_at_root(expression: Any) -> Any:
        return sp.Poly(expression, root).rem(root_poly).as_expr()

    inner_nodes, remainder = sp.div(hermite_squared_nodes.as_expr(), shape - root, shape)
    assert reduce_at_root(remainder) == 0
    localizer = sp.Poly(shape * (root - shape) * inner_nodes**2, shape)
    gaussian_transform = sum(
        reduce_at_root(localizer.nth(j)) * prod(range(1, 2 * j, 2)) * scale**j
        for j in range(2 * k + 1)
    )
    tangent_height = factorial(degree) // 2

    quotient, remainder = sp.div(gaussian_transform, 1 - scale, scale)
    assert reduce_at_root(remainder) == 0
    quotient_poly = sp.Poly(quotient, scale)
    bernstein_degree = 2 * k - 1
    for i in range(bernstein_degree + 1):
        coefficient = sum(
            quotient_poly.nth(j) * R(comb(i, j), comb(bernstein_degree, j))
            for j in range(i + 1)
        )
        margin = reduce_at_root(tangent_height - coefficient)
        if i == bernstein_degree:
            assert margin == 0
        else:
            assert _interval_value(sp.Poly(margin, root), lower, upper)[0] > 0

    quotient, remainder = sp.div(
        tangent_height * (1 - scale) - gaussian_transform, (scale - 1) ** 2, scale
    )
    assert all(reduce_at_root(value) == 0 for value in sp.Poly(remainder, scale).all_coeffs())
    shifted_poly = sp.Poly(quotient.subs(scale, scale + 1), scale)
    assert shifted_poly.degree() == 2 * k - 2
    for coefficient in shifted_poly.all_coeffs():
        coefficient_at_root = sp.Poly(reduce_at_root(coefficient), root)
        assert _interval_value(coefficient_at_root, lower, upper)[0] > 0

    return 1 / upper, 1 / lower


def main() -> None:
    print("moment_index variance_floor boundary_exponent")
    for k in range(1, 11):
        lower, upper = certify_threshold(k)
        print(k, f"{float((lower + upper) / 2):.10f}", 8 * k + 4)


if __name__ == "__main__":
    main()
