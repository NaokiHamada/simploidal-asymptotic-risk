"""Construct exact low-order aliases for singleton Gaussian-scale deconvolution."""

from __future__ import annotations

from math import comb, factorial
from typing import Any

import sympy as sp

from tools.risk_research.projected_moment_benchmark import R

BASE_VARIANCE = R(1, 100)
EXTRA_VARIANCE = R(1, 25)
EXTRA_WEIGHT = R(1, 100000)


def gaussian_moment(order: int, variance: Any) -> Any:
    """Return a centered Gaussian moment."""
    if order % 2:
        return R(0)
    half = order // 2
    return R(factorial(order), 2**half * factorial(half)) * variance**half


def observe(latent: list[Any], noise: list[Any], order: int) -> Any:
    """Return the observed power moment by the binomial identity."""
    return sum(comb(order, j) * latent[j] * noise[order - j] for j in range(order + 1))


def monomial_integral(order: int) -> Any:
    """Integrate the power over [-1, 1]."""
    return R(0) if order % 2 else R(2, order + 1)


def alias(order: int) -> tuple[Any, Any]:
    """Return a density bound and the first tested unmatched even moment."""
    base_noise = [gaussian_moment(k, BASE_VARIANCE) for k in range(order + 3)]
    mix_noise = [
        (1 - EXTRA_WEIGHT) * moment + EXTRA_WEIGHT * gaussian_moment(k, EXTRA_VARIANCE)
        for k, moment in enumerate(base_noise)
    ]
    uniform = [monomial_integral(k) / 2 for k in range(order + 3)]
    target = [observe(uniform, base_noise, k) for k in range(order + 3)]
    corrected: list[Any] = []
    for k in range(order + 1):
        remaining = sum(comb(k, j) * corrected[j] * mix_noise[k - j] for j in range(k))
        corrected.append(target[k] - remaining)
    gram = sp.Matrix(order + 1, order + 1, lambda i, j: monomial_integral(i + j))
    coefficients = gram.inv() * sp.Matrix(corrected)
    error_bound = abs(coefficients[0] - R(1, 2)) + sum(
        abs(value) for value in coefficients[1:]
    )
    assert error_bound < R(1, 2)
    recovered = [
        sum(value * monomial_integral(j + k) for j, value in enumerate(coefficients))
        for k in range(order + 3)
    ]
    assert recovered[0] == 1
    assert all(observe(recovered, mix_noise, k) == target[k] for k in range(order + 1))
    return error_bound, observe(recovered, mix_noise, order + 2) - target[order + 2]


def main() -> None:
    print("matched_order density_sup_bound difference_at_next_even")
    for degree in (2, 4, 6, 8):
        print(degree, *(f"{float(value):.9g}" for value in alias(degree)))


if __name__ == "__main__":
    main()
