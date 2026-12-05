"""Allocate two pilot stages for a scalar paired-moment certificate."""

from __future__ import annotations

from functools import cache
from math import comb, sqrt
from typing import Any

import sympy as sp

from tools.risk_research.projected_moment_benchmark import CHARTS, X, integrate
from tools.risk_research.projected_noise_calibration import residual_model
from tools.risk_research.projected_paired_variance_envelopes import (
    GAUSSIAN,
    MIXTURE,
    ORDER,
    difference_moments,
    feature_variance,
)
from tools.risk_research.projected_scalar_moment_bounds import gaussian_product

MOMENT_BLOCKS = 53
VARIANCE_BLOCKS = 35
MAIN_BLOCKS = 33


def reference_coefficients(
    components: tuple[tuple[Any, Any], ...],
) -> tuple[float, float, float]:
    """Calculate the three allocation constants at the reference population moments."""
    _, residual, _, _ = residual_model(ORDER)
    contrast = sp.zeros(1, 1).row_join(residual[-1, :])
    noise = difference_moments(components)
    latent = [
        sum(integrate(X**k, lo, hi, mass) for lo, hi, mass, _ in CHARTS)
        for k in range(4 * ORDER + 1)
    ]

    @cache
    def paired_moment(p: int, q: int) -> Any:
        return sum(
            weight_a
            * weight_b
            * comb(p, j)
            * latent[j]
            * gaussian_product(p - j, q, (v_a + v_b) / 4, (v_a - v_b) / 4)
            for weight_a, v_a in components
            for weight_b, v_b in components
            for j in range(p + 1)
        )

    def convolution(moments: list[Any]) -> Any:
        return sp.Matrix(
            ORDER + 1,
            ORDER + 1,
            lambda k, j: comb(k, j) * moments[k - j] if j <= k else 0,
        )

    inverse = convolution(noise).inv()
    adjoint = contrast * inverse
    even = sp.diag(*(1 if k % 2 == 0 else 0 for k in range(ORDER + 1)))
    correction = adjoint * convolution(latent) * even
    support_bound = sp.Matrix(
        ORDER + 1, ORDER + 1, lambda k, j: comb(k, j) if 1 <= j <= k else 0
    )
    mean_moments = [paired_moment(k, 0) for k in range(2 * ORDER + 1)]
    p_sd = sp.Matrix(
        [sp.sqrt(feature_variance(mean_moments, k)) for k in range(ORDER + 1)]
    )
    e_sd = sp.Matrix(
        [
            sp.sqrt(feature_variance(noise, k)) if k % 2 == 0 else 0
            for k in range(ORDER + 1)
        ]
    )
    latent_sd = inverse.applyfunc(abs) * (p_sd + support_bound * e_sd)
    bias = (
        4
        * MOMENT_BLOCKS
        * (adjoint.applyfunc(abs) * convolution(list(e_sd)) * latent_sd)[0]
    )

    z, u = sp.symbols("z u")
    paired_polynomial = sum(
        adjoint[k] * z**k - correction[k] * u**k for k in range(ORDER + 1)
    )

    def expected(polynomial: Any) -> Any:
        return sum(
            coefficient * paired_moment(p, q)
            for (p, q), coefficient in sp.Poly(polynomial, z, u).terms()
        )

    centered = paired_polynomial - expected(paired_polynomial)
    true_variance = expected(centered**2)
    difference_variance = (expected(centered**4) + true_variance**2) / 2
    main = 2 * sqrt(float(MAIN_BLOCKS * true_variance))
    variance = (
        4
        * sqrt(float(2 * VARIANCE_BLOCKS * difference_variance))
        / float(true_variance)
    )
    return float(bias), main, variance


def allocation(
    total: int, bias: float, main: float, variance: float
) -> tuple[float, float, float]:
    """Optimize the conservative radius over continuous pilot and test counts."""

    def pilots(main_rows: float) -> tuple[float, float]:
        low, high = 0.0, main_rows / 2
        for _ in range(52):
            t = (low + high) / 2
            if 2 * t**1.5 + 2 * variance * t < variance * main_rows:
                low = t
            else:
                high = t
        t = (low + high) / 2
        s = sqrt(2 * bias / main) * main_rows**0.75 / (1 + variance / sqrt(t)) ** 0.25
        return s, t

    low, high = 0.0, float(total)
    for _ in range(52):
        n = (low + high) / 2
        s, t = pilots(n)
        if n + s + t < total:
            low = n
        else:
            high = n
    n = (low + high) / 2
    s, t = pilots(n)
    return s, t, bias / s + main * sqrt((1 + variance / sqrt(t)) / n)


def main() -> None:
    for label, law in (("Gaussian", GAUSSIAN), ("mixture", MIXTURE)):
        constants = reference_coefficients(law)
        print(label, "constants", *(f"{value:.8f}" for value in constants))
        for budget in (32768, 1_000_000, 100_000_000):
            s, t, radius = allocation(budget, *constants)
            print(budget, f"{s / budget:.6f}", f"{t / budget:.6f}", f"{radius:.9f}")


if __name__ == "__main__":
    main()
