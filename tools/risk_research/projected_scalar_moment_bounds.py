"""Compare component and scalar paired-moment confidence widths."""

from __future__ import annotations

from functools import cache
from math import comb
from typing import Any

import sympy as sp

from tools.risk_research.projected_moment_benchmark import CHARTS, R, X, integrate
from tools.risk_research.projected_noise_calibration import residual_model
from tools.risk_research.projected_paired_variance_envelopes import (
    GAUSSIAN,
    MIXTURE,
    ORDER,
    difference_moments,
    feature_variance,
)


@cache
def gaussian_product(p: int, q: int, variance: Any, cross_covariance: Any) -> Any:
    """Return the mixed moment of two centered Gaussian coordinates."""
    if p == 0:
        if q == 0:
            return R(1)
        if q % 2:
            return R(0)
        return (
            (q - 1) * variance * gaussian_product(0, q - 2, variance, cross_covariance)
        )
    value = R(0)
    if p >= 2:
        value += (
            (p - 1) * variance * gaussian_product(p - 2, q, variance, cross_covariance)
        )
    if q:
        value += (
            q
            * cross_covariance
            * gaussian_product(p - 1, q - 1, variance, cross_covariance)
        )
    return value


def scalar_variance(
    components: tuple[tuple[Any, Any], ...],
    latent: list[Any],
    mean_row: Any,
    difference_row: Any,
) -> Any:
    """Evaluate the variance of the scalar paired influence with its cross covariance."""

    def mixed(p: int, q: int) -> Any:
        return sum(
            mass_a
            * mass_b
            * comb(p, j)
            * latent[j]
            * gaussian_product(p - j, q, (v_a + v_b) / 4, (v_a - v_b) / 4)
            for mass_a, v_a in components
            for mass_b, v_b in components
            for j in range(p + 1)
        )

    indices = tuple(range(ORDER + 1))
    first = sp.Matrix([mixed(k, 0) for k in indices])
    second = sp.Matrix([mixed(0, k) for k in indices])
    covariance_mm = (
        sp.Matrix(ORDER + 1, ORDER + 1, lambda i, j: mixed(i + j, 0)) - first * first.T
    )
    covariance_dd = (
        sp.Matrix(ORDER + 1, ORDER + 1, lambda i, j: mixed(0, i + j))
        - second * second.T
    )
    covariance_md = sp.Matrix(ORDER + 1, ORDER + 1, mixed) - first * second.T
    return (
        mean_row * covariance_mm * mean_row.T
        + difference_row * covariance_dd * difference_row.T
        - 2 * mean_row * covariance_md * difference_row.T
    )[0]


def widths(components: tuple[tuple[Any, Any], ...]) -> tuple[Any, Any, Any, Any]:
    """Return tilt signal, curvature bound and reference width coefficients."""
    orders, residual, signal, _ = residual_model(ORDER)
    contrast = sp.zeros(1, 1).row_join(residual[-1, :])
    curvature_bound = 0
    for k in orders:
        curvature_bound += (k * (k - 1) + 4 * k) * abs(contrast[k])
    noise = difference_moments(components)
    latent = [
        sum(integrate(X**k, lo, hi, mass) for lo, hi, mass, _ in CHARTS)
        for k in range(2 * ORDER + 1)
    ]
    projected = [
        sum(comb(k, j) * latent[j] * noise[k - j] for j in range(k + 1))
        for k in range(2 * ORDER + 1)
    ]

    def convolution(moments: list[Any]) -> Any:
        return sp.Matrix(
            ORDER + 1,
            ORDER + 1,
            lambda k, j: comb(k, j) * moments[k - j] if j <= k else 0,
        )

    adjoint = contrast * convolution(noise).inv()
    even = sp.diag(*(1 if k % 2 == 0 else 0 for k in range(ORDER + 1)))
    correction = adjoint * convolution(latent) * even
    p_sd = sp.Matrix(
        [sp.sqrt(feature_variance(projected, k)) for k in range(ORDER + 1)]
    )
    d_sd = sp.Matrix(
        [
            sp.sqrt(feature_variance(noise, k)) if k % 2 == 0 else 0
            for k in range(ORDER + 1)
        ]
    )
    support_bound = sp.Matrix(
        ORDER + 1, ORDER + 1, lambda k, j: comb(k, j) if 1 <= j <= k else 0
    )
    coordinate_width = (adjoint.applyfunc(abs) * (p_sd + support_bound * d_sd))[0]
    scalar_width = sp.sqrt(scalar_variance(components, latent, adjoint, correction))
    return abs(R(3, 20) * signal[-1]), curvature_bound, coordinate_width, scalar_width


def main() -> None:
    print("noise tilt_signal curvature_bound coordinate_coefficient scalar_coefficient")
    for label, law in (("Gaussian", GAUSSIAN), ("mixture", MIXTURE)):
        print(label, *(f"{float(value):.9f}" for value in widths(law)))


if __name__ == "__main__":
    main()
