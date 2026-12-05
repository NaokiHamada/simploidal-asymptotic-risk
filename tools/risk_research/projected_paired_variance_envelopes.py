"""Quantify coordinatewise moment radii and variance-pilot costs."""

from __future__ import annotations

from math import comb, factorial
from typing import Any

import sympy as sp

from tools.risk_research.projected_moment_benchmark import CHARTS, R, X, integrate

ORDER = 7
GAUSSIAN = ((R(1), R(3, 25) ** 2),)
NARROW_VARIANCE = R(2, 25) ** 2
BROAD_VARIANCE = (R(3, 25) ** 2 - R(17, 20) * NARROW_VARIANCE) / R(3, 20)
MIXTURE = ((R(17, 20), NARROW_VARIANCE), (R(3, 20), BROAD_VARIANCE))


def difference_moments(components: tuple[tuple[Any, Any], ...]) -> list[Any]:
    """Compute exact raw moments of a half difference."""
    moments = []
    for k in range(4 * ORDER + 1):
        if k % 2:
            moments.append(sp.Integer(0))
            continue
        factor = R(factorial(k), 2 ** (k // 2) * factorial(k // 2))
        moments.append(
            factor
            * sum(
                mass_a * mass_b * ((variance_a + variance_b) / 4) ** (k // 2)
                for mass_a, variance_a in components
                for mass_b, variance_b in components
            )
        )
    return moments


def feature_variance(moments: list[Any], order: int) -> Any:
    return moments[2 * order] - moments[order] ** 2


def kurtosis(moments: list[Any], order: int) -> Any:
    """Return the centered kurtosis of the selected power."""
    mean = moments[order]
    fourth = sum(comb(4, j) * (-mean) ** (4 - j) * moments[j * order] for j in range(5))
    return fourth / feature_variance(moments, order) ** 2


def radii(components: tuple[tuple[Any, Any], ...]) -> tuple[float, float]:
    """Compare common and featurewise radii at nominal population moments."""
    noise = difference_moments(components)
    latent = [
        sum(integrate(X**k, lo, hi, mass) for lo, hi, mass, _ in CHARTS)
        for k in range(2 * ORDER + 1)
    ]
    projected = [
        sum(comb(k, j) * latent[j] * noise[k - j] for j in range(k + 1))
        for k in range(2 * ORDER + 1)
    ]
    p_sd = sp.Matrix(
        [sp.sqrt(feature_variance(projected, k)) for k in range(ORDER + 1)]
    )
    e_sd = sp.Matrix(
        [
            sp.sqrt(feature_variance(noise, k)) if k % 2 == 0 else 0
            for k in range(ORDER + 1)
        ]
    )
    matrix = (
        sp.Matrix(
            ORDER + 1,
            ORDER + 1,
            lambda k, j: comb(k, j) * noise[k - j] if j <= k else 0,
        )
        .inv()
        .applyfunc(abs)
    )
    envelope = sp.Matrix(
        ORDER + 1, ORDER + 1, lambda k, j: comb(k, j) if 1 <= j <= k else 0
    )
    common = max(matrix * sp.ones(ORDER + 1, 1)) * (
        max(p_sd) + (2**ORDER - 1) * max(e_sd)
    )
    coordinatewise = max(matrix * (p_sd + envelope * e_sd))
    return float(common), float(coordinatewise)


def main() -> None:
    print(
        "noise  kurtosis_D2  kurtosis_D4  kurtosis_D6  uniform_radius  coordinate_radius"
    )
    for label, law in (("Gaussian", GAUSSIAN), ("mixture", MIXTURE)):
        noise = difference_moments(law)
        values = (*(float(kurtosis(noise, j)) for j in (2, 4, 6)), *radii(law))
        print(label, *(f"{value:.6f}" for value in values))


if __name__ == "__main__":
    main()
