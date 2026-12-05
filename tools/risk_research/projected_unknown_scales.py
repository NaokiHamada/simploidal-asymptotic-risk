"""Exact inverse and conditioning for a two-point noise scale law."""

from __future__ import annotations

from math import comb
from typing import Any

import sympy as sp

from tools.risk_research.projected_moment_benchmark import R
from tools.risk_research.projected_paired_variance_envelopes import (
    BROAD_VARIANCE,
    NARROW_VARIANCE,
)


def inverse_scale_moments(moments: Any) -> Any:
    """Recover the two normalized variances and the larger-scale weight."""
    mean, second, third = moments
    variance = 2 * (second - mean**2)
    third_cumulant = 4 * (third - 3 * second * mean + 2 * mean**3)
    ratio = third_cumulant / variance
    separation = sp.sqrt(ratio**2 + 4 * variance)
    return sp.Matrix(
        [
            mean - (separation - ratio) / 2,
            mean + (separation + ratio) / 2,
            (1 - ratio / separation) / 2,
        ]
    )


def average_moments(a: Any, b: Any, weight: Any) -> Any:
    """Return moments of the average of two independent normalized scales."""

    def scale_moment(k: int) -> Any:
        return (1 - weight) * a**k + weight * b**k

    return sp.Matrix(
        [
            sum(
                comb(k, j) * scale_moment(j) * scale_moment(k - j) for j in range(k + 1)
            )
            / 2**k
            for k in (1, 2, 3)
        ]
    )


def main() -> None:
    parameters = sp.symbols("m1 m2 m3")
    inverse = inverse_scale_moments(parameters)
    derivative = inverse.jacobian(parameters)
    weight = R(3, 20)
    low_scale = NARROW_VARIANCE / BROAD_VARIANCE
    mean = (1 - weight) * low_scale + weight
    print(
        "relative_gap mixing_variance lower_condition upper_condition weight_condition"
    )
    for factor in (R(1), R(1, 2), R(1, 4), R(1, 8)):
        separation = factor * (1 - low_scale)
        low, high = mean - weight * separation, mean + (1 - weight) * separation
        moments = average_moments(low, high, weight)
        substitutions = dict(zip(parameters, moments))
        assert inverse.subs(substitutions) == sp.Matrix([low, high, weight])
        local = derivative.subs(substitutions)
        condition = [sum(abs(local[i, j]) for j in range(3)) for i in range(3)]
        print(
            f"{float(factor):.3f}",
            f"{float(weight * (1 - weight) * separation**2):.7f}",
            *(f"{float(value):.6f}" for value in condition),
        )


if __name__ == "__main__":
    main()
