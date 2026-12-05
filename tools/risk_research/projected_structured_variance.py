"""Bound all paired-moment variances from a bounded Gaussian scale mixture."""

from __future__ import annotations

from math import ceil, comb, factorial
from typing import Any

import sympy as sp

from tools.risk_research.projected_moment_benchmark import R
from tools.risk_research.projected_paired_variance_envelopes import (
    GAUSSIAN,
    MIXTURE,
    ORDER,
    difference_moments,
    kurtosis,
    radii,
)


def variance_bounds(cap: Any, low: Any, high: Any) -> tuple[Any, Any]:
    """Bound variances of pair-mean and half-difference powers up to ORDER."""

    def factor(k: int) -> Any:
        return R(factorial(2 * k), 2**k * factorial(k))

    upper = [R(1)] + [factor(k) * cap ** (k - 1) * high for k in range(1, ORDER + 1)]
    p = sp.Matrix(
        [
            sum(comb(2 * k, 2 * j) * upper[j] for j in range(k + 1)) if k else 0
            for k in range(ORDER + 1)
        ]
    )
    e = sp.Matrix(
        [
            upper[k] - (factor(k // 2) * low ** (k // 2)) ** 2
            if k and k % 2 == 0
            else 0
            for k in range(ORDER + 1)
        ]
    )
    return p, e


def structured_radius(
    components: tuple[tuple[Any, Any], ...],
) -> tuple[float, float, int, int]:
    """Compare the radius coefficient and pilot block sizes."""
    noise = difference_moments(components)
    cap = max(variance for _, variance in components) / 2
    mean = noise[2]
    p, e = variance_bounds(cap, mean, mean)
    p, e = p.applyfunc(sp.sqrt), e.applyfunc(sp.sqrt)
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
    radius = max(matrix * (p + envelope * e))
    ratio = cap / mean
    structured_block = ceil(16 * (3 * ratio - 1))
    generic_block = 2 * ceil(8 * (kurtosis(noise, 6) + 1))
    return float(ratio), float(radius), structured_block, generic_block


def main() -> None:
    print(
        "noise max_scale_ratio oracle_feature_radius structured_radius structured_block generic_block_D6"
    )
    for label, law in (("Gaussian", GAUSSIAN), ("mixture", MIXTURE)):
        ratio, radius, structured, generic = structured_radius(law)
        print(
            label,
            f"{ratio:.6f}",
            f"{radii(law)[1]:.6f}",
            f"{radius:.6f}",
            structured,
            generic,
        )


if __name__ == "__main__":
    main()
