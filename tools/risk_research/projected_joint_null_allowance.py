"""Jointly bound the null mean under support and mixture-weight uncertainty."""

from __future__ import annotations

import argparse
from math import comb, log, sqrt
from typing import Any

import numpy as np  # type: ignore[import-not-found,unused-ignore]
import sympy as sp

from tools.risk_research.projected_clipped_experiment import ERROR, reference
from tools.risk_research.projected_density_diagnostic import marginal_jacobian
from tools.risk_research.projected_mixture_envelope import CENTER, bounds, supremum
from tools.risk_research.projected_moment_benchmark import R
from tools.risk_research.projected_null_envelope_experiment import SUPPORT_RADIUS
from tools.risk_research.projected_pair_moment_experiment import draw_pair_values
from tools.risk_research.projected_paired_variance_envelopes import (
    BROAD_VARIANCE,
    MIXTURE,
    NARROW_VARIANCE,
    ORDER,
    difference_moments,
)

HALF_WIDTH = R(3, 100)


def mean_bounds(adjoint: Any, half_width: Any) -> tuple[Any, Any, Any]:
    """Return the fourth bound and the separate and joint null mean allowances."""
    mixture = sp.Symbol("weight")
    noise = difference_moments(
        ((1 - mixture, NARROW_VARIANCE), (mixture, BROAD_VARIANCE))
    )
    transfer = sp.Matrix(
        ORDER + 1, ORDER + 1, lambda k, j: comb(k, j) * noise[k - j] if j <= k else 0
    )
    weighted = sp.Matrix(1, ORDER + 1, adjoint) * transfer
    slope = weighted[:, 1:] * marginal_jacobian(tuple(range(1, ORDER + 1)))
    low, high = CENTER - half_width, CENTER + half_width

    def absolute(polynomial: Any) -> Any:
        return max(
            supremum(polynomial, mixture, low, high),
            supremum(-polynomial, mixture, low, high),
        )

    first = SUPPORT_RADIUS * sum(absolute(derivative) for derivative in slope)
    second = (
        SUPPORT_RADIUS**2
        / 2
        * sum(
            (k * (k - 1) + 4 * k) * absolute(weighted[k]) for k in range(1, ORDER + 1)
        )
    )
    fourth, product = bounds((half_width,))[0][1:]
    curvature = sum(
        (k * (k - 1) + 4 * k) * abs(weighted[k].subs(mixture, CENTER))
        for k in range(1, ORDER + 1)
    )
    separate = SUPPORT_RADIUS**2 / 2 * curvature + product
    return fourth, separate, first + second


def experiment(
    pairs: int,
    tilt: float,
    weight: float,
    coefficients: tuple[Any, Any],
    allowances: tuple[Any, Any, Any],
    seed: int,
    replicates: int,
) -> tuple[float, float]:
    """Compare the two allowances on the same pair clouds."""
    mean, difference = (np.array(row, dtype=float) for row in coefficients)
    fourth, separate, joint = (float(value) for value in allowances)
    confidence = log(4 / ERROR)
    range_constant = 14 * confidence / (3 * (pairs - 1))
    threshold = (3 * 27 * fourth / (256 * range_constant)) ** 0.25
    deterministic = range_constant * threshold + 27 * fourth / (256 * threshold**3)
    counts = [0, 0]
    rng = np.random.default_rng(seed)
    for _ in range(replicates):
        values, differences = draw_pair_values(rng, pairs, tilt, True, weight)
        scalar = np.polynomial.polynomial.polyval(
            values, mean
        ) - np.polynomial.polynomial.polyval(differences, difference)
        clipped = np.clip(scalar, -threshold, threshold)
        radius = (
            sqrt(2 * float(clipped.var(ddof=1)) * confidence / pairs) + deterministic
        )
        absolute_mean = abs(float(clipped.mean()))
        counts[0] += absolute_mean > radius + separate
        counts[1] += absolute_mean > radius + joint
    return counts[0] / replicates, counts[1] / replicates


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=187469)
    parser.add_argument("--replicates", type=int, default=128)
    args = parser.parse_args()
    if args.replicates < 1:
        parser.error("--replicates must be positive")
    mean, difference, _, _ = reference(MIXTURE)
    allowances = mean_bounds(mean, HALF_WIDTH)
    print(
        "fourth separate_allowance joint_allowance",
        *(f"{float(v):.9f}" for v in allowances),
    )
    print("pairs weight tilt separate_rejection joint_rejection")
    for pairs in (262144, 524288):
        for weight in (0.12, 0.15, 0.18):
            for tilt in (0.0, 0.15):
                rates = experiment(
                    pairs,
                    tilt,
                    weight,
                    (mean, difference),
                    allowances,
                    args.seed,
                    args.replicates,
                )
                print(pairs, weight, tilt, *(f"{rate:.6f}" for rate in rates))


if __name__ == "__main__":
    main()
