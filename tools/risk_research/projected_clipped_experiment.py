"""Test a clipped paired contrast with a scale-mixture moment envelope."""

from __future__ import annotations

import argparse
from functools import cache
from math import comb, factorial, log, sqrt
from typing import Any

import numpy as np  # type: ignore[import-not-found,unused-ignore]
import sympy as sp

from tools.risk_research.projected_moment_benchmark import CHARTS, R, X, integrate
from tools.risk_research.projected_noise_calibration import residual_model
from tools.risk_research.projected_pair_moment_experiment import draw_pair_values
from tools.risk_research.projected_paired_variance_envelopes import (
    GAUSSIAN,
    MIXTURE,
    ORDER,
    difference_moments,
)
from tools.risk_research.projected_scalar_moment_bounds import gaussian_product
from tools.risk_research.projected_two_pilot_allocation import (
    MAIN_BLOCKS,
    VARIANCE_BLOCKS,
    reference_coefficients,
)

ERROR = 0.02


def bernstein_bound(polynomial: Any, segments: int = 8) -> Any:
    """Bound the absolute polynomial over [-1, 1] by Bernstein coefficients."""
    if not polynomial:
        return R(0)
    bound = R(0)
    for i in range(segments):
        lo = -1 + R(2 * i, segments)
        local = sp.Poly(polynomial.subs(X, lo + R(2, segments) * X), X)
        degree = local.degree()
        for j in range(degree + 1):
            coefficient = sum(
                local.nth(k) * R(comb(j, k), comb(degree, k)) for k in range(j + 1)
            )
            bound = max(bound, abs(coefficient))
    return bound


def known_law_envelope(
    mean: Any, difference: Any, law: tuple[tuple[Any, Any], ...]
) -> float:
    """Bound the conditional fourth moment when the raw noise law is specified."""
    p = sum(coefficient * X**k for k, coefficient in enumerate(mean))
    q = sum(coefficient * X**k for k, coefficient in enumerate(difference))

    @cache
    def noise_moment(a: int, b: int) -> Any:
        return sum(
            weight_u * weight_v * gaussian_product(a, b, (u + v) / 4, (u - v) / 4)
            for weight_u, u in law
            for weight_v, v in law
        )

    coefficients = [sp.Integer(0)] * (4 * ORDER + 1)
    for j in range(5):
        coefficient = (-1) ** (4 - j) * comb(4, j)
        for (a,), p_coefficient in sp.Poly(p**j, X).terms():
            for (b,), q_coefficient in sp.Poly(q ** (4 - j), X).terms():
                for k in range(a + 1):
                    coefficients[k] += (
                        coefficient
                        * p_coefficient
                        * q_coefficient
                        * comb(a, k)
                        * noise_moment(a - k, b)
                    )
    conditional = sum(value * X**k for k, value in enumerate(coefficients))
    return float(bernstein_bound(conditional))


def reference(
    law: tuple[tuple[Any, Any], ...],
) -> tuple[Any, Any, float, tuple[float, ...]]:
    """Return the pilot contrast rows, curvature bound and two fourth-moment envelopes."""
    _, residual, _, _ = residual_model(ORDER)
    contrast = sp.zeros(1, 1).row_join(residual[-1, :])
    curvature = sum(
        (k * (k - 1) + 4 * k) * abs(contrast[k]) for k in range(1, ORDER + 1)
    )
    noise = difference_moments(law)
    latent = [
        sum(integrate(X**k, lo, hi, mass) for lo, hi, mass, _ in CHARTS)
        for k in range(ORDER + 1)
    ]

    def convolution(moments: list[Any]) -> Any:
        return sp.Matrix(
            ORDER + 1,
            ORDER + 1,
            lambda k, j: comb(k, j) * moments[k - j] if j <= k else 0,
        )

    mean = contrast * convolution(noise).inv()
    even = sp.diag(*(1 if k % 2 == 0 else 0 for k in range(ORDER + 1)))
    difference = mean * convolution(latent) * even
    centered = sum(mean[k] * X**k for k in range(ORDER + 1)) - difference[0]
    cap = max(variance for _, variance in law) / 2

    def power_norm(k: int) -> float:
        if not k:
            return 1.0
        gaussian_factor = R(factorial(4 * k), 2 ** (2 * k) * factorial(2 * k))
        return sqrt(sqrt(float(gaussian_factor * cap ** (2 * k - 1) * noise[2])))

    mean_norm = sum(
        float(bernstein_bound(centered.diff(X, k) / factorial(k))) * power_norm(k)
        for k in range(ORDER + 1)
    )
    difference_norm = sum(
        float(abs(difference[k])) * power_norm(k) for k in range(1, ORDER + 1)
    )
    structured = (mean_norm + difference_norm) ** 4
    _, main, uncertainty = reference_coefficients(law)
    variance = main**2 / (4 * MAIN_BLOCKS)
    difference_variance = (uncertainty * variance / 4) ** 2 / (2 * VARIANCE_BLOCKS)
    oracle = 2 * difference_variance - variance**2
    calibrated = known_law_envelope(mean, difference, law)
    return (
        list(mean),
        list(difference),
        float(curvature),
        (oracle, calibrated, structured),
    )


def experiment(
    pairs: int,
    tilt: float,
    mixture: bool,
    pilot: tuple[Any, Any, float, tuple[float, ...]],
    seed: int,
    replicates: int,
) -> tuple[float, ...]:
    """Return rejection rates for the three envelopes and the coarse support case."""
    mean, difference, curvature, envelopes = pilot
    mean_coefficients = np.array(mean, dtype=float)
    difference_coefficients = np.array(difference, dtype=float)
    confidence = log(4 / ERROR)
    range_constant = 14 * confidence / (3 * (pairs - 1))
    thresholds = tuple((3 * 27 * u / (256 * range_constant)) ** 0.25 for u in envelopes)
    counts = [0] * 4
    rng = np.random.default_rng(seed)
    for _ in range(replicates):
        values, differences = draw_pair_values(rng, pairs, tilt, mixture)
        scalar = np.polynomial.polynomial.polyval(
            values, mean_coefficients
        ) - np.polynomial.polynomial.polyval(differences, difference_coefficients)
        for i, (moment, threshold) in enumerate(zip(envelopes, thresholds)):
            clipped = np.clip(scalar, -threshold, threshold)
            radius = (
                sqrt(2 * float(clipped.var(ddof=1)) * confidence / pairs)
                + range_constant * threshold
                + 27 * moment / (256 * threshold**3)
            )
            absolute_mean = abs(float(clipped.mean()))
            counts[i] += absolute_mean > radius
            if i == 2:
                counts[3] += absolute_mean > radius + curvature * 0.001**2 / 2
    return tuple(count / replicates for count in counts)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=127087)
    parser.add_argument("--replicates", type=int, default=128)
    args = parser.parse_args()
    if args.replicates < 1:
        parser.error("--replicates must be positive")
    for label, law in (("Gaussian", GAUSSIAN), ("mixture", MIXTURE)):
        pilot = reference(law)
        print(label, "envelopes", *(f"{value:.9f}" for value in pilot[3]))
        print("pairs tilt oracle known_noise structured structured_coarse_support")
        for pairs in (32768, 131072, 524288):
            for tilt in (0.0, 0.15):
                rates = experiment(
                    pairs, tilt, label == "mixture", pilot, args.seed, args.replicates
                )
                print(pairs, tilt, *(f"{rate:.6f}" for rate in rates))


if __name__ == "__main__":
    main()
