"""Test an independently learned clipping envelope with an unknown scale count."""

from __future__ import annotations

import argparse
from math import log, sqrt
from typing import Any

import numpy as np  # type: ignore[import-not-found,unused-ignore]

from tools.risk_research.projected_clipped_experiment import reference
from tools.risk_research.projected_moment_benchmark import R
from tools.risk_research.projected_moment_pilots import CHART_PARAMETERS, Array
from tools.risk_research.projected_paired_variance_envelopes import (
    BROAD_VARIANCE,
    MIXTURE,
    NARROW_VARIANCE,
)
from tools.risk_research.projected_scale_moment_envelope import (
    Majorant,
    evaluate_majorant,
    fourth_coefficients,
    optimize_majorant,
)
from tools.risk_research.projected_scale_pilot_budget import (
    odd_block_count,
    outward_radius,
)

BUDGET = 524288
PILOT = 32768
MAIN_ERROR = 0.03
THREE_SCALES = (
    (R(3, 4), NARROW_VARIANCE),
    (R(1, 5), (NARROW_VARIANCE + BROAD_VARIANCE) / 2),
    (R(1, 20), BROAD_VARIANCE),
)


def clip_reject(values: Array, envelope: float, delta: float) -> bool:
    """Return the two-sided clipped empirical Bernstein decision."""
    n = len(values)
    log_confidence = log(4 / delta)
    range_factor = 14 * log_confidence / (3 * (n - 1))
    bias_factor = 27 * envelope / 256
    threshold = sqrt(sqrt(3 * bias_factor / range_factor))
    clipped = np.clip(values, -threshold, threshold)
    radius = (
        sqrt(2 * float(clipped.var(ddof=1)) * log_confidence / n)
        + range_factor * threshold
        + bias_factor / threshold**3
    )
    return abs(float(clipped.mean())) > radius


def compare(
    law: tuple[tuple[Any, Any], ...],
    tilt: float,
    coefficient_vectors: tuple[Array, Array],
    certificate: Majorant,
    cap_only: float,
    seed: int,
    replicates: int,
) -> tuple[float, float, float, float]:
    """Compare a full cap-only sample and a split sample with a scale pilot."""
    rng = np.random.default_rng(seed)
    mean_coefficients, difference_coefficients = coefficient_vectors
    probabilities = np.array([float(weight) for weight, _ in law])
    scales = np.array([sqrt(float(variance)) for _, variance in law])
    actual_mean_scale = sum(
        weight * variance / BROAD_VARIANCE for weight, variance in law
    )
    blocks = odd_block_count(1)
    block_size = PILOT // blocks
    error = outward_radius(1, block_size)
    average_envelope = 0.0
    coverage = cap_rejects = pilot_rejects = 0
    for _ in range(replicates):
        chart = CHART_PARAMETERS[
            (rng.random(BUDGET) > CHART_PARAMETERS[0, 2]).astype(int)
        ]
        u = rng.random(BUDGET)
        location = 2 * u / (1 - tilt + np.sqrt((1 - tilt) ** 2 + 4 * tilt * u))
        x = chart[:, 0] + location * (chart[:, 1] - chart[:, 0])
        label = rng.choice(len(law), (2, BUDGET), p=probabilities)
        first, second = scales[label] * rng.standard_normal((2, BUDGET))
        mean = x + (first + second) / 2
        difference = (first - second) / 2
        pilot = 2 * difference[: blocks * block_size] ** 2 / float(BROAD_VARIANCE)
        estimated = R(
            str(float(np.median(pilot.reshape(blocks, block_size).mean(axis=1))))
        )
        low, high = max(R(0), estimated - error), min(R(1), estimated + error)
        intervals = ((R(1), R(1)), (low, high))
        envelope = (
            min(cap_only, float(evaluate_majorant(certificate, intervals)))
            if low <= high
            else cap_only
        )
        coverage += bool(low <= actual_mean_scale <= high)
        average_envelope += envelope
        scalar = np.polynomial.polynomial.polyval(
            mean, mean_coefficients
        ) - np.polynomial.polynomial.polyval(difference, difference_coefficients)
        cap_rejects += clip_reject(scalar, cap_only, 0.05)
        pilot_rejects += clip_reject(scalar[PILOT:], envelope, MAIN_ERROR)
    return (
        coverage / replicates,
        average_envelope / replicates,
        cap_rejects / replicates,
        pilot_rejects / replicates,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=901903)
    parser.add_argument("--replicates", type=int, default=128)
    args = parser.parse_args()
    if args.replicates < 1:
        parser.error("--replicates must be positive")
    matrix = fourth_coefficients()
    mean, difference, _, _ = reference(MIXTURE)
    coefficients = np.array(mean, dtype=float), np.array(difference, dtype=float)
    center = sum(weight * variance / BROAD_VARIANCE for weight, variance in MIXTURE)
    error = outward_radius(1, PILOT // odd_block_count(1))
    certificate = optimize_majorant(
        matrix, ((R(1), R(1)), (max(R(0), center - error), min(R(1), center + error)))
    )
    print("scale_count tilt pilot_coverage mean_envelope cap_rejection pilot_rejection")
    for law in (MIXTURE, THREE_SCALES):
        for tilt in (0.0, 0.15):
            values = compare(
                law,
                tilt,
                coefficients,
                certificate,
                float(max(matrix)),
                args.seed,
                args.replicates,
            )
            print(len(law), tilt, *(f"{value:.6f}" for value in values))


if __name__ == "__main__":
    main()
