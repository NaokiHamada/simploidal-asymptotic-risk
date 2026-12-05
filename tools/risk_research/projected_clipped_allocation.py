"""Compare a clipped scalar certificate with separate variance calibration."""

from __future__ import annotations

from math import log, sqrt

from tools.risk_research.projected_paired_variance_envelopes import GAUSSIAN, MIXTURE
from tools.risk_research.projected_two_pilot_allocation import (
    MAIN_BLOCKS,
    VARIANCE_BLOCKS,
    allocation,
    reference_coefficients,
)


def clipped_allocation(
    pairs: int, pilot_constant: float, variance: float, fourth: float, delta: float
) -> tuple[float, float, float]:
    """Return the reference pilot count, radius and clipping threshold."""
    confidence = log(4 / delta)
    square_root_constant = sqrt(2 * variance * confidence)
    range_constant = 14 * confidence / 3
    bias_constant = 27 * fourth / 256
    tail_constant = 4 * range_constant**0.75 * (3 * bias_constant) ** 0.25 / 3
    low, high = 0.0, float(pairs - 1)
    for _ in range(52):
        s = (low + high) / 2
        n = pairs - s
        derivative = (
            -pilot_constant / s**2
            + square_root_constant / (2 * n**1.5)
            + 3 * tail_constant / (4 * (n - 1) ** 1.75)
        )
        if derivative < 0:
            low = s
        else:
            high = s
    s = (low + high) / 2
    n = pairs - s
    threshold = (3 * bias_constant * (n - 1) / range_constant) ** 0.25
    radius = (
        pilot_constant / s
        + square_root_constant / sqrt(n)
        + tail_constant / (n - 1) ** 0.75
    )
    return s, radius, threshold


def main() -> None:
    print(
        "noise pairs clipped_pilot_fraction threshold clipped_reference_radius two_pilot_radius"
    )
    for label, law in (("Gaussian", GAUSSIAN), ("mixture", MIXTURE)):
        bias, main, uncertainty = reference_coefficients(law)
        variance = main**2 / (4 * MAIN_BLOCKS)
        difference_variance = (uncertainty * variance / 4) ** 2 / (2 * VARIANCE_BLOCKS)
        fourth = 2 * difference_variance - variance**2
        for budget in (32768, 1_000_000, 100_000_000):
            s, radius, threshold = clipped_allocation(
                budget, bias, variance, fourth, 0.02
            )
            _, _, reference_radius = allocation(budget, bias, main, uncertainty)
            print(
                label,
                budget,
                f"{s / budget:.6f}",
                f"{threshold:.6f}",
                f"{radius:.9f}",
                f"{reference_radius:.9f}",
            )


if __name__ == "__main__":
    main()
