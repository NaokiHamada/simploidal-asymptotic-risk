"""Price a scale-law moment pilot for the clipped paired test."""

from __future__ import annotations

from math import ceil, comb, factorial, log, sqrt
from typing import Any

from tools.risk_research.projected_moment_benchmark import R
from tools.risk_research.projected_paired_variance_envelopes import (
    BROAD_VARIANCE,
    MIXTURE,
)
from tools.risk_research.projected_scale_moment_envelope import (
    fourth_coefficients,
    upper_bound,
)
from tools.risk_research.projected_two_pilot_allocation import (
    MAIN_BLOCKS,
    reference_coefficients,
)

PILOT_ERROR = 0.02
MAIN_ERROR = 0.03


def odd_block_count(features: int) -> int:
    """Round the valid block count up to an odd integer."""
    count = ceil(8 * log(features / PILOT_ERROR))
    return count if count % 2 else count + 1


def gaussian_even(k: int) -> Any:
    """Return the standard Gaussian moment of order 2k."""
    return R(factorial(2 * k), 2**k * factorial(k))


def outward_radius(k: int, block: int) -> Any:
    """Round the normalized moment radius upward and check the rounding exactly."""
    square = 4 * gaussian_even(2 * k) / (gaussian_even(k) ** 2 * block)
    units = 10**10
    radius = R(ceil(units * sqrt(float(square))), units)
    while radius**2 < square:
        radius += R(1, units)
    return radius


def average_moment(k: int) -> Any:
    """Return the planning moment of the average of two reference raw scales."""
    raw = [sum(w * (v / BROAD_VARIANCE) ** j for w, v in MIXTURE) for j in range(k + 1)]
    return sum(comb(k, j) * raw[j] * raw[k - j] for j in range(k + 1)) / 2**k


def pilot_intervals(pairs: int, degree: int) -> tuple[tuple[Any, Any], ...]:
    """Propagate nominal divided-even-moment intervals to raw-scale moments."""
    block = pairs // odd_block_count(degree)
    intervals = [(R(1), R(1))]
    for k in range(1, degree + 1):
        center = average_moment(k)
        radius = outward_radius(k, block)
        lower = max(R(0), center - radius)
        upper = min(R(1), center + radius)
        lower *= 2 ** (k - 1)
        upper *= 2 ** (k - 1)
        for j in range(1, k):
            coefficient = R(comb(k, j), 2)
            lower -= coefficient * intervals[j][1] * intervals[k - j][1]
            upper -= coefficient * intervals[j][0] * intervals[k - j][0]
        if k > 1:
            lower = max(lower, intervals[1][0] ** k)
        intervals.append((max(R(0), lower), min(intervals[-1][1], upper)))
    return tuple(intervals)


def reference_radius(pairs: int, variance: float, fourth: Any) -> float:
    """Evaluate the clipping radius with reference variance."""
    ell = log(4 / MAIN_ERROR)
    a = 14 * ell / (3 * (pairs - 1))
    c = 27 * float(fourth) / 256
    threshold = sqrt(sqrt(3 * c / a))
    return sqrt(2 * ell * variance / pairs) + a * threshold + c / threshold**3


def main() -> None:
    matrix = fourth_coefficients()
    _, main_constant, _ = reference_coefficients(MIXTURE)
    variance = main_constant**2 / (4 * MAIN_BLOCKS)
    print("budget moments pilot_pairs fourth_envelope radius")
    for budget in (524288, 2097152):
        no_pilot = max(matrix)
        print(
            budget,
            0,
            0,
            f"{float(no_pilot):.9f}",
            f"{reference_radius(budget, variance, no_pilot):.9f}",
        )
        for degree in (1, 2, 3, 4):
            results = []
            for pilot in (budget // 64, budget // 16, budget // 4):
                envelope = upper_bound(matrix, pilot_intervals(pilot, degree))
                results.append(
                    (
                        reference_radius(budget - pilot, variance, envelope),
                        pilot,
                        envelope,
                    )
                )
            radius, pilot, envelope = min(results)
            print(budget, degree, pilot, f"{float(envelope):.9f}", f"{radius:.9f}")


if __name__ == "__main__":
    main()
