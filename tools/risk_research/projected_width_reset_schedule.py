"""Minimize the fixed-batch cost proxy for a projected width screen."""

from __future__ import annotations

from collections.abc import Iterator
from fractions import Fraction


def _neighboring_sizes(
    cap: int,
    minimum: int,
    floor_cost: Fraction,
    unit_cost: Fraction,
    variance_ratio: Fraction,
) -> tuple[int, int]:
    """Bracket the continuous minimizer by allowed integer sizes."""
    low, high = minimum, cap
    while low < high:
        size = (low + high) // 2
        derivative_sign = (
            unit_cost * size * (size - variance_ratio)
            - 2 * floor_cost * variance_ratio
        )
        if derivative_sign < 0:
            low = size + 1
        else:
            high = size
    return max(minimum, low - 1), low


def optimize_reset_schedule(
    *,
    reset_cap: int,
    reading_cap: int,
    baseline_variance: Fraction,
    offset_variance: Fraction,
    reading_variance: Fraction,
    site_cost: Fraction,
    reset_cost: Fraction,
    reading_cost: Fraction,
) -> tuple[Fraction, int, int]:
    """Return the minimum proxy, resets per site, and readings per reset."""
    if reset_cap < 2 or reading_cap < 1:
        raise ValueError("A schedule needs at least two resets and one reading per reset.")
    if baseline_variance <= 0 or reading_cost <= 0:
        raise ValueError("Baseline variance and reading cost must be positive.")
    if min(offset_variance, reading_variance, site_cost, reset_cost) < 0:
        raise ValueError("Other variances and costs must be nonnegative.")

    def schedules() -> Iterator[tuple[int, int]]:
        if reading_cap < reset_cap - 1:
            for readings in range(1, reading_cap + 1):
                yield from (
                    (resets, readings)
                    for resets in _neighboring_sizes(
                        reset_cap,
                        2,
                        site_cost,
                        reset_cost + reading_cost * readings,
                        (offset_variance + reading_variance / readings)
                        / baseline_variance,
                    )
                )
        else:
            for resets in range(2, reset_cap + 1):
                yield from (
                    (resets, readings)
                    for readings in _neighboring_sizes(
                        reading_cap,
                        1,
                        site_cost + reset_cost * resets,
                        reading_cost * resets,
                        reading_variance
                        / (resets * baseline_variance + offset_variance),
                    )
                )

    def cost(resets: int, readings: int) -> Fraction:
        return (
            (site_cost + resets * (reset_cost + reading_cost * readings))
            * (baseline_variance + (offset_variance + reading_variance / readings) / resets)
            ** 2
        )

    return min((cost(resets, readings), resets, readings) for resets, readings in schedules())


def cost_tier_probe(
    *,
    budget: Fraction,
    reset_cap: int,
    reading_cap: int,
    site_cost: Fraction,
    reset_cost: Fraction,
    reading_cost: Fraction,
) -> tuple[int, int, Fraction]:
    """Return resets, readings per reset, and cost for a dominating probe."""
    if reset_cap < 2 or reading_cap < 1:
        raise ValueError("A schedule needs at least two resets and one reading per reset.")
    if reading_cost <= 0 or min(site_cost, reset_cost) < 0:
        raise ValueError("Reading cost must be positive and the other costs nonnegative.")
    available = budget - site_cost
    if available < 2 * (reset_cost + reading_cost):
        raise ValueError("The tier must pay for two resets with one reading each.")

    resets = min(reset_cap, available // (reset_cost + reading_cost))
    readings_limit = min(reading_cap, (available / 2 - reset_cost) // reading_cost)
    if readings_limit < resets - 1:
        maximum_total = max(
            count * min(reset_cap, available // (reset_cost + reading_cost * count))
            for count in range(1, readings_limit + 1)
        )
    else:
        maximum_total = max(
            count * min(reading_cap, (available / count - reset_cost) // reading_cost)
            for count in range(2, resets + 1)
        )

    readings = (maximum_total + resets - 1) // resets
    cost = site_cost + resets * (reset_cost + reading_cost * readings)
    return resets, readings, cost


def main() -> None:
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--reset-cap", type=int, required=True)
    parser.add_argument("--reading-cap", type=int, required=True)
    parser.add_argument("--baseline-variance", type=Fraction, required=True)
    parser.add_argument("--offset-variance", type=Fraction, required=True)
    parser.add_argument("--reading-variance", type=Fraction, required=True)
    parser.add_argument("--site-cost", type=Fraction, default=Fraction(0))
    parser.add_argument("--reset-cost", type=Fraction, default=Fraction(0))
    parser.add_argument("--reading-cost", type=Fraction, default=Fraction(1))
    args = parser.parse_args()
    value, resets, readings = optimize_reset_schedule(**vars(args))
    print(f"resets_per_site={resets} readings_per_reset={readings} cost_proxy={value}")


if __name__ == "__main__":
    main()
