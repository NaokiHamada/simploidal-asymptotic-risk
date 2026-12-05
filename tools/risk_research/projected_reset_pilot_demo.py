"""Compare two paid pilot stopping rules on matched Gaussian reference draws."""

from __future__ import annotations

from fractions import Fraction as F
from importlib import import_module
from statistics import median
from typing import Any

from tools.risk_research.projected_width_reset_schedule import (
    cost_tier_probe,
    optimize_reset_schedule,
)

OPENING, RESET, READING = F(18), F(3), F(1)
RESET_CAP, READING_CAP = 24, 16
WIDTH_SQUARED = F(1, 4)
BLOCKS = 64


def _select(
    probes: list[tuple[F, int, int, F]],
    estimates: Any,
    persistent: F,
    reset_variance: F,
    reading_variance: F,
    use_floor: bool,
) -> tuple[float, F, int]:
    floor = 0.0
    best = float("inf")
    selected = float("inf")
    paid = F(0)
    visits = 0
    for index, (tier, resets, readings, cost) in enumerate(probes):
        if float(tier) * (1 + floor / float(WIDTH_SQUARED)) ** 2 > best:
            break
        reading_part = float((reset_variance + reading_variance / readings) / resets)
        actual = float(persistent) + reading_part
        variance_estimate = actual * float(estimates[index, 0])
        variance_upper = 2 * variance_estimate
        score = float(cost) * (1 + variance_upper / float(WIDTH_SQUARED)) ** 2
        if score < best:
            best = score
            selected = float(cost) * (1 + actual / float(WIDTH_SQUARED)) ** 2

        if use_floor:
            reading_estimate = reading_part * float(estimates[index, 1])
            persistent_lower = max(0.0, 2 * variance_estimate / 3 - 2 * reading_estimate)
            reading_floor = (
                (2 * reading_estimate / 3)
                * resets * readings / (RESET_CAP * READING_CAP)
            )
            floor = max(floor, persistent_lower + reading_floor)
        paid += 2 * BLOCKS * cost
        visits += 1
    return selected, paid, visits


def main() -> None:
    np = import_module("numpy")
    rng = np.random.default_rng(630827)
    tier = OPENING + 2 * (RESET + READING)
    probes = []
    while True:
        resets, readings, cost = cost_tier_probe(
            budget=tier,
            reset_cap=RESET_CAP,
            reading_cap=READING_CAP,
            site_cost=OPENING,
            reset_cost=RESET,
            reading_cost=READING,
        )
        probes.append((tier, resets, readings, cost))
        if (resets, readings) == (RESET_CAP, READING_CAP):
            break
        tier *= 2

    settings = [
        ("reset_heterogeneity", F(0), F(5), F(1)),
        ("reading_noise", F(0), F(1), F(18)),
        ("persistent_floor", F(40), F(1), F(4)),
    ]
    print(f"seed=630827 trials=128 pilot_blocks={BLOCKS} numpy={np.__version__}")
    print("scenario variant oracle_schedule median_tiers median_cost median_proxy_ratio")
    for name, persistent, reset_variance, reading_variance in settings:
        oracle, resets, readings = optimize_reset_schedule(
            reset_cap=RESET_CAP,
            reading_cap=READING_CAP,
            baseline_variance=WIDTH_SQUARED + persistent,
            offset_variance=reset_variance,
            reading_variance=reading_variance,
            site_cost=OPENING,
            reset_cost=RESET,
            reading_cost=READING,
        )
        oracle_score = float(oracle / WIDTH_SQUARED**2)
        plain, improved = [], []
        for _ in range(128):
            squares = rng.standard_normal((len(probes), 2, 8, 8)) ** 2
            estimates = np.median(squares.mean(axis=-1), axis=-1)
            common = (probes, estimates, persistent, reset_variance, reading_variance)
            plain.append(_select(*common, use_floor=False))
            improved.append(_select(*common, use_floor=True))
        for variant, outcomes in (("plain", plain), ("floor", improved)):
            proxy, costs, visits = zip(*outcomes, strict=True)
            print(
                name, variant, f"{resets}x{readings}", median(visits),
                median(costs), f"{median(proxy) / oracle_score:.4f}",
            )


if __name__ == "__main__":
    main()
