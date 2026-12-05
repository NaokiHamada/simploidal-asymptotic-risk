"""Share primary sites between a calibrated validation test and geometry fitting."""

from __future__ import annotations

from argparse import ArgumentParser
from importlib import import_module
from math import ceil, floor, sqrt
from statistics import median
from typing import Any

from tools.risk_research.adaptive_omitted_mass_demo import _adaptive
from tools.risk_research.shared_validation_geometry_budget_demo import _allocate

BUDGET = 8_192
CAP = 96
OPENING = (0, 2, 5)
CHART_WEIGHTS = (0.5, 0.3, 0.2)
GEOMETRY_WEIGHTS = (9.0, 1.0, 4.0)
CENTERS = (0.2, -0.35, 0.55)
NOISE_SD = 0.5
MARGIN = 0.45
SHIFT = 1.15
PILOT_SITES = 64
CALIBRATION_PAIRS = 48
TRIALS = 384
SEED = 9_632_307
TARGET = 0.015
EXPOSURE = 4.4
PILOT_CHARGE = PILOT_SITES * sum(price + 1 for price in OPENING)
CALIBRATION_CHARGE = CALIBRATION_PAIRS * (min(OPENING) + 2)
VALIDATION_BUDGET = BUDGET - PILOT_CHARGE - CALIBRATION_CHARGE


def _schedule() -> tuple[tuple[int, ...], tuple[int, ...]]:
    estimated_cost = tuple(float(price + 16) for price in OPENING)
    # Reserve room for random repeat costs before dividing up the planned charge.
    allocation_budget = 0.82 * VALIDATION_BUDGET - sum(estimated_cost)
    floors = tuple(EXPOSURE * weight / TARGET for weight in CHART_WEIGHTS)
    counts = _allocate(allocation_budget, estimated_cost, GEOMETRY_WEIGHTS, floors)
    adaptive = tuple(ceil(count) for count in counts)
    fixed_total = VALIDATION_BUDGET / sum(
        weight * (price + CAP) for weight, price in zip(CHART_WEIGHTS, OPENING, strict=True)
    )
    fixed = tuple(floor(fixed_total * weight) for weight in CHART_WEIGHTS)
    assert sum(count * (price + CAP) for count, price in zip(fixed, OPENING, strict=True)) <= VALIDATION_BUDGET
    assert TARGET * min(count / weight for count, weight in zip(adaptive, CHART_WEIGHTS, strict=True)) >= EXPOSURE
    return adaptive, fixed


def _readings(np: Any, rng: Any, counts: tuple[int, ...], omission: tuple[float, ...]) -> list[Any]:
    samples = []
    for count, center, mass in zip(counts, CENTERS, omission, strict=True):
        shifted = rng.random(count) < mass
        samples.append(center + SHIFT * shifted[:, None] + rng.normal(0, NOISE_SD, (count, CAP)))
    return samples


def _run_adaptive(np: Any, blocks: list[Any], pilot: Any, sigma: float, radius: float) -> tuple[str, int]:
    family_sites = sum(map(len, blocks))
    spent = 0
    for readings, center, price in zip(blocks, pilot, OPENING, strict=True):
        reject, cost, exhausted = _adaptive(
            np, readings - center, radius, radius + MARGIN, sigma, VALIDATION_BUDGET - spent, price,
            family_sites=family_sites,
        )
        spent += cost
        if exhausted:
            return "inconclusive", spent
        if reject:
            return "reject", spent
    return "accept", spent


def _geometry_loss(blocks: list[Any]) -> float:
    # Each first reading is the response after subtracting the known chart shape.
    return sum(
        weight * (float(block[:, 0].mean()) - center) ** 2
        for weight, block, center in zip(GEOMETRY_WEIGHTS, blocks, CENTERS, strict=True)
    )


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mixed-pilot", action="store_true", help="Fit chart locations without clean pilot labels.")
    args = parser.parse_args()
    np = import_module("numpy")
    stats = import_module("scipy.stats")
    rng = np.random.default_rng(SEED)
    adaptive_counts, fixed_counts = _schedule()
    lower_quantile = float(stats.chi2.ppf(0.025, CALIBRATION_PAIRS))
    pilot_error = 0.025 / (2 * len(CENTERS))
    middle_rank = (PILOT_SITES - 1) // 2 + 1
    if args.mixed_pilot:
        # Use a lower beta quantile to invert the weaker exact median tail.
        allowed_tail = float(stats.beta.ppf(pilot_error, middle_rank, PILOT_SITES - middle_rank + 1))
        contamination = TARGET / min(CHART_WEIGHTS)
        clean_tail = (allowed_tail - contamination) / (1 - contamination)
        if clean_tail <= 0:
            raise ValueError("The pilot sample size cannot support the stated contamination bound.")
        pilot_critical = float(stats.norm.isf(clean_tail))
    else:
        pilot_critical = float(stats.norm.isf(pilot_error))
    fixed_critical = float(stats.norm.isf(0.05 / (2 * sum(fixed_counts))))
    fixed_charge = sum(count * (price + CAP) for count, price in zip(fixed_counts, OPENING, strict=True))
    print(f"seed={SEED} trials={TRIALS} budget={BUDGET} cap={CAP}")
    print(f"mixed_pilot={args.mixed_pilot} pilot_charge={PILOT_CHARGE} calibration_charge={CALIBRATION_CHARGE}")
    print(f"adaptive_counts={adaptive_counts} fixed_counts={fixed_counts}")
    print("omission_chart joint_coverage adaptive_reject fixed_reject inconclusive median_total")
    for contaminated_chart in (-1, 0, 1, 2):
        omission = tuple(TARGET / weight if i == contaminated_chart else 0.0 for i, weight in enumerate(CHART_WEIGHTS))
        covered = rejected = fixed_rejections = inconclusive = 0
        charges: list[int] = []
        accepted_losses: list[float] = []
        for _ in range(TRIALS):
            # A normalized fresh within-site pair contrast has variance NOISE_SD**2.
            differences = rng.normal(0, NOISE_SD, CALIBRATION_PAIRS)
            upper_sigma = sqrt(float(differences @ differences) / lower_quantile)
            if args.mixed_pilot:
                omitted = rng.random((PILOT_SITES, len(CENTERS))) < omission
                noisy = np.asarray(CENTERS) + SHIFT * omitted + rng.normal(0, NOISE_SD, omitted.shape)
                pilot = np.partition(noisy, middle_rank - 1, axis=0)[middle_rank - 1]
                radius = pilot_critical * upper_sigma
            else:
                pilot = np.asarray(CENTERS) + rng.normal(0, NOISE_SD / sqrt(PILOT_SITES), len(CENTERS))
                radius = pilot_critical * upper_sigma / sqrt(PILOT_SITES)
            covered += int(upper_sigma >= NOISE_SD and np.max(np.abs(pilot - CENTERS)) <= radius)
            adaptive = _readings(np, rng, adaptive_counts, omission)
            outcome, validation_charge = _run_adaptive(np, adaptive, pilot, upper_sigma, radius)
            total = PILOT_CHARGE + CALIBRATION_CHARGE + validation_charge
            assert total <= BUDGET
            charges.append(total)
            rejected += outcome == "reject"
            inconclusive += outcome == "inconclusive"
            if outcome == "accept" and contaminated_chart < 0:
                accepted_losses.append(_geometry_loss(adaptive))

            fixed = _readings(np, rng, fixed_counts, omission)
            threshold = radius + fixed_critical * upper_sigma / sqrt(CAP)
            fixed_rejections += any(
                np.any(np.abs(block.mean(axis=1) - baseline) > threshold) for block, baseline in zip(fixed, pilot, strict=True)
            )
        print(contaminated_chart, covered, rejected, fixed_rejections, inconclusive, median(charges))
        if accepted_losses:
            risk = sum(weight / count for weight, count in zip(GEOMETRY_WEIGHTS, adaptive_counts, strict=True)) * NOISE_SD**2
            print(f"null_geometry_conditional={sum(accepted_losses) / len(accepted_losses):.5f} baseline={risk:.5f}")
    print(f"fixed_total={PILOT_CHARGE + CALIBRATION_CHARGE + fixed_charge}")


if __name__ == "__main__":
    main()
