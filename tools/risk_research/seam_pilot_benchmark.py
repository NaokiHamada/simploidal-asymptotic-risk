"""Compare pilot allocations for a single three-chart join."""

from __future__ import annotations

import argparse
import json
import math
import random
from statistics import NormalDist

PILOT_SD = (0.5, 1.0, 2.0)
SHAPES = ((-2, 1, 1), (-1, 0, 1), (-1, -1, 2))
SCALES = (0.25, 0.65, 0.9, 1.1, 1.4, 2.0, 3.0)
DESIGNS = ((32, 48), (128, 96))
METHODS = ("box_equal", "box_sensitive", "directional_equal", "directional_sensitive")
Z_BOX = NormalDist().inv_cdf(1 - 0.025 / 6)
Z_DIRECTION = NormalDist().inv_cdf(1 - 0.025 / 2)


def centered(values: tuple[float, ...]) -> tuple[float, ...]:
    average = sum(values) / len(values)
    return tuple(value - average for value in values)


def gap(values: tuple[float, ...]) -> float:
    return (sum(value**2 for value in centered(values)) - 1) / 9


def allocate(
    coefficients: tuple[float, ...], budget: int, exponent: float
) -> tuple[int, ...]:
    counts = [1] * len(coefficients)
    for _ in range(budget - len(counts)):
        coordinate = max(
            range(len(counts)),
            key=lambda i: (
                coefficients[i]
                * (counts[i] ** -exponent - (counts[i] + 1) ** -exponent)
            ),
        )
        counts[coordinate] += 1
    return tuple(counts)


def decisions(
    center: tuple[float, ...],
    radii: tuple[float, ...],
    truth: tuple[float, ...],
    standardized_noise: tuple[float, ...],
    budget: int,
) -> dict[str, int]:
    gradient = tuple(2 * value / 9 for value in centered(center))
    remainder = (
        (
            sum(radius**2 for radius in radii)
            + sum(radii[i] * radii[j] for i in range(3) for j in range(i + 1, 3))
        )
        * 2
        / 27
    )
    sensitivities = tuple(
        abs(gradient[i]) + 2 * (sum(radii) + radii[i]) / 27 for i in range(3)
    )
    equal = (budget // 3,) * 3
    box_weights = tuple(a * sd for a, sd in zip(sensitivities, PILOT_SD))
    direction_weights = tuple((a * sd) ** 2 for a, sd in zip(gradient, PILOT_SD))
    allocations = (
        equal,
        allocate(box_weights, budget, 0.5),
        equal,
        allocate(direction_weights, budget, 1.0),
    )
    results: dict[str, int] = {}
    for method, counts in zip(METHODS, allocations):
        errors = tuple(sd / math.sqrt(count) for sd, count in zip(PILOT_SD, counts))
        means = tuple(
            value + error * z
            for value, error, z in zip(truth, errors, standardized_noise)
        )
        if method.startswith("box"):
            clipped = tuple(
                max(mu - radius, min(mu + radius, value))
                for mu, radius, value in zip(center, radii, means)
            )
            estimate = gap(clipped)
            width = Z_BOX * sum(a * error for a, error in zip(sensitivities, errors))
        else:
            estimate = gap(center) + sum(
                a * (value - mu) for a, value, mu in zip(gradient, means, center)
            )
            width = remainder + Z_DIRECTION * math.sqrt(
                sum((a * error) ** 2 for a, error in zip(gradient, errors))
            )
        results[method] = 1 if estimate < -width else -1 if estimate > width else 0
    return results


def run(seed: int, replicates: int) -> list[dict[str, object]]:
    generator = random.Random(seed)
    reports: list[dict[str, object]] = []
    for first_per_endpoint, second_budget in DESIGNS:
        radii = tuple(Z_BOX * sd / math.sqrt(first_per_endpoint) for sd in PILOT_SD)
        outcomes: dict[str, dict[str, float]] = {
            method: {"certified": 0, "wrong_certificate": 0, "excess": 0.0}
            for method in METHODS
        }
        for shape in SHAPES:
            norm = math.sqrt(sum(value**2 for value in shape))
            for scale in SCALES:
                truth = tuple(scale * value / norm for value in shape)
                true_gap = gap(truth)
                correct = 1 if true_gap < 0 else -1
                for _ in range(replicates):
                    first = tuple(
                        mu + radius * generator.gauss(0, 1) / Z_BOX
                        for mu, radius in zip(truth, radii)
                    )
                    noise = tuple(generator.gauss(0, 1) for _ in PILOT_SD)
                    for method, decision in decisions(
                        first, radii, truth, noise, second_budget
                    ).items():
                        outcomes[method]["certified"] += int(decision != 0)
                        outcomes[method]["wrong_certificate"] += int(
                            decision not in (0, correct)
                        )
                        final = (
                            decision or -1
                        )  # The declared fallback keeps the charts split.
                        outcomes[method]["excess"] += (
                            abs(true_gap) if final != correct else 0.0
                        )
        runs = len(SHAPES) * len(SCALES) * replicates
        reports.append(
            {
                "budget": 3 * first_per_endpoint + second_budget + 12,
                "first_per_endpoint": first_per_endpoint,
                "second_budget": second_budget,
                "runs": runs,
                "methods": {
                    method: {key: value / runs for key, value in totals.items()}
                    for method, totals in outcomes.items()
                },
            }
        )
    return reports


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=104729)
    parser.add_argument("--replicates", type=int, default=1000)
    args = parser.parse_args()
    if args.replicates < 1:
        parser.error("--replicates must be positive")
    print(
        json.dumps(
            {"seed": args.seed, "results": run(args.seed, args.replicates)}, indent=2
        )
    )


if __name__ == "__main__":
    main()
