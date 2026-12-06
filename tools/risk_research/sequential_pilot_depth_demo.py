"""Replay stagewise Gaussian calibration near one batch-depth transition."""

from math import log, sqrt
from random import Random


def _projected_pilot_estimate(
    rng: Random, block: int, shared: float, lower: float, upper: float
) -> float:
    numerator = rng.gammavariate((block - 1) / 2, 2 / (block - 1))
    denominator = rng.gammavariate(block / 2, 2 / block)
    statistic = (shared + 0.5) * numerator / denominator
    return min(upper, max(lower, statistic - 0.5))


def _stopping_pilot(
    rng: Random, budget: int, shared: float, lower: float, upper: float
) -> tuple[int, int, float, bool]:
    pilot_depth, pilot_cost, threshold = 2, 8, 1.0
    maximum = budget // (2 * pilot_cost)
    if maximum < 2:
        raise ValueError("The budget cannot cover the first pilot block.")
    total, block = 0, 2
    covers = True
    while True:
        estimate = _projected_pilot_estimate(rng, block, shared, lower, upper)
        radius = min(
            upper - lower, 32 * (upper + 1 / pilot_depth) * sqrt(log(budget) / block)
        )
        covers &= abs(estimate - shared) <= radius
        total += block
        if abs(estimate - threshold) > radius or total + 2 * block > maximum:
            return total, block, estimate, covers
        block *= 2


def main() -> None:
    rng = Random(20261206)
    lower, upper = 0.75, 1.25
    opening, pilot_depth = 6, 2
    pilot_cost = opening + pilot_depth
    trials = 256
    print("budget shared mean_pilot_share mean_risk_ratio_to_oracle_lower")
    for budget in (2**26, 2**30):
        for shared in (lower, 0.98, 1.0, 1.02, upper):
            spend = total_ratio = 0.0
            for _ in range(trials):
                pilots, block, estimate, covered = _stopping_pilot(
                    rng, budget, shared, lower, upper
                )
                assert pilots * pilot_cost <= budget / 2 and pilots <= 2 * block
                depth = 2 if estimate >= 1.0 else 3
                fresh_cost = opening + depth
                fresh = (budget - pilot_cost * pilots) // fresh_cost
                v0 = (shared + 1 / pilot_depth) / pilots
                v1 = (shared + 1 / depth) / fresh
                nominal0 = (estimate + 1 / pilot_depth) / pilots
                nominal1 = (estimate + 1 / depth) / fresh
                weight = nominal1 / (nominal0 + nominal1)
                risk = weight**2 * v0 + (1 - weight) ** 2 * v1
                best_risk_coefficient = min(
                    (opening + m) * (shared + 1 / m) for m in (2, 3)
                )
                ratio = risk * budget / best_risk_coefficient
                assert ratio >= 1 - 1e-12
                beta = lower + min(1 / pilot_depth, 1 / depth)
                penalty = (
                    (1 / pilot_depth - 1 / depth) ** 2
                    * (estimate - shared) ** 2
                    * pilots
                    / (beta**4 * fresh)
                )
                actual_spend = pilots * pilot_cost + fresh * fresh_cost
                arithmetic = (
                    pilots * pilot_cost**2 * (shared + 1 / pilot_depth)
                    + fresh * fresh_cost**2 * (shared + 1 / depth)
                ) / (actual_spend * best_risk_coefficient)
                assert (
                    ratio
                    <= (budget / actual_spend) * arithmetic * (1 + penalty) + 1e-12
                )
                if covered and pilots + 2 * block <= budget // (2 * pilot_cost):
                    assert shared == 1 or (depth == 2) == (shared > 1)
                spend += pilots * pilot_cost / budget
                total_ratio += ratio
            print(f"{budget} {shared} {spend / trials:.7g} {total_ratio / trials:.9g}")


if __name__ == "__main__":
    main()
