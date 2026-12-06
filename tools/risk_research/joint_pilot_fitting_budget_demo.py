"""Replay a shared pilot and fitting budget with correlated Gaussian batches."""

from fractions import Fraction
from math import sqrt
from random import Random

from tools.risk_research.replicate_batch_budget_demo import _balanced_optimum


def _depth(shared: float, opening: int, price: int) -> int:
    depth = 1
    while depth * (depth + 1) * price * shared < opening:
        depth += 1
    return depth


def main() -> None:
    opening, price, pilot_depth = 6, 1, 3
    pilot_cost = opening + price * pilot_depth
    lower, upper = 0.4, 1.5
    min_depth = _depth(upper, opening, price)
    max_depth = _depth(lower, opening, price)
    depths = range(min_depth, max_depth + 1)
    max_cost = opening + price * max_depth
    min_risk = min((opening + price * depth) * (lower + 1 / depth) for depth in depths)
    slope = price * (max_depth - min_depth) / min_risk
    beta = lower + min(1 / pilot_depth, 1 / max_depth)
    quadratic = max((1 / pilot_depth - 1 / depth) ** 2 for depth in depths) / (
        4 * beta**4
    )
    pilot_loss = (
        max(
            pilot_cost
            * (shared + 1 / pilot_depth)
            / min((opening + price * depth) * (shared + 1 / depth) for depth in depths)
            for shared in (lower, upper)
        )
        - 1
    )

    rng = Random(20261206)
    trials = 12_000
    print("budget pilot_batches shared fresh_ratio reuse_ratio fresh_bound reuse_bound")
    for budget in (180, 720, 2880):
        pilots = int((budget / pilot_cost) ** (2 / 3))
        new_budget = budget - pilots * pilot_cost
        df_between, df_within = pilots - 1, pilots * (pilot_depth - 1)
        tau = (upper + 1 / pilot_depth) * sqrt(
            (1 + 2 / df_between) * (df_within - 2) / (df_within - 4) - 1
        )
        price_factor = budget / (new_budget - max_cost)
        fresh_bound = price_factor * (1 + slope * tau)
        rho = pilots * pilot_cost / (budget - max_cost)
        reuse_bound = (
            budget
            / (budget - max_cost)
            * (
                (1 + rho * pilot_loss) * (1 + quadratic * tau**2)
                + slope * tau
                + quadratic * slope * (upper - lower) * tau**2
            )
        )
        for exact in (Fraction(2, 5), Fraction(3, 4), Fraction(3, 2)):
            shared = float(exact)
            oracle_precision = float(
                _balanced_optimum(budget, opening, price, exact)[0]
            )
            fresh_total = reuse_total = 0.0
            for _ in range(trials):
                between = rng.gammavariate(df_between / 2, 2 / df_between)
                within = rng.gammavariate(df_within / 2, 2 / df_within)
                statistic = (shared + 1 / pilot_depth) * between / within
                estimate = (df_within - 2) / df_within * statistic - 1 / pilot_depth
                estimate = min(upper, max(lower, estimate))
                depth = _depth(estimate, opening, price)
                batches = new_budget // (opening + price * depth)
                error = abs(estimate - shared)
                v0 = (shared + 1 / pilot_depth) / pilots
                v1 = (shared + 1 / depth) / batches
                estimated_v0 = (estimate + 1 / pilot_depth) / pilots
                estimated_v1 = (estimate + 1 / depth) / batches
                weight = estimated_v1 / (estimated_v0 + estimated_v1)
                reuse = weight**2 * v0 + (1 - weight) ** 2 * v1
                optimal = v0 * v1 / (v0 + v1)
                assert reuse <= optimal * (1 + quadratic * error**2) + 1e-14
                fresh_ratio = v1 * oracle_precision
                assert fresh_ratio <= price_factor * (1 + slope * error) + 1e-12
                reuse_ratio = reuse * oracle_precision
                conditional_bound = (
                    budget
                    / (budget - max_cost)
                    * (1 + rho * pilot_loss + slope * error)
                    * (1 + quadratic * error**2)
                )
                assert reuse_ratio <= conditional_bound + 1e-12
                fresh_total += fresh_ratio
                reuse_total += reuse_ratio
            fresh, pooled = fresh_total / trials, reuse_total / trials
            assert fresh <= fresh_bound and pooled <= reuse_bound
            print(
                f"{budget} {pilots} {shared} {fresh:.7g} {pooled:.7g} {fresh_bound:.7g} {reuse_bound:.7g}"
            )


if __name__ == "__main__":
    main()
