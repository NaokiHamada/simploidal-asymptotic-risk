"""Replay the F interval from Gaussian replicate pilots."""

from fractions import Fraction
from math import log, sqrt
from random import Random
from statistics import NormalDist, fmean

from mpmath import betainc  # type: ignore[import-untyped]

from tools.risk_research.replicate_batch_budget_demo import (
    _precision,
    _recursive_precision,
    _weighted_bounds,
    _weighted_risk,
)


def _f_quantile(probability: float, numerator_df: int, denominator_df: int) -> float:
    lower, upper = 0.0, 1.0
    for _ in range(50):
        midpoint = (lower + upper) / 2
        value = betainc(
            numerator_df / 2, denominator_df / 2, 0, midpoint, regularized=True
        )
        if value < probability:
            lower = midpoint
        else:
            upper = midpoint
    beta_quantile = (lower + upper) / 2
    return denominator_df * beta_quantile / (numerator_df * (1 - beta_quantile))


def _quantiles(batches: int, depth: int) -> tuple[float, float]:
    numerator_df = batches - 1
    denominator_df = batches * (depth - 1)
    return (
        _f_quantile(0.025, numerator_df, denominator_df),
        _f_quantile(0.975, numerator_df, denominator_df),
    )


def _sample_statistic(rng: Random, shared: float, batches: int, depth: int) -> float:
    means = []
    within = 0.0
    for _ in range(batches):
        offset = rng.gauss(0.0, shared**0.5)
        observations = [2.0 + offset + rng.gauss(0.0, 1.0) for _ in range(depth)]
        mean = fmean(observations)
        means.append(mean)
        within += sum((observation - mean) ** 2 for observation in observations)
    grand_mean = fmean(means)
    between = sum((mean - grand_mean) ** 2 for mean in means)
    return (between / (batches - 1)) / (within / (batches * (depth - 1)))


def _interval(
    statistic: float, quantiles: tuple[float, float], depth: int
) -> tuple[float, float]:
    lower, upper = quantiles
    return max(0.0, statistic / upper - 1 / depth), max(
        0.0, statistic / lower - 1 / depth
    )


def _check_large_budget(opening: int, price: int) -> None:
    depth = 2
    while price * depth * (depth - 1) < opening + price:
        depth += 1
    critical = NormalDist().inv_cdf(0.975)
    limit = 2 * critical * sqrt(2 * (opening + price * depth) * depth / (depth - 1))
    errors = []
    for budget in (480, 1920):
        widths = []
        for candidate in range(2, depth + 4):
            batches = budget // (opening + price * candidate)
            lower, upper = _quantiles(batches, candidate)
            widths.append((sqrt(budget) * log(upper / lower), candidate))
        scaled_width, best_depth = min(widths)
        assert best_depth == depth
        errors.append(abs(scaled_width - limit))
        print(
            f"pilot_budget={budget} depth={best_depth} scaled_log_width={scaled_width:.9g} limit={limit:.9g}"
        )
    assert errors[1] < errors[0] and errors[1] < 0.01 * limit


def main() -> None:
    budget, opening, price = 55, 2, 1
    choices = []
    for batches in range(2, budget // (opening + 2 * price) + 1):
        for depth in range(2, (budget - batches * opening) // (batches * price) + 1):
            lower, upper = _quantiles(batches, depth)
            choices.append((upper / lower, batches, depth))
    width, batches, depth = min(choices)
    print(
        f"pilot_budget={budget} batches={batches} depth={depth} multiplicative_width={width:.9g}"
    )

    _check_large_budget(opening, price)
    rng = Random(20261206)
    batches, depth = 5, 3
    quantiles = _quantiles(batches, depth)
    trials = 16_000
    for shared, expected in ((0.0, 0.975), (0.25, 0.95), (2.0, 0.95)):
        covered = 0
        for _ in range(trials):
            statistic = _sample_statistic(rng, shared, batches, depth)
            lower, upper = _interval(statistic, quantiles, depth)
            covered += lower <= shared <= upper
        print(f"shared={shared} interval_coverage={covered / trials:.6g}")
        assert abs(covered / trials - expected) < 0.009

    observed = _sample_statistic(Random(9), 0.25, batches, depth)
    lower_exact, upper_exact = (
        Fraction.from_float(value) for value in _interval(observed, quantiles, depth)
    )
    new_budget = 29

    def precision(shared: Fraction) -> Fraction:
        return batches * _precision(depth, shared) + _recursive_precision(
            new_budget, opening, price, shared
        )

    future = (3, 4, 4, 5)
    assert sum(opening + price * count for count in future) <= new_budget
    counts = (depth,) * batches + future
    _, ratio, weights = _weighted_bounds(
        counts,
        ((lower_exact, precision(lower_exact)), (upper_exact, precision(upper_exact))),
    )
    assert len(set(weights[:batches])) == 1
    for share in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)):
        multiplier = lower_exact + share * (upper_exact - lower_exact)
        oracle = precision(multiplier)
        factors = tuple(oracle * (multiplier + Fraction(1, count)) for count in counts)
        assert _weighted_risk(factors, weights) <= ratio
    print(f"pilot_reuse_worst_ratio={float(ratio):.9g}")


if __name__ == "__main__":
    main()
