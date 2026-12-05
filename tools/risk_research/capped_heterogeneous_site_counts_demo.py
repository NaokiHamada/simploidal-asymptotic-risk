"""Replay unequal-price allocation with existing counts and repeat caps."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import ceil, floor, isqrt
from random import Random

from .heterogeneous_fixed_site_counts_demo import _risk, _transition


def _weight(ratio: Fraction, precision: int) -> Fraction:
    lower_exponent = max(0, ratio.denominator.bit_length() - ratio.numerator.bit_length() + 1)
    denominator = 1 << (precision + (lower_exponent + 1) // 2)
    return Fraction(isqrt((ratio * denominator**2) // 1), denominator)


def _reference(
    costs: tuple[int, ...], coefficients: tuple[int, ...], minimum: tuple[int, ...],
    maximum: tuple[int | None, ...], budget: int,
) -> list[Fraction]:
    ratios = [Fraction(a, price) for a, price in zip(coefficients, costs, strict=True)]
    largest = max(ratios)
    precision = (2 * budget + 2).bit_length()
    weights = [_weight(ratio / largest, precision) for ratio in ratios]
    breakpoints: dict[Fraction, Fraction] = defaultdict(Fraction)
    spent, last, slope = Fraction(0), Fraction(0), Fraction(0)
    for cost, weight, lo, hi in zip(costs, weights, minimum, maximum, strict=True):
        assert weight > 0
        spent += cost * lo
        breakpoints[lo / weight] += cost * weight
        if hi is not None:
            breakpoints[hi / weight] -= cost * weight
    for point, change in sorted(breakpoints.items()):
        next_cost = spent + slope * (point - last)
        if next_cost >= budget:
            break
        spent, last, slope = next_cost, point, slope + change
    scale = last + (budget - spent) / slope
    reference = []
    for weight, lo, hi in zip(weights, minimum, maximum, strict=True):
        count = max(Fraction(lo), weight * scale)
        reference.append(count if hi is None else min(count, Fraction(hi)))
    assert sum(cost * count for cost, count in zip(costs, reference, strict=True)) == budget
    return reference


def _optimal(
    costs: tuple[int, ...], coefficients: tuple[int, ...], minimum: tuple[int, ...],
    maximum: tuple[int | None, ...], budget: int,
) -> tuple[tuple[int, ...], int]:
    baseline = sum(cost * count for cost, count in zip(costs, minimum, strict=True))
    if baseline == budget:
        return minimum, 0
    if all(cap is not None for cap in maximum):
        upper_counts = tuple(cap for cap in maximum if cap is not None)
        if sum(cost * count for cost, count in zip(costs, upper_counts, strict=True)) <= budget:
            return upper_counts, 0
    reference = _reference(costs, coefficients, minimum, maximum, budget)
    window = sum(costs) + 1
    low = [max(lo, ceil(count - window)) for lo, count in zip(minimum, reference, strict=True)]
    high = [
        floor(count + window) if cap is None else min(cap, floor(count + window))
        for cap, count in zip(maximum, reference, strict=True)
    ]
    residual = budget - sum(cost * lo for cost, lo in zip(costs, low, strict=True))
    assert 0 <= residual <= sum(costs) * (sum(costs) + 2)
    values = [Fraction(0)] * (residual + 1)
    choices = []
    for price, a, lo, hi in zip(costs, coefficients, low, high, strict=True):
        values, increments = _transition(values, price, a, lo, hi)
        choices.append(increments)
    result = low.copy()
    remaining = residual
    for i in reversed(range(len(costs))):
        extra = choices[i][remaining]
        result[i] += extra
        remaining -= costs[i] * extra
    return tuple(result), residual


def main() -> None:
    rng = Random(20261216)
    for _ in range(240):
        costs = tuple(rng.randint(1, 5) for _ in range(3))
        coefficients = tuple(rng.randint(1, 100) for _ in costs)
        minimum = tuple(rng.randint(1, 5) for _ in costs)
        maximum = tuple(lo + rng.randint(0, 4) for lo in minimum)
        budget = sum(price * lo for price, lo in zip(costs, minimum, strict=True)) + rng.randint(0, 20)
        best, _ = _optimal(costs, coefficients, minimum, maximum, budget)
        possible = product(*(range(lo, hi + 1) for lo, hi in zip(minimum, maximum, strict=True)))
        objective = min(
            _risk(coefficients, counts)
            for counts in possible
            if sum(price * count for price, count in zip(costs, counts, strict=True)) <= budget
        )
        assert _risk(coefficients, best) == objective
    print("enumerated_capped_cases", 240)

    costs = (2, 3, 7)
    minimum = (10**10, 5, 19)
    caps = (None, 7, 19)
    budget = 10**30
    counts, residual = _optimal(costs, (1, 10**40, 10_000), minimum, caps, budget)
    assert counts[1:] == (7, 19)
    spent = sum(price * count for price, count in zip(costs, counts, strict=True))
    assert 0 <= budget - spent < costs[0]
    print("existing_counts", minimum, "budget", budget, "residual_search", residual, "final_counts", counts)


if __name__ == "__main__":
    main()
