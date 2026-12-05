"""Replay cost-sensitive fixed-site allocations using exact rational values."""

from fractions import Fraction
from itertools import product
from math import ceil, floor, isqrt
from random import Random


def _reference_counts(costs: tuple[int, ...], coefficients: tuple[int, ...], budget: int) -> tuple[Fraction, ...]:
    ratios = [Fraction(coefficient, cost) for coefficient, cost in zip(coefficients, costs, strict=True)]
    largest = max(ratios)
    denominator = 1 << (2 * (sum(costs) + 1) * budget).bit_length()

    weights = []
    for ratio in ratios:
        scaled_square = ratio / largest * denominator**2
        weights.append(Fraction(isqrt(scaled_square // 1), denominator))

    active = set(range(len(costs)))
    counts = [Fraction(1)] * len(costs)
    remaining = budget
    while active:
        scale = remaining / sum((costs[i] * weights[i] for i in active), Fraction(0))
        clamped = {i for i in active if scale * weights[i] < 1}
        if not clamped:
            for i in active:
                counts[i] = scale * weights[i]
            break
        remaining -= sum(costs[i] for i in clamped)
        active -= clamped
    assert sum(cost * count for cost, count in zip(costs, counts, strict=True)) == budget
    return tuple(counts)


def _transition(
    previous: list[Fraction], cost: int, coefficient: int, lower: int, upper: int
) -> tuple[list[Fraction], list[int]]:
    current = previous.copy()
    increment = [0] * len(previous)

    def search(residue: int, row_start: int, row_stop: int, col_start: int, col_stop: int) -> None:
        if row_start > row_stop:
            return
        row = (row_start + row_stop) // 2
        first = max(col_start, row - (upper - lower))
        last = min(col_stop, row)
        value, column = min(
            (previous[residue + cost * k] + Fraction(coefficient, lower + row - k), k)
            for k in range(first, last + 1)
        )
        available = residue + cost * row
        current[available] = value
        increment[available] = row - column
        search(residue, row_start, row - 1, col_start, column)
        search(residue, row + 1, row_stop, column, col_stop)

    for residue in range(min(cost, len(previous))):
        limit = (len(previous) - 1 - residue) // cost
        search(residue, 0, limit, 0, limit)
    return current, increment


def _risk(coefficients: tuple[int, ...], counts: tuple[int, ...]) -> Fraction:
    return sum((Fraction(a, count) for a, count in zip(coefficients, counts, strict=True)), Fraction(0))


def _allocate(costs: tuple[int, ...], coefficients: tuple[int, ...], budget: int) -> tuple[tuple[int, ...], int]:
    reference = _reference_counts(costs, coefficients, budget)
    window = sum(costs) + 1
    lower = [max(1, ceil(count - window)) for count in reference]
    upper = [floor(count + window) for count in reference]
    residual = budget - sum(cost * count for cost, count in zip(costs, lower, strict=True))
    assert 0 <= residual <= sum(costs) * (sum(costs) + 2)
    previous = [Fraction(0)] * (residual + 1)
    decisions = []
    for cost, coefficient, left, right in zip(costs, coefficients, lower, upper, strict=True):
        previous, increments = _transition(previous, cost, coefficient, left, right)
        decisions.append(increments)

    remaining = residual
    result = lower.copy()
    for i in reversed(range(len(costs))):
        increment = decisions[i][remaining]
        result[i] += increment
        remaining -= costs[i] * increment
    return tuple(result), residual


def _check_small_cases() -> None:
    rng = Random(20261212)
    trials = 240
    for _ in range(trials):
        count = rng.randint(1, 4)
        costs = tuple(rng.randint(1, 7) for _ in range(count))
        coefficients = tuple(rng.randint(1, 100) for _ in range(count))
        budget = sum(costs) + rng.randint(0, 18)
        allocation, _ = _allocate(costs, coefficients, budget)
        baseline = sum(costs)
        candidates = product(*(range(1, (budget - baseline) // cost + 2) for cost in costs))
        optimum = min(
            _risk(coefficients, counts)
            for counts in candidates
            if sum(cost * n for cost, n in zip(costs, counts, strict=True)) <= budget
        )
        assert _risk(coefficients, allocation) == optimum
        assert sum(cost * n for cost, n in zip(costs, allocation, strict=True)) <= budget
    print("enumerated_cases", trials)


def main() -> None:
    _check_small_cases()
    assert _risk((3, 4), (1, 2)) < _risk((3, 4), (2, 1))
    subset_weights = (3, 5, 9)
    subset_coefficients = tuple(2 * price for price in subset_weights)
    for target, attainable in ((7, False), (8, True)):
        counts, _ = _allocate(subset_weights, subset_coefficients, sum(subset_weights) + target)
        assert (_risk(subset_coefficients, counts) <= 2 * sum(subset_weights) - target) == attainable
        print("subset_sum_target", target, "attained", attainable)
    price = 100
    counts, _ = _allocate((1, price), (1, 4 * price), 2 * price)
    assert counts == (price, 1)
    print("near_maximal_window_distance", counts[0] - 1)
    costs = (2, 3, 7, 11)
    coefficients = (50, 47, 567, 43)
    large_budgets = (100, 1_000_000_019, 10**30)
    for budget in large_budgets:
        counts, residual = _allocate(costs, coefficients, budget)
        spent = sum(cost * count for cost, count in zip(costs, counts, strict=True))
        assert 0 <= budget - spent < min(costs)
        print("budget", budget, "searched_budget", residual, "spent", spent, "counts", counts)


if __name__ == "__main__":
    main()
