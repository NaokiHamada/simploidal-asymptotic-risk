"""Select the largest finite-allocation marginal gains without listing them."""

from collections.abc import Sequence
from fractions import Fraction
from heapq import heapify, heapreplace
from math import isqrt

from tools.risk_research.minimum_count_budget import _validate_budget_floors


def _counts_above(scaled: Sequence[Fraction], floors: Sequence[int], budget: int, cutoff: int) -> list[int]:
    """Count all strict marginal gains above a positive integer cutoff."""
    counts = []
    for coefficient, floor in zip(scaled, floors, strict=True):
        if not coefficient:
            counts.append(floor)
            continue
        bound = (coefficient.numerator - 1) // (coefficient.denominator * cutoff)
        last = (isqrt(1 + 4 * bound) - 1) // 2
        counts.append(max(floor, min(budget, last + 1)))
    return counts


def minimum_marginal_allocation(
    coefficients: Sequence[Fraction], floors: Sequence[int], budget: int
) -> tuple[int, ...]:
    """Return the unrestricted integer optimum, preferring earlier faces at ties."""
    _validate_budget_floors(floors, 1)
    if len(coefficients) != len(floors) or any(not isinstance(cost, Fraction) or cost < 0 for cost in coefficients):
        raise ValueError("coefficients must supply one nonnegative fraction per floor")
    reserved = sum(floors)
    if type(budget) is not int or budget < reserved:
        raise ValueError("budget must be an integer at least as large as the sum of floors")
    counts = list(floors)
    maximum = max(coefficients)
    if not maximum:
        counts[0] += budget - reserved
        return tuple(counts)
    if budget - reserved > len(floors):
        scale = budget * (budget + 1) ** 2
        scaled = [coefficient * scale / maximum for coefficient in coefficients]
        low, high = budget + 1, scale // 2
        while high - low > 1 and budget - reserved > len(floors):
            middle = (low + high) // 2
            proposed = _counts_above(scaled, floors, budget, middle)
            used = sum(proposed)
            if used <= budget:
                high = middle
                counts, reserved = proposed, used
            else:
                low = middle

    gains = [(-coefficient / (count * (count + 1)), i) for i, (coefficient, count) in enumerate(zip(coefficients, counts, strict=True))]
    heapify(gains)
    for _ in range(budget - reserved):
        _, i = gains[0]
        counts[i] += 1
        count = counts[i]
        heapreplace(gains, (-coefficients[i] / (count * (count + 1)), i))
    return tuple(counts)
