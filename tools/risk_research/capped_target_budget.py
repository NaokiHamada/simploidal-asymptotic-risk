"""Invert the optimal finite risk with at most two distinct counts."""

from collections.abc import Callable, Sequence
from fractions import Fraction
from itertools import accumulate
from math import ceil, gcd, isqrt

from tools.risk_research.finite_two_counts import minimum_two_count_allocation
from tools.risk_research.minimum_count_budget import _validate_budget_floors, minimum_count_budget


def _first_sufficient_index(lower: int, upper: int, sufficient: Callable[[int], bool]) -> int:
    while lower < upper:
        middle = (lower + upper) // 2
        if sufficient(middle):
            upper = middle
        else:
            lower = middle + 1
    return lower


def _relaxed_budget(left: Fraction, right: Fraction, target: Fraction) -> int:
    """Compute the ceiling of (sqrt(left) + sqrt(right))**2 / target."""
    center = (left + right) / target
    square = 4 * left * right / target**2
    root = isqrt(square.numerator // square.denominator)
    upper = ceil(center) + root + int(root**2 != square)
    difference = upper - 1 - center
    return upper - int(difference >= 0 and difference**2 >= square)


def minimum_two_count_risk_budget(
    coefficients: Sequence[Fraction], floors: Sequence[int], target: Fraction
) -> int:
    """Return the least feasible total meeting the target with at most two counts."""
    _validate_budget_floors(floors, 2)
    if len(coefficients) != len(floors) or any(not isinstance(cost, Fraction) or cost < 0 for cost in coefficients):
        raise ValueError("coefficients must supply one nonnegative fraction per floor")
    if not isinstance(target, Fraction) or target <= 0:
        raise ValueError("target must be a positive fraction")
    size = len(floors)
    floor_budget = minimum_count_budget(floors, 2)
    prefix = list(accumulate(sorted(coefficients), initial=Fraction(0)))
    total_cost = prefix[-1]
    if not total_cost:
        return floor_budget
    best = size * max(max(floors), ceil(total_cost / target))

    # In a fixed group size, the best relaxed split is at an extreme of the
    # coefficient sum, by concavity. The complement accounts for the other extreme.
    lower_by_divisor = {size: ceil(size * total_cost / target)}
    for split in range(1, size):
        left = split * prefix[split]
        right = (size - split) * (total_cost - prefix[split])
        divisor = gcd(size, split)
        lower = _relaxed_budget(left, right, target)
        incumbent = lower_by_divisor.get(divisor)
        if incumbent is None or lower < incumbent:
            lower_by_divisor[divisor] = lower

    def meets_target(budget: int) -> bool:
        counts = minimum_two_count_allocation(coefficients, floors, budget)
        return counts is not None and sum(
            cost / count for cost, count in zip(coefficients, counts, strict=True)
        ) <= target

    candidates = []
    for residue in range(size):
        relaxed = min(bound for divisor, bound in lower_by_divisor.items() if residue % divisor == 0)
        lower = max(floor_budget, relaxed)
        candidates.append((lower + (residue - lower) % size, residue))
    for lower, residue in sorted(candidates):
        if lower >= best:
            break
        first = (lower - residue) // size
        upper = (best - 1 - residue) // size
        for index in range(first, min(first + 2, upper + 1)):
            budget = size * index + residue
            if meets_target(budget):
                best = budget
                break
        else:
            if first + 2 <= upper and meets_target(size * upper + residue):
                index = _first_sufficient_index(first + 2, upper, lambda value: meets_target(size * value + residue))
                best = size * index + residue
    return best
