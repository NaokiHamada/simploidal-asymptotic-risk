"""The least unrestricted finite budget for a population-risk target."""

from collections import Counter
from collections.abc import Callable, Sequence
from fractions import Fraction
from itertools import accumulate
from math import ceil, isqrt

from tools.risk_research.finite_marginals import minimum_marginal_allocation
from tools.risk_research.minimum_count_budget import _validate_budget_floors
from tools.risk_research.penalized_pooling import _radical_order, _sum_bounds


def _first_true(lower: int, upper: int, condition: Callable[[int], bool]) -> int:
    while lower < upper:
        middle = (lower + upper) // 2
        if condition(middle):
            upper = middle
        else:
            lower = middle + 1
    return lower


def _active_risk_target(
    coefficients: Sequence[Fraction],
    floors: Sequence[int],
    baseline: Fraction,
    target: Fraction,
    max_bits: int,
) -> tuple[tuple[Fraction, ...], int, int, Fraction]:
    by_threshold = sorted(
        ((c, p) for c, p in zip(coefficients, floors, strict=True) if c),
        key=lambda face: face[1] ** 2 / face[0],
    )
    residual = list(
        accumulate(
            (cost / floor for cost, floor in by_threshold), initial=target - baseline
        )
    )

    def root_terms(end: int) -> tuple[Fraction, ...]:
        multiplicities = Counter(cost for cost, _ in by_threshold[:end])
        return tuple(cost * count**2 for cost, count in multiplicities.items())

    def inactive(index: int) -> bool:
        remaining_target = residual[index]
        if remaining_target <= 0:
            return False
        cost, floor = by_threshold[index]
        bound = (remaining_target * floor) ** 2 / cost
        return _radical_order(root_terms(index), (bound,), max_bits) <= 0

    active = _first_true(0, len(by_threshold), inactive)
    inactive_rows = sum(floors) - sum(floor for _, floor in by_threshold[:active])
    return root_terms(active), active, inactive_rows, residual[active]


def _active_budget_bounds(
    terms: tuple[Fraction, ...], target: Fraction, max_bits: int
) -> tuple[int, int]:
    """Enclose the least continuous active budget rounded upward."""
    if len(terms) == 1:
        budget = ceil(terms[0] / target)
        return budget, budget
    if len(terms) == 2:
        first, second = terms
        center = (first + second) / target
        square = 4 * first * second / target**2
        floor_root = isqrt(square.numerator // square.denominator)
        candidate = ceil(center) + floor_root + (floor_root**2 != square)
        difference = candidate - 1 - center
        budget = candidate - (difference >= 0 and difference**2 >= square)
        return budget, budget

    largest = max(terms)
    terms = tuple(term / largest for term in terms)
    target /= largest
    maximum = ceil(len(terms) * sum(terms, Fraction(0)) / target)
    bits = min(max_bits, max(32, maximum.bit_length() + 8))
    low, high = _sum_bounds(terms, bits)
    scale = (1 << (2 * bits)) * target
    return ceil(low**2 / scale), min(maximum, ceil(high**2 / scale))


def minimum_target_risk_budget(
    coefficients: Sequence[Fraction],
    floors: Sequence[int],
    target: Fraction,
    *,
    max_bits: int = 4096,
) -> int:
    """Return the smallest total whose optimal unrestricted risk meets the target."""
    return _minimum_target_risk_budget(coefficients, floors, target, max_bits=max_bits)


def _minimum_target_risk_budget(
    coefficients: Sequence[Fraction],
    floors: Sequence[int],
    target: Fraction,
    *,
    max_bits: int = 4096,
    feasible_total: int | None = None,
    total_cap: int | None = None,
) -> int:
    """Use a feasible upper bound or return one past an infeasible cap."""
    _validate_budget_floors(floors, 1)
    if len(coefficients) != len(floors) or any(
        not isinstance(cost, Fraction) or cost < 0 for cost in coefficients
    ):
        raise ValueError("coefficients must supply one nonnegative fraction per floor")
    if not isinstance(target, Fraction) or target <= 0:
        raise ValueError("target must be a positive fraction")
    if type(max_bits) is not int or max_bits < 1:
        raise ValueError("max_bits must be a positive integer")
    if total_cap is not None and total_cap < sum(floors):
        return total_cap + 1
    baseline = sum(
        (cost / floor for cost, floor in zip(coefficients, floors, strict=True)),
        Fraction(0),
    )
    if baseline <= target:
        return sum(floors)

    def meets_integer_target(budget: int) -> bool:
        counts = minimum_marginal_allocation(coefficients, floors, budget)
        return (
            sum(cost / count for cost, count in zip(coefficients, counts, strict=True))
            <= target
        )

    scale = max(coefficients)
    scaled = [cost / scale for cost in coefficients]
    try:
        terms, active, inactive_rows, remaining_target = _active_risk_target(
            scaled, floors, baseline / scale, target / scale, max_bits
        )
        lower_active, upper_active = _active_budget_bounds(
            terms, remaining_target, max_bits
        )
        lower = max(sum(floors) + 1, inactive_rows + lower_active)
        upper = inactive_rows + upper_active + active - 1
    except ArithmeticError:
        equal = ceil(sum(coefficients, Fraction(0)) / target)
        lower, upper = sum(floors), sum(max(floor, equal) for floor in floors)
    if feasible_total is not None:
        upper = min(upper, feasible_total)
    if total_cap is not None:
        # Bisection never evaluates a budget at the infeasibility sentinel.
        upper = min(upper, total_cap + 1)
        lower = min(lower, upper)
    return _first_true(lower, upper, meets_integer_target)
