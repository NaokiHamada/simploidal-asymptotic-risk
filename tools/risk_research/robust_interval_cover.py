"""Exact robust count budgets for interval supports with a one-row improvement."""

from collections.abc import Sequence
from fractions import Fraction

from tools.risk_research.minimum_count_budget import _validate_budget_floors


def minimum_interval_robust_counts(
    profiles: Sequence[Sequence[Fraction]], floors: Sequence[int], target: Fraction
) -> tuple[int, ...]:
    """Return minimum counts when every binding profile is hit by one extra row."""
    _validate_budget_floors(floors, 1)
    if not isinstance(target, Fraction) or target <= 0:
        raise ValueError("the target must be a positive fraction")
    intervals = []
    for costs in profiles:
        if len(costs) != len(floors) or any(not isinstance(cost, Fraction) or cost < 0 for cost in costs):
            raise ValueError("each profile must provide one nonnegative fraction per floor")
        gap = sum(cost / floor for cost, floor in zip(costs, floors, strict=True)) - target
        if gap <= 0:
            continue
        support = [i for i, cost in enumerate(costs) if cost]
        left, right = support[0], support[-1]
        if len(support) != right - left + 1:
            raise ValueError("each binding support must be an interval")
        if any(costs[i] / (floors[i] * (floors[i] + 1)) < gap for i in support):
            raise ValueError("one extra count at any face in a binding profile must attain the target")
        intervals.append((right, left))

    chosen = set()
    previous = -1
    for right, left in sorted(intervals):
        if previous < left:
            chosen.add(right)
            previous = right
    return tuple(floor + (i in chosen) for i, floor in enumerate(floors))
