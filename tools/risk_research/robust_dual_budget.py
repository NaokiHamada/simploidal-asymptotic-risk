"""Dual lower certificates and exact independent blocks for robust risk."""

from collections.abc import Sequence
from fractions import Fraction
from math import ceil

from tools.risk_research.finite_marginals import minimum_marginal_allocation
from tools.risk_research.minimum_count_budget import _validate_budget_floors
from tools.risk_research.penalized_pooling import _sum_bounds
from tools.risk_research.target_risk_budget import minimum_target_risk_budget


def _validate_profiles(profiles: Sequence[Sequence[Fraction]], floors: Sequence[int], targets: Sequence[Fraction]) -> None:
    _validate_budget_floors(floors, 1)
    if len(targets) != len(profiles) or any(not isinstance(target, Fraction) or target <= 0 for target in targets):
        raise ValueError("provide one positive rational target per profile")
    if any(
        len(costs) != len(floors) or any(not isinstance(cost, Fraction) or cost < 0 for cost in costs) for costs in profiles
    ):
        raise ValueError("each profile must provide one nonnegative fraction per floor")


def robust_budget_dual_lower_bound(
    profiles: Sequence[Sequence[Fraction]],
    floors: Sequence[int],
    targets: Sequence[Fraction],
    multipliers: Sequence[Fraction],
    *,
    bits: int = 80,
) -> int:
    """Return a certified integer lower bound from a dual multiplier vector."""
    _validate_profiles(profiles, floors, targets)
    if len(multipliers) != len(profiles) or any(not isinstance(weight, Fraction) or weight < 0 for weight in multipliers):
        raise ValueError("provide one nonnegative rational multiplier per profile")
    if type(bits) is not int or bits < 1:
        raise ValueError("bits must be a positive integer")
    rational = -sum((weight * target for weight, target in zip(multipliers, targets, strict=True)), Fraction(0))
    radicals = []
    for i, floor in enumerate(floors):
        weighted = sum((weight * profile[i] for weight, profile in zip(multipliers, profiles, strict=True)), Fraction(0))
        if weighted <= floor**2:
            rational += floor + weighted / floor
        else:
            radicals.append(4 * weighted)
    lower, _ = _sum_bounds(radicals, bits)
    return max(sum(floors), ceil(rational + Fraction(lower, 1 << bits)))


def minimum_disjoint_robust_counts(
    profiles: Sequence[Sequence[Fraction]], floors: Sequence[int], targets: Sequence[Fraction]
) -> tuple[int, ...]:
    """Return exact counts when profiles binding at the floors have disjoint support."""
    _validate_profiles(profiles, floors, targets)
    counts = list(floors)
    claimed: set[int] = set()
    for profile, target in zip(profiles, targets, strict=True):
        if sum(cost / floor for cost, floor in zip(profile, floors, strict=True)) <= target:
            continue
        indices = [i for i, cost in enumerate(profile) if cost]
        if not claimed.isdisjoint(indices):
            raise ValueError("binding risk profiles must have disjoint support")
        claimed.update(indices)
        local_costs = [profile[i] for i in indices]
        local_floors = [floors[i] for i in indices]
        budget = minimum_target_risk_budget(local_costs, local_floors, target)
        for i, count in zip(indices, minimum_marginal_allocation(local_costs, local_floors, budget), strict=True):
            counts[i] = count
    return tuple(counts)
