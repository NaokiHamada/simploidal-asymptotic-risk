"""Dual lower certificates and exact independent blocks for robust risk."""

from collections.abc import Sequence
from fractions import Fraction
from itertools import accumulate
from math import ceil, isqrt

from tools.risk_research.finite_marginals import minimum_marginal_allocation
from tools.risk_research.minimum_count_budget import _validate_budget_floors
from tools.risk_research.penalized_pooling import _sum_bounds
from tools.risk_research.target_risk_budget import _first_true, minimum_target_risk_budget

_SharedBlock = tuple[list[int], tuple[Fraction, ...], tuple[int, ...], Fraction, Fraction]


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


def _risk_at_counts(costs: Sequence[Fraction], counts: Sequence[int]) -> Fraction:
    return sum((cost / count for cost, count in zip(costs, counts, strict=True)), Fraction(0))


def _fold_unary_profiles(
    profiles: Sequence[Sequence[Fraction]], floors: Sequence[int], targets: Sequence[Fraction]
) -> tuple[list[int], list[tuple[Sequence[Fraction], Fraction]]]:
    raised = list(floors)
    remaining = []
    for profile, target in zip(profiles, targets, strict=True):
        support = [i for i, cost in enumerate(profile) if cost]
        if len(support) == 1:
            i = support[0]
            raised[i] = max(raised[i], ceil(profile[i] / target))
        elif support:
            remaining.append((profile, target))
    return raised, [(profile, target) for profile, target in remaining if _risk_at_counts(profile, raised) > target]


def _shared_counts_at(
    base: list[int], blocks: Sequence[_SharedBlock], shared: int, count: int
) -> tuple[tuple[int, ...], int | None]:
    counts = base.copy()
    counts[shared] = count
    changes = []
    for indices, costs, local_floors, common, target in blocks:
        budget = minimum_target_risk_budget(costs, local_floors, target - common / count)
        local_counts = minimum_marginal_allocation(costs, local_floors, budget)
        for i, allocation in zip(indices, local_counts, strict=True):
            counts[i] = allocation
        if budget > sum(local_floors):
            one_less = minimum_marginal_allocation(costs, local_floors, budget - 1)
            room = target - _risk_at_counts(costs, one_less)
            if room > 0:
                changes.append(ceil(common / room))
    return tuple(counts), min(changes, default=None)


class _PrivateBudgetLowerBound:
    def __init__(self, costs: Sequence[Fraction], floors: Sequence[int], bits: int) -> None:
        self.scale = max(costs)
        roots_and_floors = []
        for cost, floor in zip(costs, floors, strict=True):
            relative = cost / self.scale
            numerator, denominator = isqrt(relative.numerator), isqrt(relative.denominator)
            if numerator**2 == relative.numerator and denominator**2 == relative.denominator:
                root = Fraction(numerator, denominator)
            else:
                root = Fraction(isqrt((relative.numerator << (2 * bits)) // relative.denominator), 1 << bits)
            if root:
                roots_and_floors.append((root, floor))
        self.active = sorted(roots_and_floors, key=lambda item: item[1] / item[0])
        self.roots = list(accumulate((root for root, _ in self.active), initial=Fraction(0)))
        self.floors = list(accumulate((floor for _, floor in self.active), initial=0))
        self.suffix_risks = list(
            reversed(list(accumulate((root**2 / floor for root, floor in reversed(self.active)), initial=Fraction(0))))
        )

    def extra(self, target: Fraction) -> Fraction:
        normalized = target / self.scale
        if normalized >= self.suffix_risks[0]:
            return Fraction(0)

        def next_inactive(index: int) -> bool:
            root, floor = self.active[index]
            return self.roots[index] * root <= (normalized - self.suffix_risks[index]) * floor

        end = _first_true(1, len(self.active), next_inactive)
        return self.roots[end] ** 2 / (normalized - self.suffix_risks[end]) - self.floors[end]


def minimum_shared_face_robust_counts(
    profiles: Sequence[Sequence[Fraction]],
    floors: Sequence[int],
    targets: Sequence[Fraction],
    shared: int,
) -> tuple[int, ...]:
    """Minimize the total when binding profiles overlap only at a given face."""
    _validate_profiles(profiles, floors, targets)
    if type(shared) is not int or not 0 <= shared < len(floors):
        raise ValueError("shared must index a face")
    base, binding = _fold_unary_profiles(profiles, floors, targets)
    if sum(bool(profile[shared]) for profile, _ in binding) <= 1:
        return minimum_disjoint_robust_counts(
            [profile for profile, _ in binding], base, [target for _, target in binding]
        )
    lower = base[shared]
    claimed: set[int] = set()
    blocks: list[_SharedBlock] = []
    for profile, target in binding:
        indices = [i for i, cost in enumerate(profile) if cost and i != shared]
        common = profile[shared]
        if not claimed.isdisjoint(indices):
            raise ValueError("binding profiles may overlap only at the shared face")
        claimed.update(indices)
        costs = tuple(profile[i] for i in indices)
        local_floors = tuple(base[i] for i in indices)
        if not common:
            budget = minimum_target_risk_budget(costs, local_floors, target)
            for i, count in zip(indices, minimum_marginal_allocation(costs, local_floors, budget), strict=True):
                base[i] = count
            continue
        # A positive private risk makes this lower constraint strict.
        lower = max(lower, common // target + 1)
        blocks.append((indices, costs, local_floors, common, target))

    initial = max(lower, max(ceil(2 * common / target) for _, _, _, common, target in blocks))
    best, _ = _shared_counts_at(base, blocks, shared, initial)
    best_total = sum(best)
    others = sum(base) - base[shared]
    upper = best_total - others
    bits = max(32, best_total.bit_length() + 8)
    bounds = [
        (_PrivateBudgetLowerBound(costs, minima, bits), common, target) for _, costs, minima, common, target in blocks
    ]

    def relaxed(count: int) -> Fraction:
        return Fraction(count + others) + sum(
            (bound.extra(target - common / count) for bound, common, target in bounds),
            Fraction(0),
        )

    center = _first_true(lower, upper, lambda x: relaxed(x + 1) >= relaxed(x))
    if center != initial:
        counts, _ = _shared_counts_at(base, blocks, shared, center)
        total = sum(counts)
        if total < best_total:
            best, best_total = counts, total
    certificate = ceil(relaxed(center))
    if best_total <= certificate:
        return best

    shared_count = _first_true(lower, center, lambda x: relaxed(x) <= best_total - 1)
    while certificate < best_total and shared_count + others < best_total:
        if shared_count >= center and relaxed(shared_count) > best_total - 1:
            break
        counts, next_count = _shared_counts_at(base, blocks, shared, shared_count)
        total = sum(counts)
        if total < best_total:
            best, best_total = counts, total
        if next_count is None:
            break
        shared_count = next_count
    return best
