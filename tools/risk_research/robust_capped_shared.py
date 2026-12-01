"""Exact capped search when binding risk profiles share one fitting face."""

from collections.abc import Callable, Sequence
from fractions import Fraction
from math import ceil, floor

from tools.risk_research.finite_marginals import minimum_marginal_allocation
from tools.risk_research.robust_dual_budget import (
    _fold_unary_profiles,
    _PrivateBudgetLowerBound,
    _risk_at_counts,
    _SharedBlock,
    _validate_profiles,
)
from tools.risk_research.target_risk_budget import (
    _first_true,
    minimum_target_risk_budget,
)


def _capped_shared_plateau(
    base: list[int],
    blocks: Sequence[_SharedBlock],
    shared: int,
    count: int,
    maximum_total: int,
) -> tuple[tuple[int, ...] | None, int | None]:
    extra = maximum_total - count - (sum(base) - base[shared])
    counts = base.copy()
    counts[shared] = count
    changes = []
    for indices, costs, floors, common, target in blocks:
        residual = target - common / count
        equal = ceil(sum(costs) / residual)
        ceiling = sum(max(floor, equal) for floor in floors)
        limit = min(sum(floors) + extra, ceiling)
        if limit < ceiling:
            risk = _risk_at_counts(
                costs, minimum_marginal_allocation(costs, floors, limit)
            )
            if risk > residual:
                room = target - risk
                return None, ceil(common / room) if room > 0 else None
        budget = minimum_target_risk_budget(
            costs, floors, residual, feasible_total=limit
        )
        local = minimum_marginal_allocation(costs, floors, budget)
        for i, rows in zip(indices, local, strict=True):
            counts[i] = rows
        if budget > sum(floors):
            reduced = minimum_marginal_allocation(costs, floors, budget - 1)
            room = target - _risk_at_counts(costs, reduced)
            if room > 0:
                changes.append(ceil(common / room))
    return tuple(counts), min(changes, default=None)


def _shared_relaxation(
    blocks: Sequence[_SharedBlock], others: int, bits: int, *, aggregate: bool
) -> Callable[[int], Fraction]:
    if aggregate:
        weights = [
            sum(costs, Fraction(0)) / target for _, costs, _, _, target in blocks
        ]
        mass = sum(weights, Fraction(0))
        average = (
            sum(
                (
                    weight * common / target
                    for weight, (_, _, _, common, target) in zip(
                        weights, blocks, strict=True
                    )
                ),
                Fraction(0),
            )
            / mass
        )
        private_floors = sum(sum(floors) for _, _, floors, _, _ in blocks)

        def aggregated_bound(count: int) -> Fraction:
            private = max(Fraction(private_floors), mass * count / (count - average))
            return Fraction(count + others - private_floors) + private

        return aggregated_bound

    bounds = [
        (_PrivateBudgetLowerBound(costs, floors, bits), common, target)
        for _, costs, floors, common, target in blocks
    ]

    def floor_aware(count: int) -> Fraction:
        return Fraction(count + others) + sum(
            (bound.extra(target - common / count) for bound, common, target in bounds),
            Fraction(0),
        )

    return floor_aware


def _shared_count_relaxed_window(
    relaxed: Callable[[int], Fraction], lower: int, upper: int, maximum_total: int
) -> tuple[int, int, int, int] | None:
    if upper < lower:
        return None
    center = _first_true(
        lower, upper, lambda count: relaxed(count + 1) >= relaxed(count)
    )
    certificate = ceil(relaxed(center))
    if certificate > maximum_total:
        return None
    first = _first_true(lower, center, lambda count: relaxed(count) <= maximum_total)
    last = upper
    if relaxed(upper) > maximum_total:
        last = (
            _first_true(center, upper, lambda count: relaxed(count) > maximum_total) - 1
        )
    return first, center, last, certificate


def _singleton_shared_parities(
    blocks: Sequence[_SharedBlock], first: int, last: int, available: int
) -> tuple[int, ...]:
    if len(blocks) != 2 or any(len(costs) != 1 for _, costs, _, _, _ in blocks):
        return (0, 1)
    allowed = []
    for parity in (0, 1):
        begin = first + (parity - first) % 2
        end = last - (last - parity) % 2
        if begin > end:
            continue
        minima = []
        for _, costs, floors, common, target in blocks:

            def offset(
                index: int,
                cost: Fraction = costs[0],
                minimum: int = floors[0],
                coefficient: Fraction = common,
                goal: Fraction = target,
                start: int = begin,
            ) -> Fraction:
                count = start + 2 * index
                need = max(Fraction(minimum), cost / (goal - coefficient / count))
                return 2 * need - (available - count)

            center = _first_true(
                0, (end - begin) // 2, lambda i: offset(i + 1) >= offset(i)
            )
            minima.append(offset(center))
        low, high = ceil(minima[0]), floor(-minima[1])
        if low + (available - parity - low) % 2 <= high:
            allowed.append(parity)
    return tuple(allowed)


def minimum_capped_shared_face_robust_counts(
    profiles: Sequence[Sequence[Fraction]],
    floors: Sequence[int],
    targets: Sequence[Fraction],
    shared: int,
    maximum_total: int,
) -> tuple[int, ...] | None:
    """Find the least feasible total within a cap for independent private blocks."""
    _validate_profiles(profiles, floors, targets)
    if type(shared) is not int or not 0 <= shared < len(floors):
        raise ValueError("shared must index a face")
    if type(maximum_total) is not int or maximum_total < 0:
        raise ValueError("maximum_total must be a nonnegative integer")
    base, binding = _fold_unary_profiles(profiles, floors, targets)
    if sum(base) > maximum_total:
        return None

    lower = base[shared]
    claimed: set[int] = set()
    blocks: list[_SharedBlock] = []
    for profile, target in binding:
        indices = [i for i, cost in enumerate(profile) if cost and i != shared]
        if not claimed.isdisjoint(indices):
            raise ValueError("binding profiles may overlap only at the shared face")
        claimed.update(indices)
        costs = tuple(profile[i] for i in indices)
        local_floors = tuple(base[i] for i in indices)
        common = profile[shared]
        if common:
            lower = max(lower, common // target + 1)
            blocks.append((indices, costs, local_floors, common, target))
        else:
            extra = maximum_total - sum(base)
            limit = sum(local_floors) + extra
            balanced = ceil(sum(costs) / target)
            limit = min(limit, sum(max(floor, balanced) for floor in local_floors))
            feasible = minimum_marginal_allocation(costs, local_floors, limit)
            if _risk_at_counts(costs, feasible) > target:
                return None
            budget = minimum_target_risk_budget(
                costs, local_floors, target, feasible_total=limit
            )
            for i, rows in zip(
                indices,
                minimum_marginal_allocation(costs, local_floors, budget),
                strict=True,
            ):
                base[i] = rows

    other_floors = sum(base) - base[shared]
    bits = max(32, maximum_total.bit_length() + 8)
    aggregate = len(blocks) >= 32
    relaxed = _shared_relaxation(blocks, other_floors, bits, aggregate=aggregate)
    window = _shared_count_relaxed_window(
        relaxed, lower, maximum_total - other_floors, maximum_total
    )
    if window is None:
        return None
    first, center, last, certificate = window
    if aggregate and last - first >= len(blocks):
        relaxed = _shared_relaxation(blocks, other_floors, bits, aggregate=False)
        window = _shared_count_relaxed_window(relaxed, first, last, maximum_total)
        if window is None:
            return None
        first, center, last, certificate = window

    private_offset = sum(sum(minima) for _, _, minima, _, _ in blocks) - other_floors
    allowed = _singleton_shared_parities(
        blocks, first, last, maximum_total + private_offset
    )
    if not allowed:
        return None
    if center % 2 not in allowed:
        center += 1 if center < last else -1
    best, change = _capped_shared_plateau(base, blocks, shared, center, maximum_total)
    if best is not None and sum(best) > maximum_total:
        best = None
    if best is not None:
        maximum_total = sum(best) - 1
        if maximum_total < certificate:
            return best
        window = _shared_count_relaxed_window(relaxed, first, last, maximum_total)
        if window is None:
            return best
        first, _, last, certificate = window
        allowed = _singleton_shared_parities(
            blocks, first, last, maximum_total + private_offset
        )
    count = first
    if count == center:
        if change is None:
            return best
        count = change
    while count <= last and allowed:
        if count % 2 not in allowed:
            count += 1
            if count > last:
                break
        counts, change = _capped_shared_plateau(
            base, blocks, shared, count, maximum_total
        )
        if counts is not None and sum(counts) <= maximum_total:
            best, maximum_total = counts, sum(counts) - 1
            if maximum_total < certificate:
                return best
            if change is None:
                break
            window = _shared_count_relaxed_window(relaxed, change, last, maximum_total)
            if window is None:
                break
            count, _, last, certificate = window
            allowed = _singleton_shared_parities(
                blocks, count, last, maximum_total + private_offset
            )
        elif change is None:
            break
        else:
            count = change
    return best
