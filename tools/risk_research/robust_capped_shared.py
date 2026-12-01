"""Exact capped search when binding risk profiles share one fitting face."""

from collections import Counter
from collections.abc import Callable, Sequence
from fractions import Fraction
from math import ceil, lcm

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
    _minimum_target_risk_budget,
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
        budget = _minimum_target_risk_budget(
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


def _private_rows_bound(block: _SharedBlock, bits: int) -> Callable[[int], Fraction]:
    _, costs, floors, common, target = block
    bound = _PrivateBudgetLowerBound(costs, floors, bits)
    floor_total = sum(floors)

    def required(count: int) -> Fraction:
        return floor_total + bound.extra(target - common / count)

    return required


def _minimum_private_offset(
    required: Callable[[int], Fraction],
    first: int,
    last: int,
    available: int,
    period: int,
    share: int,
) -> int:
    def offset(count: int) -> Fraction:
        return period * required(count) - share * (available - count)

    center = _first_true(first, last, lambda count: offset(count + 1) >= offset(count))
    return ceil(offset(center))


def _uniform_shared_residues(
    bounds: Sequence[Callable[[int], Fraction]], first: int, last: int, available: int
) -> frozenset[int]:
    size = len(bounds)
    offsets = [
        _minimum_private_offset(bound, first, last, available, size, 1)
        for bound in bounds
    ]
    residues = Counter(offset % size for offset in offsets)
    total = sum(offset + (-offset) % size for offset in offsets)
    allowed = set()
    for residue in range(size):
        shared = (residue + available) % size
        if total <= 0 and first + (shared - first) % size <= last:
            allowed.add(shared)
        # Increasing the residue raises every rounded offset by one, except
        # those that wrap down by a full period.
        total += size * (1 - residues[(residue + 1) % size])
    return frozenset(allowed)


def _weighted_shared_residues(
    bounds: Sequence[Callable[[int], Fraction]],
    first: int,
    last: int,
    available: int,
    period: int,
    shares: Sequence[int],
) -> frozenset[int]:
    offsets = [
        _minimum_private_offset(bound, first, last, available, period, share)
        for bound, share in zip(bounds, shares, strict=True)
    ]
    return frozenset(
        count
        for count in range(period)
        if first + (count - first) % period <= last
        and sum(
            offset + (share * (count - available) - offset) % period
            for offset, share in zip(offsets, shares, strict=True)
        )
        <= 0
    )


def _shared_count_residues(
    blocks: Sequence[_SharedBlock], first: int, last: int, available: int, bits: int
) -> tuple[int, frozenset[int]]:
    size = len(blocks)
    bounds = [_private_rows_bound(block, bits) for block in blocks]
    uniform = _uniform_shared_residues(bounds, first, last, available)
    if not uniform or last - first < 64 or size > 8:
        return size, uniform

    estimates = [bound((first + last) // 2) for bound in bounds]
    total = sum(estimates, Fraction(0))
    fractions = [(estimate / total).limit_denominator(64) for estimate in estimates]
    period = lcm(*(fraction.denominator for fraction in fractions))
    if not 1 < period <= 256 or sum(fractions) != 1:
        return size, uniform
    shares = [int(fraction * period) for fraction in fractions]
    if period == size and all(share == 1 for share in shares):
        return size, uniform
    weighted = _weighted_shared_residues(bounds, first, last, available, period, shares)
    if len(weighted) * size < len(uniform) * period:
        return period, weighted
    return size, uniform


def _next_allowed_shared_count(
    count: int, period: int, residues: frozenset[int]
) -> int:
    if count % period in residues:
        return count
    return count + min((residue - count) % period for residue in residues)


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
    shared_is_coupled = sum(bool(profile[shared]) for profile, _ in binding) > 1
    claimed: set[int] = set()
    blocks: list[_SharedBlock] = []
    for profile, target in binding:
        indices = [
            i
            for i, cost in enumerate(profile)
            if cost and (i != shared or not shared_is_coupled)
        ]
        if not claimed.isdisjoint(indices):
            raise ValueError("binding profiles may overlap only at the shared face")
        claimed.update(indices)
        costs = tuple(profile[i] for i in indices)
        local_floors = tuple(base[i] for i in indices)
        common = profile[shared] if shared_is_coupled else Fraction(0)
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
            budget = _minimum_target_risk_budget(
                costs, local_floors, target, feasible_total=limit
            )
            for i, rows in zip(
                indices,
                minimum_marginal_allocation(costs, local_floors, budget),
                strict=True,
            ):
                base[i] = rows

    if not blocks:
        return tuple(base)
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
    period, allowed = _shared_count_residues(
        blocks, first, last, maximum_total + private_offset, bits
    )
    if not allowed:
        return None
    trial = _next_allowed_shared_count(center, period, allowed)
    if trial > last:
        trial = center - min((center - residue) % period for residue in allowed)
    center = trial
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
        period, allowed = _shared_count_residues(
            blocks, first, last, maximum_total + private_offset, bits
        )
    count = first
    if count == center:
        if change is None:
            return best
        count = change
    while count <= last and allowed:
        count = _next_allowed_shared_count(count, period, allowed)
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
            period, allowed = _shared_count_residues(
                blocks, count, last, maximum_total + private_offset, bits
            )
        elif change is None:
            break
        else:
            count = change
    return best
