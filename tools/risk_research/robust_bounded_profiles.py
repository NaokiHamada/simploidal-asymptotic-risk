"""Exact robust count plans within a prescribed number of additional rows."""

from collections.abc import Iterator, Sequence
from fractions import Fraction
from math import ceil

from tools.risk_research.finite_marginals import minimum_marginal_allocation
from tools.risk_research.robust_dual_budget import (
    _fold_unary_profiles,
    _validate_profiles,
)

_Profile = tuple[tuple[tuple[int, Fraction], ...], Fraction]
_State = tuple[int, tuple[int, ...]]


def _branch_faces(
    counts: tuple[int, ...], profiles: Sequence[_Profile], remaining: int
) -> tuple[int, ...] | None:
    selected: tuple[tuple[int, Fraction], ...] = ()
    for support, target in profiles:
        gap = sum(cost / counts[i] for i, cost in support) - target
        if gap <= 0:
            continue
        best_gain = max(cost / (counts[i] * (counts[i] + 1)) for i, cost in support)
        if ceil(gap / best_gain) > remaining:
            return None
        if not selected or len(support) < len(selected):
            selected = support
    ordered = sorted(
        selected, key=lambda item: -item[1] / (counts[item[0]] * (counts[item[0]] + 1))
    )
    return tuple(i for i, _ in ordered)


def _children(
    counts: tuple[int, ...], used: int, branch: tuple[int, ...]
) -> Iterator[_State]:
    for i in branch:
        yield used + 1, (*counts[:i], counts[i] + 1, *counts[i + 1 :])


def minimum_bounded_robust_counts(
    profiles: Sequence[Sequence[Fraction]],
    floors: Sequence[int],
    targets: Sequence[Fraction],
    extra_rows: int,
) -> tuple[int, ...] | None:
    """Minimize total rows within the given allowance above the original floors."""
    _validate_profiles(profiles, floors, targets)
    if type(extra_rows) is not int or extra_rows < 0:
        raise ValueError("extra_rows must be a nonnegative integer")
    raised, binding = _fold_unary_profiles(profiles, floors, targets)
    used = sum(raised) - sum(floors)
    if used > extra_rows:
        return None
    if len(binding) == 1:
        profile, target = binding[0]
        lower = sum(raised)
        upper = lower + extra_rows - used

        def counts_at(budget: int) -> tuple[int, ...]:
            return minimum_marginal_allocation(profile, raised, budget)

        def meets(counts: tuple[int, ...]) -> bool:
            return (
                sum(cost / count for cost, count in zip(profile, counts, strict=True))
                <= target
            )

        if not meets(counts_at(upper)):
            return None
        while lower < upper:
            middle = (lower + upper) // 2
            if meets(counts_at(middle)):
                upper = middle
            else:
                lower = middle + 1
        return counts_at(lower)
    constraints = [
        (tuple((i, cost) for i, cost in enumerate(profile) if cost), target)
        for profile, target in binding
    ]
    pending: list[Iterator[_State]] = [iter(((used, tuple(raised)),))]
    visited: set[tuple[int, ...]] = set()
    best = None
    limit = extra_rows
    while pending:
        state = next(pending[-1], None)
        if state is None:
            pending.pop()
            continue
        used, counts = state
        if used > limit or counts in visited:
            continue
        visited.add(counts)
        branch = _branch_faces(counts, constraints, limit - used)
        if branch is None:
            continue
        if not branch:
            best, limit = counts, used - 1
            continue
        pending.append(_children(counts, used, branch))
    return best
