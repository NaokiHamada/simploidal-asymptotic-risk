"""Exact row budgets for tractable probability boxes on overlapping charts."""

from collections import Counter
from collections.abc import Sequence
from fractions import Fraction
from math import ceil

from tools.risk_research.endpoint_marginals import (
    _endpoint_transfer_counts,
    _minimum_counts_near_mixture_bound,
    _mixture_slice_counts,
    _tied_endpoint_counts,
)
from tools.risk_research.finite_marginals import minimum_marginal_allocation
from tools.risk_research.robust_bounded_profiles import minimum_bounded_robust_counts
from tools.risk_research.robust_box_weights import _rational
from tools.risk_research.robust_capped_shared import (
    minimum_capped_shared_face_robust_counts,
)
from tools.risk_research.robust_dual_budget import (
    _fold_unary_profiles,
    _validate_profiles,
)
from tools.risk_research.robust_two_face_target import minimum_two_face_robust_counts


def _endpoint_mixture_candidates(
    first: Sequence[Fraction],
    second: Sequence[Fraction],
    floors: Sequence[int],
    budget: int,
) -> tuple[tuple[Fraction, ...], ...]:
    lo, hi = Fraction(0), Fraction(1)

    def mixture(weight: Fraction) -> tuple[Fraction, ...]:
        return tuple(
            weight * a + (1 - weight) * b for a, b in zip(first, second, strict=True)
        )

    for _ in range(min(192, budget.bit_length() + 12)):
        weight = (lo + hi) / 2
        plan = minimum_marginal_allocation(mixture(weight), floors, budget)
        direction = sum(
            ((a - b) / n for a, b, n in zip(first, second, plan, strict=True)),
            Fraction(0),
        )
        if not direction:
            return (mixture(weight),)
        if direction > 0:
            lo = weight
        else:
            hi = weight
    weight = (lo + hi) / 2
    return tuple(
        dict.fromkeys((mixture(weight.limit_denominator(1024)), mixture(weight)))
    )


def _minimum_one_chart_profile(
    profile: Sequence[Fraction],
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    equal = ceil(sum(profile, Fraction(0)) / target)
    sufficient = sum(max(0, equal - floor) for floor in floors)
    return minimum_bounded_robust_counts(
        (profile,), floors, (target,), min(allowance, sufficient)
    )


def _try_endpoint_certificates(
    first: Sequence[Fraction],
    second: Sequence[Fraction],
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
) -> tuple[
    bool, tuple[int, ...] | None, tuple[tuple[Fraction, ...], tuple[int, ...]] | None
]:
    tested: set[tuple[Fraction, ...]] = set()
    trials: tuple[tuple[Fraction, ...], ...] = (
        tuple(first),
        tuple(second),
        tuple((a + b) / 2 for a, b in zip(first, second, strict=True)),
    )
    budget = sum(floors)
    best_risk = Fraction(0)
    bound: tuple[tuple[Fraction, ...], tuple[int, ...]] | None = None
    for _ in range(8):
        previous = budget
        for fixed in trials:
            if fixed in tested:
                continue
            tested.add(fixed)
            witness = _minimum_one_chart_profile(fixed, floors, target, allowance)
            if witness is None:
                return True, None, None
            risk_first = sum(
                (cost / n for cost, n in zip(first, witness, strict=True)), Fraction(0)
            )
            risk_second = sum(
                (cost / n for cost, n in zip(second, witness, strict=True)), Fraction(0)
            )
            if max(risk_first, risk_second) <= target:
                return True, witness, None
            tied = _tied_endpoint_counts(fixed, first, second, floors, witness, target)
            if tied is not None:
                return True, tuple(tied), None
            total = sum(witness)
            mixture_risk = sum(
                (cost / n for cost, n in zip(fixed, witness, strict=True)), Fraction(0)
            )
            if total >= budget and (
                bound is None or total > budget or mixture_risk > best_risk
            ):
                budget = total
                best_risk = mixture_risk
                bound = fixed, witness
        if allowance <= 512 or budget == previous:
            break
        # A newly certified integer lower bound is a better reference than a loose cap.
        trials = _endpoint_mixture_candidates(first, second, floors, budget)
    return False, None, bound


def _minimum_restricted_two_face_counts(
    profiles: Sequence[Sequence[Fraction]],
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
    support: Sequence[int],
) -> tuple[int, ...] | None:
    first, second = support
    selected = minimum_two_face_robust_counts(
        [(row[first], row[second]) for row in profiles],
        (floors[first], floors[second]),
        target,
        maximum_total=floors[first] + floors[second] + allowance,
    )
    if selected is None:
        return None
    counts = list(floors)
    counts[first], counts[second] = selected
    return tuple(counts)


def _minimum_endpoint_counts(
    profiles: Sequence[Sequence[Fraction]],
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    before, after = profiles
    if all(a <= b for a, b in zip(before, after, strict=True)):
        profiles = (after,)
    elif all(b <= a for a, b in zip(before, after, strict=True)):
        profiles = (before,)
    if len(profiles) == 1:
        return _minimum_one_chart_profile(profiles[0], floors, target, allowance)
    support = [i for i in range(len(floors)) if any(row[i] for row in profiles)]
    if len(support) == 2:
        return _minimum_restricted_two_face_counts(
            profiles, floors, target, allowance, support
        )
    if len(profiles) == 2:
        resolved, certified, bound = _try_endpoint_certificates(
            before, after, floors, target, allowance
        )
        if resolved:
            return certified
        if bound is not None:
            fixed, witness = bound

            budget = sum(witness)

            def solve(raised: list[int], remaining: int) -> tuple[int, ...] | None:
                start = sum(raised)
                low, high = max(start, budget), start + remaining

                def at(total: int) -> list[int] | None:
                    optimum = list(minimum_marginal_allocation(fixed, raised, total))
                    return _mixture_slice_counts(
                        fixed, (before, after), raised, optimum, target
                    )

                counts = at(high)
                if counts is None:
                    return None
                while low < high:
                    middle = (low + high) // 2
                    candidate = at(middle)
                    if candidate is None:
                        low = middle + 1
                    else:
                        counts, high = candidate, middle
                return tuple(counts)

            def feasible_at(cap: int) -> tuple[int, ...] | None:
                counts = (
                    list(witness)
                    if cap == sum(witness)
                    else list(minimum_marginal_allocation(fixed, floors, cap))
                )
                neighbor = _endpoint_transfer_counts(
                    before, after, floors, counts, target
                )
                return None if neighbor is None else tuple(neighbor)

            tangent_reference = minimum_marginal_allocation(
                fixed, floors, max(sum(floors), budget - 1)
            )
            return _minimum_counts_near_mixture_bound(
                fixed,
                (before, after),
                tangent_reference,
                floors,
                witness,
                target,
                allowance,
                solve,
                feasible_at,
            )
    return minimum_bounded_robust_counts(
        profiles, floors, (target,) * len(profiles), allowance
    )


def _shares_only_one_face(
    profiles: Sequence[Sequence[Fraction]],
    floors: Sequence[int],
    target: Fraction,
    shared: int,
) -> bool:
    _, binding = _fold_unary_profiles(profiles, floors, (target,) * len(profiles))
    occurrences = Counter(
        i for row, _ in binding for i, cost in enumerate(row) if cost and i != shared
    )
    return all(count == 1 for count in occurrences.values())


def minimum_shared_chart_box_counts(
    coefficients: Sequence[Sequence[int | Fraction]],
    floors: Sequence[int],
    lower: Sequence[int | Fraction],
    upper: Sequence[int | Fraction],
    target: int | Fraction,
    allowance: int,
    *,
    shared: int,
) -> tuple[int, ...] | None:
    """Reduce fixed, two-chart, and unrestricted weights to robust target budgets."""
    if not (len(coefficients) == len(lower) == len(upper)):
        raise ValueError("Provide one pair of probability bounds per evaluation chart.")
    if type(allowance) is not int or allowance < 0:
        raise ValueError("The allowance must be a nonnegative integer.")
    if type(shared) is not int or not 0 <= shared < len(floors):
        raise ValueError("shared must index a fitted face.")
    rows = [tuple(map(_rational, row)) for row in coefficients]
    goal = _rational(target)
    if goal < 0:
        raise ValueError("The target must be nonnegative.")
    _validate_profiles(rows, floors, (Fraction(1),) * len(rows))
    lo, hi = tuple(map(_rational, lower)), tuple(map(_rational, upper))
    if any(not 0 <= a <= b <= 1 for a, b in zip(lo, hi, strict=True)) or not sum(
        lo
    ) <= 1 <= sum(hi):
        raise ValueError("The chart intervals must admit a probability vector.")
    if not goal:
        available = 1 - sum(lo, Fraction(0))
        possible = (
            row for row, a, b in zip(rows, lo, hi, strict=True) if min(b, a + available)
        )
        return None if any(any(row) for row in possible) else tuple(floors)
    fixed = lo if sum(lo) == 1 else hi if sum(hi) == 1 else None
    variable = [i for i, (a, b) in enumerate(zip(lo, hi, strict=True)) if a < b]
    if fixed is None and len(variable) == 1:
        i = variable[0]
        mass = lo[i] + 1 - sum(lo, Fraction(0))
        fixed = (*lo[:i], mass, *lo[i + 1 :])
    if fixed is not None:
        costs = [
            sum(
                (weight * row[i] for weight, row in zip(fixed, rows, strict=True)),
                Fraction(0),
            )
            for i in range(len(floors))
        ]
        return _minimum_one_chart_profile(costs, floors, goal, allowance)
    active = [i for i, cap in enumerate(hi) if cap]
    profiles = [rows[i] for i in active]
    unrestricted = not any(lo) and all(cap in (0, 1) for cap in hi)
    if unrestricted:
        profiles = list(dict.fromkeys(profiles))
        if len(profiles) == 2 and not _shares_only_one_face(
            profiles, floors, goal, shared
        ):
            return _minimum_endpoint_counts(profiles, floors, goal, allowance)
        return minimum_capped_shared_face_robust_counts(
            profiles,
            floors,
            (goal,) * len(profiles),
            shared,
            sum(floors) + allowance,
        )
    if len(active) == 2:
        first, second = active
        endpoints = (max(lo[first], 1 - hi[second]), min(hi[first], 1 - lo[second]))
        constraints = [
            tuple(
                w * a + (1 - w) * b
                for a, b in zip(rows[first], rows[second], strict=True)
            )
            for w in endpoints
        ]
        return _minimum_endpoint_counts(constraints, floors, goal, allowance)
    raise ValueError(
        "Overlap requires fixed weights, two active charts, or unrestricted weights."
    )


def _separating_chart_weights(
    risks: Sequence[Fraction], lower: Sequence[Fraction], upper: Sequence[Fraction]
) -> tuple[Fraction, ...]:
    weights = list(lower)
    remaining = 1 - sum(lower, Fraction(0))
    for chart in sorted(range(len(risks)), key=risks.__getitem__, reverse=True):
        added = min(remaining, upper[chart] - lower[chart])
        weights[chart] += added
        remaining -= added
        if not remaining:
            break
    return tuple(weights)


def _minimum_separated_profile_counts(
    profiles: Sequence[Sequence[Fraction]],
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    if len(profiles) == 1:
        return _minimum_one_chart_profile(profiles[0], floors, target, allowance)
    if len(profiles) == 2:
        return _minimum_endpoint_counts(profiles, floors, target, allowance)
    support = [i for i in range(len(floors)) if any(row[i] for row in profiles)]
    if len(support) == 2:
        return _minimum_restricted_two_face_counts(
            profiles, floors, target, allowance, support
        )
    return minimum_bounded_robust_counts(
        profiles, floors, (target,) * len(profiles), allowance
    )


def _minimum_separated_chart_counts(
    rows: Sequence[Sequence[Fraction]],
    floors: Sequence[int],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    target: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    counts = tuple(floors)
    profiles: list[tuple[Fraction, ...]] = []
    while True:
        risks = [
            sum(
                (cost / count for cost, count in zip(row, counts, strict=True)),
                Fraction(0),
            )
            for row in rows
        ]
        weights = _separating_chart_weights(risks, lower, upper)
        if (
            sum(
                (weight * risk for weight, risk in zip(weights, risks, strict=True)),
                Fraction(0),
            )
            <= target
        ):
            return counts
        if not target:
            return None
        violated = tuple(
            sum(
                (weight * cost for weight, cost in zip(weights, column, strict=True)),
                Fraction(0),
            )
            for column in zip(*rows, strict=True)
        )
        profiles = [
            row
            for row in profiles
            if not all(a <= b for a, b in zip(row, violated, strict=True))
        ]
        profiles.append(violated)
        result = _minimum_separated_profile_counts(profiles, floors, target, allowance)
        if result is None:
            return None
        counts = result


def minimum_chart_box_profile_counts(
    coefficients: Sequence[Sequence[int | Fraction]],
    floors: Sequence[int],
    lower: Sequence[int | Fraction],
    upper: Sequence[int | Fraction],
    target: int | Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    """Minimize the row budget of possibly overlapping chart profiles by exact separation."""
    if not (len(coefficients) == len(lower) == len(upper)):
        raise ValueError("Provide one pair of probability bounds per evaluation chart.")
    if type(allowance) is not int or allowance < 0:
        raise ValueError("The allowance must be a nonnegative integer.")
    rows = [tuple(map(_rational, row)) for row in coefficients]
    goal = _rational(target)
    if goal < 0:
        raise ValueError("The target must be nonnegative.")
    _validate_profiles(rows, floors, (goal or Fraction(1),) * len(rows))
    lo, hi = tuple(map(_rational, lower)), tuple(map(_rational, upper))
    if any(not 0 <= a <= b <= 1 for a, b in zip(lo, hi, strict=True)) or not sum(
        lo
    ) <= 1 <= sum(hi):
        raise ValueError("The chart intervals must admit a probability vector.")
    return _minimum_separated_chart_counts(rows, floors, lo, hi, goal, allowance)
