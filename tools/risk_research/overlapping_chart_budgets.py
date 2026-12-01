"""Exact row budgets for tractable probability boxes on overlapping charts."""

from collections import Counter
from collections.abc import Sequence
from fractions import Fraction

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


def _exchange_tied_endpoint_row(
    fixed: Sequence[Fraction],
    first: Sequence[Fraction],
    second: Sequence[Fraction],
    floors: Sequence[int],
    witness: tuple[int, ...],
    risks: tuple[Fraction, Fraction],
    target: Fraction,
) -> tuple[int, ...] | None:
    """Try transferring a row without changing its certified mixture risk."""
    last = [
        (cost / ((count - 1) * count), i)
        for i, (cost, count, floor) in enumerate(zip(fixed, witness, floors, strict=True))
        if count > floor
    ]
    cutoff = min((gain for gain, _ in last), default=Fraction(0))
    if not cutoff:
        return None
    incoming = [
        (i, first[i] / (count * (count + 1)), second[i] / (count * (count + 1)))
        for i, (cost, count) in enumerate(zip(fixed, witness, strict=True))
        if cost / (count * (count + 1)) == cutoff
    ]
    for gain, i in last:
        if gain != cutoff:
            continue
        denominator = (witness[i] - 1) * witness[i]
        before = risks[0] + first[i] / denominator
        after = risks[1] + second[i] / denominator
        for j, reduction_first, reduction_second in incoming:
            if before - reduction_first <= target and after - reduction_second <= target:
                counts = list(witness)
                counts[i] -= 1
                counts[j] += 1
                return tuple(counts)
    return None


def _try_endpoint_certificates(
    first: Sequence[Fraction],
    second: Sequence[Fraction],
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
) -> tuple[bool, tuple[int, ...] | None]:
    tested: set[tuple[Fraction, ...]] = set()
    trials: tuple[tuple[Fraction, ...], ...] = (
        tuple(first),
        tuple(second),
        tuple((a + b) / 2 for a, b in zip(first, second, strict=True)),
    )
    budget = sum(floors)
    for _ in range(8):
        previous = budget
        for fixed in trials:
            if fixed in tested:
                continue
            tested.add(fixed)
            witness = minimum_bounded_robust_counts(
                (fixed,), floors, (target,), allowance
            )
            if witness is None:
                return True, None
            risk_first = sum((cost / n for cost, n in zip(first, witness, strict=True)), Fraction(0))
            risk_second = sum((cost / n for cost, n in zip(second, witness, strict=True)), Fraction(0))
            if max(risk_first, risk_second) <= target:
                return True, witness
            exchanged = _exchange_tied_endpoint_row(
                fixed, first, second, floors, witness, (risk_first, risk_second), target
            )
            if exchanged is not None:
                return True, exchanged
            budget = max(budget, sum(witness))
        if allowance <= 512 or budget == previous:
            break
        # A newly certified integer lower bound is a better reference than a loose cap.
        trials = _endpoint_mixture_candidates(first, second, floors, budget)
    return False, None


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
    support = [i for i in range(len(floors)) if any(row[i] for row in profiles)]
    if len(support) == 2:
        first, second = support
        selected = minimum_two_face_robust_counts(
            [(row[first], row[second]) for row in profiles],
            (floors[first], floors[second]),
            target,
        )
        if sum(selected) - floors[first] - floors[second] > allowance:
            return None
        counts = list(floors)
        counts[first], counts[second] = selected
        return tuple(counts)
    if len(profiles) == 2:
        resolved, certified = _try_endpoint_certificates(
            before, after, floors, target, allowance
        )
        if resolved:
            return certified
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
        return minimum_bounded_robust_counts((costs,), floors, (goal,), allowance)
    active = [i for i, cap in enumerate(hi) if cap]
    profiles = [rows[i] for i in active]
    unrestricted = not any(lo) and all(cap in (0, 1) for cap in hi)
    if unrestricted and (
        len(active) != 2 or _shares_only_one_face(profiles, floors, goal, shared)
    ):
        return minimum_capped_shared_face_robust_counts(
            profiles,
            floors,
            (goal,) * len(active),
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
