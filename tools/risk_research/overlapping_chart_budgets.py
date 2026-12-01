"""Exact row budgets for tractable probability boxes on overlapping charts."""

from collections.abc import Sequence
from fractions import Fraction

from tools.risk_research.robust_bounded_profiles import minimum_bounded_robust_counts
from tools.risk_research.robust_box_weights import _rational
from tools.risk_research.robust_capped_shared import (
    minimum_capped_shared_face_robust_counts,
)
from tools.risk_research.robust_dual_budget import _validate_profiles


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
    targets = (goal,) * len(rows)
    _validate_profiles(rows, floors, targets)
    lo, hi = tuple(map(_rational, lower)), tuple(map(_rational, upper))
    if any(not 0 <= a <= b <= 1 for a, b in zip(lo, hi, strict=True)) or not sum(
        lo
    ) <= 1 <= sum(hi):
        raise ValueError("The chart intervals must admit a probability vector.")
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
    if not any(lo) and all(cap in (0, 1) for cap in hi):
        return minimum_capped_shared_face_robust_counts(
            [rows[i] for i in active],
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
        return minimum_bounded_robust_counts(
            constraints, floors, (goal, goal), allowance
        )
    raise ValueError(
        "Overlap requires fixed weights, two active charts, or unrestricted weights."
    )
