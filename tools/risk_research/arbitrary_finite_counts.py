"""Exact finite allocation with arbitrary risk and minimum-count order."""

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction


@dataclass(frozen=True, slots=True)
class _AssignedFace:
    face: int
    count: int
    previous: "_AssignedFace | None"


_State = tuple[int, int, int]


def minimum_arbitrary_count_allocation(
    coefficients: Sequence[Fraction], minima: Sequence[int], budget: int, max_distinct_counts: int
) -> tuple[int, ...] | None:
    """Return an exact integer optimum by storing counts still eligible for reuse.

    Coefficients must be nonnegative Fractions and the minima positive integers.
    Return None if no allocation meets both the budget and the group limit.
    The state bound depends on the number of rows above the minima.
    """
    size = len(minima)
    if not size or len(coefficients) != size:
        raise ValueError("coefficients and minima must have matching nonzero lengths")
    if any(not isinstance(c, Fraction) or c < 0 for c in coefficients):
        raise ValueError("coefficients must be nonnegative Fractions")
    if any(type(p) is not int or p < 1 for p in minima):
        raise ValueError("minima must be positive integers")
    if type(budget) is not int or budget < 0 or type(max_distinct_counts) is not int or max_distinct_counts < 1:
        raise ValueError("budget must be nonnegative and max_distinct_counts must be positive")
    slack = budget - sum(minima)
    if slack < 0:
        return None
    if size == 1 or max_distinct_counts == 1:
        count, remainder = divmod(budget, size)
        return None if remainder or count < max(minima) else (count,) * size
    if not slack:
        return tuple(minima) if len(set(minima)) <= max_distinct_counts else None

    order = sorted(range(size), key=minima.__getitem__)
    states: dict[_State, tuple[Fraction, _AssignedFace | None]] = {(0, 0, 0): (Fraction(0), None)}
    for i, face in enumerate(order):
        floor = minima[face]
        last = i + 1 == size
        shift = 0 if last else min(slack + 1, minima[order[i + 1]] - floor)
        updates: dict[_State, tuple[Fraction, _AssignedFace | None]] = {}
        face_risk = [coefficients[face] / (floor + extra) for extra in range(slack + 1)]
        for (used, retired, mask), (risk, path) in states.items():
            remaining = slack - used
            choices = (remaining,) if last else range(remaining + 1)
            for extra in choices:
                with_face = mask | (1 << extra)
                active = with_face.bit_count()
                if retired + active > max_distinct_counts:
                    continue
                kept = with_face >> shift
                key = used + extra, retired + active - kept.bit_count(), kept
                candidate = risk + face_risk[extra]
                best = updates.get(key)
                if best is None or candidate < best[0]:
                    updates[key] = candidate, _AssignedFace(face, floor + extra, path)
        if not updates:
            return None
        states = updates

    _, path = min(states.values(), key=lambda entry: entry[0])
    counts = [0] * size
    while path is not None:
        counts[path.face] = path.count
        path = path.previous
    return tuple(counts)
