"""Exact row budgets for repeated disjoint families of chart profiles."""

from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache

from tools.risk_research.robust_box_weights import _box_risk
from tools.risk_research.target_risk_budget import _minimum_target_risk_budget

_Profile = tuple[tuple[int, Fraction], ...]
_WeightInterval = tuple[Fraction, Fraction, Fraction]


@dataclass(frozen=True)
class SymmetricChartFamilies:
    faces: tuple[tuple[int, ...], ...]
    costs: tuple[Fraction, ...]
    floors: tuple[int, ...]
    weights: tuple[_WeightInterval, ...]


def symmetric_chart_families(
    profiles: Iterable[_Profile],
    floors: Sequence[int],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
) -> SymmetricChartFamilies | None:
    directions: dict[tuple[int, ...], tuple[Fraction, ...]] = {}
    intervals: dict[tuple[int, ...], list[_WeightInterval]] = {}
    used: set[int] = set()
    for row, lo, hi in zip(profiles, lower, upper, strict=True):
        if not row:
            return None
        faces, costs = zip(*row, strict=True)
        scale = sum(costs, Fraction(0))
        direction = tuple(cost / scale for cost in costs)
        if faces in directions:
            if directions[faces] != direction:
                return None
        else:
            if not used.isdisjoint(faces):
                return None
            used.update(faces)
            directions[faces] = direction
            intervals[faces] = []
        intervals[faces].append((scale, lo, hi))
    if len(directions) < 3:
        return None

    groups = []
    reference = weights = None
    for faces, direction in directions.items():
        ordered = sorted(zip(direction, (floors[i] for i in faces), faces, strict=True))
        shape = tuple((cost, floor) for cost, floor, _ in ordered)
        chart_weights = tuple(sorted(intervals[faces]))
        if reference is None:
            reference, weights = shape, chart_weights
        elif (shape, chart_weights) != (reference, weights):
            return None
        groups.append(tuple(face for _, _, face in ordered))
    assert reference is not None and weights is not None
    costs, minima = zip(*reference, strict=True)
    return SymmetricChartFamilies(tuple(groups), costs, minima, weights)


def _family_box_risk(masses: Sequence[tuple[int, Fraction]], weights: Sequence[_WeightInterval]) -> Fraction:
    scores = []
    lower = []
    capacities = []
    for multiplicity, score in masses:
        for scale, lo, hi in weights:
            scores.append(scale * score)
            lower.append(multiplicity * lo)
            capacities.append(multiplicity * (hi - lo))
    return _box_risk(scores, lower, capacities, 1 - sum(lower, Fraction(0)))


def minimum_symmetric_chart_family_counts(
    families: SymmetricChartFamilies,
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
    allocate: Callable[[int, list[int], Sequence[Fraction]], Sequence[int]],
) -> list[int] | None:
    size = len(families.faces)
    base = sum(families.floors)
    local_floors = list(families.floors)

    @lru_cache(maxsize=128)
    def local_risk(extra: int) -> Fraction:
        rows = allocate(base + extra, local_floors, families.costs)
        return sum((cost / n for cost, n in zip(families.costs, rows, strict=True)), Fraction(0))

    def risk(total: int) -> Fraction:
        extra, raised = divmod(total, size)
        masses = [(size - raised, local_risk(extra))]
        if raised:
            masses.append((raised, local_risk(extra + 1)))
        return _family_box_risk(masses, families.weights)

    scale = _family_box_risk(((size, Fraction(1)),), families.weights)
    if target * (size * base + allowance) < size * scale:
        return None
    scaled_target = target / scale
    local_extra_cap = (allowance + size - 1) // size
    optimistic = sum(cost / (floor + local_extra_cap) for cost, floor in zip(families.costs, local_floors, strict=True))
    if optimistic > scaled_target:
        return None
    local_budget = _minimum_target_risk_budget(
        families.costs, local_floors, scaled_target, total_cap=base + local_extra_cap
    )
    extra = local_budget - base
    low = max(0, size * (extra - 1) + 1)
    high = min(allowance, size * extra)
    if high < low or risk(high) > target:
        return None
    while low < high:
        middle = (low + high) // 2
        if risk(middle) <= target:
            high = middle
        else:
            low = middle + 1
    extra, raised = divmod(low, size)
    base_rows = allocate(base + extra, local_floors, families.costs)
    raised_rows = allocate(base + extra + 1, local_floors, families.costs) if raised else base_rows
    counts = list(floors)
    for i, faces in enumerate(families.faces):
        rows = raised_rows if i < raised else base_rows
        for j, n in zip(faces, rows, strict=True):
            counts[j] = n
    return counts
