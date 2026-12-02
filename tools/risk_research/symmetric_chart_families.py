"""Exact row budgets for repeated families of chart profiles."""

from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache

from tools.risk_research.robust_box_weights import _box_risk
from tools.risk_research.target_risk_budget import _minimum_target_risk_budget

_Profile = tuple[tuple[int, Fraction], ...]
_WeightInterval = tuple[Fraction, Fraction, Fraction]
_GroupedChartRows = dict[tuple[int, ...], tuple[tuple[Fraction, ...], list[_WeightInterval]]]


@dataclass(frozen=True)
class SymmetricChartFamilies:
    faces: tuple[tuple[int, ...], ...]
    costs: tuple[Fraction, ...]
    floors: tuple[int, ...]
    weights: tuple[_WeightInterval, ...]
    common: tuple[int, ...]
    common_costs: tuple[Fraction, ...]


def _group_proportional_family_rows(
    profiles: Iterable[_Profile],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
) -> tuple[set[int], _GroupedChartRows] | None:
    groups: _GroupedChartRows = {}
    covered: set[int] = set()
    common: set[int] | None = None
    for row, lo, hi in zip(profiles, lower, upper, strict=True):
        if not row:
            return None
        faces, costs = zip(*row, strict=True)
        scale = sum(costs, Fraction(0))
        direction = tuple(cost / scale for cost in costs)
        if faces in groups:
            if groups[faces][0] != direction:
                return None
        else:
            overlap = covered.intersection(faces)
            if len(groups) == 1:
                common = overlap
            if common is not None and overlap != common:
                return None
            covered.update(faces)
            groups[faces] = direction, []
        groups[faces][1].append((scale, lo, hi))
    if len(groups) < 3:
        return None
    assert common is not None
    return common, groups


def symmetric_chart_families(
    profiles: Iterable[_Profile],
    floors: Sequence[int],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
) -> SymmetricChartFamilies | None:
    matched = _group_proportional_family_rows(profiles, lower, upper)
    if matched is None:
        return None
    common, chart_rows = matched
    shared_faces = tuple(sorted(common))
    groups = []
    reference = weights = shared_costs = None
    for faces, (direction, intervals) in chart_rows.items():
        private = [face for face in faces if face not in common]
        if not private:
            return None
        entries = dict(zip(faces, direction, strict=True))
        ordered = sorted((entries[face], floors[face], face) for face in private)
        shape = tuple((cost, floor) for cost, floor, _ in ordered)
        chart_weights = tuple(sorted(intervals))
        family_common = tuple(entries[face] for face in shared_faces)
        if reference is None:
            reference, weights, shared_costs = shape, chart_weights, family_common
        elif (shape, chart_weights, family_common) != (reference, weights, shared_costs):
            return None
        groups.append(tuple(face for _, _, face in ordered))
    assert reference is not None and weights is not None and shared_costs is not None
    costs, minima = zip(*reference, strict=True)
    return SymmetricChartFamilies(tuple(groups), costs, minima, weights, shared_faces, shared_costs)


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


def _minimum_shared_family_risk(
    total: int,
    size: int,
    risk: Callable[[int, int], Fraction],
) -> tuple[Fraction, int]:
    def best_in_residue(residue: int) -> tuple[Fraction, int]:
        first, last = 0, (total - residue) // size
        while first < last:
            middle = (first + last) // 2
            shared = residue + middle * size
            if risk(total, shared) <= risk(total, shared + size):
                last = middle
            else:
                first = middle + 1
        shared = residue + first * size
        return risk(total, shared), shared

    return min(best_in_residue(r) for r in range(min(size, total + 1)))


def _family_risk_inverse(costs: tuple[Fraction, ...], lower: list[int], reserved: int, allocate: Callable[[int, list[int], Sequence[Fraction]], Sequence[int]]) -> Callable[[int], Fraction]:
    @lru_cache(maxsize=128)
    def local_risk(extra: int) -> Fraction:
        rows = allocate(reserved + extra, lower, costs)
        return sum((cost / n for cost, n in zip(costs, rows, strict=True)), Fraction(0))

    return local_risk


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
    common_floors = [floors[i] for i in families.common]
    common_base = sum(common_floors)

    local_risk = _family_risk_inverse(families.costs, local_floors, base, allocate)
    common_risk = _family_risk_inverse(families.common_costs, common_floors, common_base, allocate) if families.common else lambda _: Fraction(0)

    def risk(total: int, shared: int) -> Fraction:
        extra, raised = divmod(total - shared, size)
        common = common_risk(shared)
        masses = [(size - raised, common + local_risk(extra))]
        if raised:
            masses.append((raised, common + local_risk(extra + 1)))
        return _family_box_risk(masses, families.weights)

    @lru_cache(maxsize=2)
    def best(total: int) -> tuple[Fraction, int]:
        return _minimum_shared_family_risk(total, size, risk) if families.common else (risk(total, 0), 0)

    scale = _family_box_risk(((size, Fraction(1)),), families.weights)
    if families.common:
        reserved = common_base + size * base
        averaged_private = [cost / size for cost in families.costs]
        averaged_costs = [*families.common_costs, *(averaged_private * size)]
        averaged_floors = [*common_floors, *(local_floors * size)]
        average_budget = _minimum_target_risk_budget(
            averaged_costs, averaged_floors, target / scale, total_cap=reserved + allowance
        )
        low = average_budget - reserved
        if low > allowance:
            return None
        average_counts = allocate(average_budget, averaged_floors, averaged_costs)
        shared_extra = sum(average_counts[:len(common_floors)]) - common_base
        if risk(low, shared_extra) <= target:
            return _realize_symmetric_chart_families(families, floors, low, shared_extra, allocate)
        high = min(allowance, low + size - 1)
    else:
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
    if high < low or best(high)[0] > target:
        return None
    while low < high:
        middle = (low + high) // 2
        if best(middle)[0] <= target:
            high = middle
        else:
            low = middle + 1
    _, shared = best(low)
    return _realize_symmetric_chart_families(families, floors, low, shared, allocate)


def _realize_symmetric_chart_families(
    families: SymmetricChartFamilies,
    floors: Sequence[int],
    total: int,
    shared: int,
    allocate: Callable[[int, list[int], Sequence[Fraction]], Sequence[int]],
) -> list[int]:
    local_floors = list(families.floors)
    base = sum(local_floors)
    common_floors = [floors[i] for i in families.common]
    common_base = sum(common_floors)
    extra, raised = divmod(total - shared, len(families.faces))
    base_rows = allocate(base + extra, local_floors, families.costs)
    raised_rows = allocate(base + extra + 1, local_floors, families.costs) if raised else base_rows
    counts = list(floors)
    if families.common:
        shared_rows = allocate(common_base + shared, common_floors, families.common_costs)
        for i, n in zip(families.common, shared_rows, strict=True):
            counts[i] = n
    for i, faces in enumerate(families.faces):
        rows = raised_rows if i < raised else base_rows
        for j, n in zip(faces, rows, strict=True):
            counts[j] = n
    return counts
