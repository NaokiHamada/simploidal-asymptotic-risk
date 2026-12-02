"""Exact row budgets for repeated families of chart profiles."""

from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache

from tools.risk_research.robust_box_weights import _box_risk
from tools.risk_research.target_risk_budget import _minimum_target_risk_budget

_Profile = tuple[tuple[int, Fraction], ...]
_WeightInterval = tuple[Fraction, Fraction, Fraction, Fraction]
_ChartFamilyRow = tuple[tuple[Fraction, ...], Fraction, Fraction]
_AllocateRows = Callable[[int, list[int], Sequence[Fraction]], Sequence[int]]
_BudgetBracket = tuple[int, int, int | None]


@dataclass(frozen=True)
class SymmetricChartFamilies:
    faces: tuple[tuple[int, ...], ...]
    costs: tuple[Fraction, ...]
    floors: tuple[int, ...]
    weights: tuple[_WeightInterval, ...]
    common: tuple[int, ...]
    common_costs: tuple[Fraction, ...]


def _chart_family_rows(
    profiles: Iterable[_Profile],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
) -> tuple[tuple[int, ...], dict[tuple[int, ...], list[_ChartFamilyRow]]]:
    groups: dict[tuple[int, ...], list[_ChartFamilyRow]] = {}
    covered: set[int] = set()
    common: set[int] | None = None
    for row, lo, hi in zip(profiles, lower, upper, strict=True):
        if not row:
            return (), {}
        faces, costs = zip(*row, strict=True)
        if faces not in groups:
            intersection = covered.intersection(faces)
            if len(groups) == 1:
                common = intersection
            if common is not None and intersection != common:
                return (), {}
            covered.update(faces)
            groups[faces] = []
        groups[faces].append((costs, lo, hi))
    if len(groups) < 2:
        return (), {}
    assert common is not None
    return tuple(sorted(common)), groups


def _chart_rows_with_optional_common(
    repeat_profiles: Callable[[], Iterable[_Profile]],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
) -> tuple[tuple[int, ...], dict[tuple[int, ...], list[_ChartFamilyRow]]]:
    widths = {len(row) for row in repeat_profiles()}
    if len(widths) != 2:
        return (), {}
    max_width = max(widths)
    full_supports: dict[tuple[int, ...], None] = {}
    covered: set[int] = set()
    common: set[int] | None = None
    for row in repeat_profiles():
        if len(row) != max_width:
            continue
        support = tuple(i for i, _ in row)
        if support in full_supports:
            continue
        overlap = covered.intersection(support)
        if len(full_supports) == 1:
            common = overlap
        if common is not None and (not common or overlap != common):
            return (), {}
        full_supports[support] = None
        covered.update(support)
    if common is None:
        return (), {}

    private_to_full: dict[tuple[int, ...], tuple[int, ...]] = {}
    used: set[int] = set()
    for support in full_supports:
        private = tuple(i for i in support if i not in common)
        if not private or not used.isdisjoint(private):
            return (), {}
        private_to_full[private] = support
        used.update(private)

    groups: dict[tuple[int, ...], list[_ChartFamilyRow]] = {support: [] for support in full_supports}
    zero = Fraction(0)
    for row, lo, hi in zip(repeat_profiles(), lower, upper, strict=True):
        faces = tuple(i for i, _ in row)
        private = tuple(i for i in faces if i not in common)
        chosen = private_to_full.get(private)
        if chosen is None or faces not in (private, chosen):
            return (), {}
        costs = dict(row)
        groups[chosen].append((tuple(costs.get(i, zero) for i in chosen), lo, hi))
    return tuple(sorted(common)), groups


def _chart_family_shape(
    group: Sequence[_ChartFamilyRow],
    common_slots: Sequence[int],
    private_slots: Sequence[int],
) -> tuple[tuple[Fraction, ...], tuple[Fraction, ...], tuple[_WeightInterval, ...]] | None:
    shared_direction: tuple[Fraction, ...] = ()
    private_direction: tuple[Fraction, ...] | None = None
    weights = []
    for costs, lo, hi in group:
        common = tuple(costs[i] for i in common_slots)
        private = tuple(costs[i] for i in private_slots)
        common_scale = sum(common, Fraction(0))
        private_scale = sum(private, Fraction(0))
        if common_scale:
            common_costs = tuple(cost / common_scale for cost in common)
            if shared_direction and common_costs != shared_direction:
                return None
            shared_direction = common_costs
        private_costs = tuple(cost / private_scale for cost in private)
        if private_direction is not None and private_costs != private_direction:
            return None
        private_direction = private_costs
        weights.append((common_scale, private_scale, lo, hi))
    assert private_direction is not None
    return shared_direction, private_direction, tuple(sorted(weights))


def symmetric_chart_families(
    profiles: Iterable[_Profile],
    floors: Sequence[int],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    *,
    repeat_profiles: Callable[[], Iterable[_Profile]] | None = None,
) -> SymmetricChartFamilies | None:
    if repeat_profiles is not None:
        supports = (tuple(i for i, _ in row) for row in profiles)
        first = next(supports, None)
        if first is None or not any(support != first for support in supports):
            return None
        profiles = repeat_profiles()
    shared_faces, rows = _chart_family_rows(profiles, lower, upper)
    if not rows:
        if isinstance(profiles, Sequence):
            repeat_profiles = lambda: profiles
        if repeat_profiles is not None:
            shared_faces, rows = _chart_rows_with_optional_common(repeat_profiles, lower, upper)
    if not rows:
        return None

    groups = []
    shared = set(shared_faces)
    reference = weights = shared_costs = None
    for faces, group in rows.items():
        slots = {face: i for i, face in enumerate(faces)}
        common_slots = [slots[face] for face in shared_faces]
        private_slots = [i for i, face in enumerate(faces) if face not in shared]
        private = [faces[i] for i in private_slots]
        if not private:
            return None
        matched = _chart_family_shape(group, common_slots, private_slots)
        if matched is None:
            return None
        family_common, private_costs, chart_weights = matched
        ordered = sorted(zip(private_costs, (floors[face] for face in private), private, strict=True))
        shape = tuple((cost, floor) for cost, floor, _ in ordered)
        if reference is None:
            reference, weights, shared_costs = shape, chart_weights, family_common
        elif (shape, chart_weights, family_common) != (reference, weights, shared_costs):
            return None
        groups.append(tuple(face for _, _, face in ordered))
    assert reference is not None and weights is not None and shared_costs is not None
    if len(groups) == 2 and len({common / private for common, private, _, _ in weights}) == 1:
        return None
    costs, minima = zip(*reference, strict=True)
    return SymmetricChartFamilies(tuple(groups), costs, minima, weights, shared_faces, shared_costs)


def _family_box_risk(
    common: Fraction, masses: Sequence[tuple[int, Fraction]], weights: Sequence[_WeightInterval]
) -> Fraction:
    scores = []
    lower = []
    capacities = []
    for multiplicity, score in masses:
        for common_scale, private_scale, lo, hi in weights:
            scores.append(common_scale * common + private_scale * score)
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


def _family_risk_inverse(costs: tuple[Fraction, ...], lower: list[int], reserved: int, allocate: _AllocateRows) -> Callable[[int], Fraction]:
    @lru_cache(maxsize=128)
    def local_risk(extra: int) -> Fraction:
        rows = allocate(reserved + extra, lower, costs)
        return sum((cost / n for cost, n in zip(costs, rows, strict=True)), Fraction(0))

    return local_risk


def _minimum_averaged_family_budget(
    risk: Callable[[int, int], Fraction],
    target: Fraction,
    allowance: int,
) -> tuple[int, int] | None:
    @lru_cache(maxsize=2)
    def minimum(total: int) -> tuple[Fraction, int]:
        low, high = 0, total
        while low < high:
            middle = (low + high) // 2
            if risk(total, middle) <= risk(total, middle + 1):
                high = middle
            else:
                low = middle + 1
        return risk(total, low), low

    low, high = 0, min(1, allowance)
    while minimum(high)[0] > target:
        if high == allowance:
            return None
        low, high = high + 1, min(2 * high, allowance)
    while low < high:
        middle = (low + high) // 2
        if minimum(middle)[0] <= target:
            high = middle
        else:
            low = middle + 1
    return low, minimum(low)[1]


def _proportional_family_search_bounds(
    families: SymmetricChartFamilies,
    common_floors: list[int],
    scaled_target: Fraction,
    allowance: int,
    common_ratio: Fraction,
    allocate: _AllocateRows,
) -> _BudgetBracket | None:
    size = len(families.faces)
    base = sum(families.floors)
    if families.common:
        reserved = sum(common_floors) + size * base
        private = [cost / size for cost in families.costs]
        costs = [*(common_ratio * cost for cost in families.common_costs), *(private * size)]
        floors = [*common_floors, *(families.floors * size)]
        budget = _minimum_target_risk_budget(costs, floors, scaled_target, total_cap=reserved + allowance)
        extra = budget - reserved
        if extra > allowance:
            return None
        counts = allocate(budget, floors, costs)
        shared = sum(counts[:len(common_floors)]) - sum(common_floors)
        return extra, min(allowance, extra + size - 1), shared

    if scaled_target * (size * base + allowance) < size:
        return None
    local_cap = (allowance + size - 1) // size
    lower = sum(cost / (floor + local_cap) for cost, floor in zip(families.costs, families.floors, strict=True))
    if lower > scaled_target:
        return None
    budget = _minimum_target_risk_budget(families.costs, families.floors, scaled_target, total_cap=base + local_cap)
    extra = budget - base
    return max(0, size * (extra - 1) + 1), min(allowance, size * extra), None


def _family_search_bounds(
    families: SymmetricChartFamilies,
    common_floors: list[int],
    target: Fraction,
    allowance: int,
    risk: Callable[[int, int, bool], Fraction],
    allocate: _AllocateRows,
) -> _BudgetBracket | None:
    size = len(families.faces)
    ratios = {common / private for common, private, _, _ in families.weights}
    if len(ratios) != 1:
        averaged = _minimum_averaged_family_budget(lambda total, shared: risk(total, shared, True), target, allowance)
        if averaged is None:
            return None
        lower, shared = averaged
        return lower, min(allowance, lower + size - 1), shared

    scale = _family_box_risk(Fraction(0), ((size, Fraction(1)),), families.weights)
    return _proportional_family_search_bounds(families, common_floors, target / scale, allowance, ratios.pop(), allocate)


def minimum_symmetric_chart_family_counts(
    families: SymmetricChartFamilies,
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
    allocate: _AllocateRows,
) -> list[int] | None:
    size = len(families.faces)
    base = sum(families.floors)
    local_floors = list(families.floors)
    common_floors = [floors[i] for i in families.common]
    common_base = sum(common_floors)

    local_risk = _family_risk_inverse(families.costs, local_floors, base, allocate)
    common_risk = _family_risk_inverse(families.common_costs, common_floors, common_base, allocate) if families.common else lambda _: Fraction(0)

    def risk(total: int, shared: int, averaged: bool = False) -> Fraction:
        extra, raised = divmod(total - shared, size)
        common = common_risk(shared)
        lo = local_risk(extra)
        if not raised:
            masses = [(size, lo)]
        else:
            hi = local_risk(extra + 1)
            masses = [(size, ((size - raised) * lo + raised * hi) / size)] if averaged else [
                (size - raised, lo), (raised, hi)
            ]
        return _family_box_risk(common, masses, families.weights)

    @lru_cache(maxsize=2)
    def best(total: int) -> tuple[Fraction, int]:
        return _minimum_shared_family_risk(total, size, risk) if families.common else (risk(total, 0), 0)

    budget = _family_search_bounds(families, common_floors, target, allowance, risk, allocate)
    if budget is None:
        return None
    low, high, shared_at_low = budget
    if shared_at_low is not None and risk(low, shared_at_low) <= target:
        return _realize_symmetric_chart_families(families, floors, low, shared_at_low, allocate)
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
    allocate: _AllocateRows,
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
