"""Exact row budgets for repeated families of chart profiles."""

from collections import Counter
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache, partial
from itertools import tee
from math import lcm

from tools.risk_research.robust_box_weights import _box_risk
from tools.risk_research.target_risk_budget import _minimum_target_risk_budget

_Profile = tuple[tuple[int, Fraction], ...]
_WeightInterval = tuple[Fraction, Fraction, Fraction, Fraction]
_ChartFamilyProfiles = dict[tuple[int, ...], tuple[tuple[Fraction, ...], list[_WeightInterval]]]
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


    @property
    def mixed_scales(self) -> bool:
        return len({common / private for common, private, _, _ in self.weights}) > 1


def _candidate_common_faces(profiles: Iterable[_Profile]) -> tuple[int, ...] | None:
    first = None
    for row in profiles:
        if not row:
            return None
        faces = tuple(i for i, _ in row)
        if first is None:
            first = faces
        elif faces != first:
            others = set(faces)
            return tuple(i for i in first if i in others)
    return None


def _optional_common_faces(repeat_profiles: Callable[[], Iterable[_Profile]]) -> tuple[int, ...] | None:
    widths = {len(row) for row in repeat_profiles()}
    if len(widths) != 2:
        return None
    max_width = max(widths)
    return _candidate_common_faces(row for row in repeat_profiles() if len(row) == max_width) or None


def _profile_face_incidence_classes(
    profiles: Iterable[_Profile], work_limit: int
) -> dict[int, int] | None:
    signatures: dict[int, int] = {}
    next_class = 1
    for row in profiles:
        work_limit -= len(row)
        if work_limit < 0:
            return None
        # Faces with equal earlier incidences stay together if this
        # chart contains both. Every touched class gets a fresh label.
        replacements: dict[int, int] = {}
        for face, _ in row:
            previous = signatures.get(face, 0)
            if previous not in replacements:
                replacements[previous] = next_class
                next_class += 1
            signatures[face] = replacements[previous]
    return signatures


def _incidence_common_candidates(
    repeat_profiles: Callable[[], Iterable[_Profile]],
    *,
    work_limit: int = 65_536,
    common_only: bool = False,
) -> tuple[tuple[int, ...], ...]:
    signatures = _profile_face_incidence_classes(repeat_profiles(), work_limit)
    if not signatures:
        return ()
    centers = None
    occurrences: Counter[int] = Counter()
    paired = 0
    for row in repeat_profiles():
        classes = {signatures[face] for face, _ in row}
        if not 1 <= len(classes) <= 2:
            return ()
        occurrences.update(classes)
        if len(classes) == 2:
            paired += 1
            centers = classes if centers is None else centers & classes
            if not centers:
                return ()
    if centers is None:
        return ()
    if common_only:
        centers = {center for center in centers if occurrences[center] > paired}
    elif len(centers) == 2:
        centers = {center for center in centers if occurrences[center] == paired}
        if len(centers) != 1:
            return ()
    return tuple(
        tuple(
            sorted(
                face for face, signature in signatures.items() if signature == center
            )
        )
        for center in sorted(centers)
    )


def _incidence_common_faces(
    repeat_profiles: Callable[[], Iterable[_Profile]], *, work_limit: int = 65_536
) -> tuple[int, ...] | None:
    candidates = _incidence_common_candidates(repeat_profiles, work_limit=work_limit)
    return candidates[0] if candidates else None


def _normalized_chart_families(
    profiles: Iterable[_Profile],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    common: tuple[int, ...],
    *,
    optional_common: bool = False,
    minimum_groups: int = 2,
) -> tuple[tuple[Fraction, ...], _ChartFamilyProfiles] | None:
    groups: _ChartFamilyProfiles = {}
    covered: set[int] = set()
    common_faces = set(common)
    shared_direction: tuple[Fraction, ...] = ()
    for row, lo, hi in zip(profiles, lower, upper, strict=True):
        shared = tuple((i, cost) for i, cost in row if i in common_faces)
        if (shared or not optional_common) and tuple(i for i, _ in shared) != common:
            return None
        common_scale = sum((cost for _, cost in shared), Fraction(0))
        if common_scale:
            direction = tuple(cost / common_scale for _, cost in shared)
            if shared_direction and direction != shared_direction:
                return None
            shared_direction = direction
        private = tuple((i, cost) for i, cost in row if i not in common_faces)
        if not private:
            return None
        faces, costs = zip(*private, strict=True)
        private_scale = sum(costs, Fraction(0))
        direction = tuple(cost / private_scale for cost in costs)
        if faces in groups:
            if groups[faces][0] != direction:
                return None
        else:
            if not covered.isdisjoint(faces):
                return None
            covered.update(faces)
            groups[faces] = direction, []
        groups[faces][1].append((common_scale, private_scale, lo, hi))
    if len(groups) < minimum_groups or (common and not shared_direction):
        return None
    return shared_direction, groups


def _normalized_optional_common_layout(
    repeat_profiles: Callable[[], Iterable[_Profile]],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
) -> tuple[tuple[int, ...], tuple[Fraction, ...], _ChartFamilyProfiles] | None:
    alternative = _optional_common_faces(repeat_profiles)
    if alternative is not None:
        normalized = _normalized_chart_families(repeat_profiles(), lower, upper, alternative, optional_common=True)
        if normalized is not None:
            return alternative, *normalized

    inferred = _incidence_common_faces(repeat_profiles)
    if inferred is None or inferred == alternative:
        return None
    normalized = _normalized_chart_families(repeat_profiles(), lower, upper, inferred, optional_common=True)
    return (inferred, *normalized) if normalized is not None else None


def _chart_families_with_common_layout(
    profiles: Iterable[_Profile],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    repeat_profiles: Callable[[], Iterable[_Profile]] | None,
) -> tuple[tuple[int, ...], tuple[Fraction, ...], _ChartFamilyProfiles] | None:
    if repeat_profiles is None and isinstance(profiles, Sequence):
        repeat_profiles = partial(iter, profiles)
    if repeat_profiles is None:
        layout_rows, profiles = tee(profiles)
        common = _candidate_common_faces(layout_rows)
        del layout_rows
    else:
        common = _candidate_common_faces(profiles)
        profiles = repeat_profiles()
    if common is None:
        return None

    normalized = _normalized_chart_families(profiles, lower, upper, common)
    if normalized is not None:
        return common, *normalized
    if repeat_profiles is not None:
        return _normalized_optional_common_layout(repeat_profiles, lower, upper)
    return None


def symmetric_chart_families(
    profiles: Iterable[_Profile],
    floors: Sequence[int],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    *,
    repeat_profiles: Callable[[], Iterable[_Profile]] | None = None,
) -> SymmetricChartFamilies | None:
    layout = _chart_families_with_common_layout(profiles, lower, upper, repeat_profiles)
    if layout is None:
        return None
    common, shared_direction, families = layout
    groups = []
    reference = weights = None
    for faces, (private_costs, intervals) in families.items():
        ordered = sorted(zip(private_costs, (floors[face] for face in faces), faces, strict=True))
        shape = tuple((cost, floor) for cost, floor, _ in ordered)
        chart_weights = tuple(sorted(intervals))
        if reference is None:
            reference, weights = shape, chart_weights
        elif (shape, chart_weights) != (reference, weights):
            return None
        groups.append(tuple(face for _, _, face in ordered))
    assert reference is not None and weights is not None
    if len(groups) == 2 and len({a / b for a, b, _, _ in weights}) == 1:
        return None
    costs, minima = zip(*reference, strict=True)
    return SymmetricChartFamilies(tuple(groups), costs, minima, weights, common, shared_direction)


def _family_box_risk(
    common: Fraction, masses: Sequence[tuple[int, Fraction]], weights: Sequence[_WeightInterval]
) -> Fraction:
    return _joint_family_box_risk(common, ((masses, weights),))


def _joint_family_box_risk(
    common: Fraction,
    blocks: Sequence[tuple[Sequence[tuple[int, Fraction]], Sequence[_WeightInterval]]],
) -> Fraction:
    scores = []
    lower = []
    capacities = []
    for masses, weights in blocks:
        for multiplicity, score in masses:
            for common_scale, private_scale, lo, hi in weights:
                scores.append(common_scale * common + private_scale * score)
                lower.append(multiplicity * lo)
                capacities.append(multiplicity * (hi - lo))
    return _box_risk(scores, lower, capacities, 1 - sum(lower, Fraction(0)))


def _balanced_family_levels(
    local_risk: Callable[[int], Fraction], size: int, extra: int, averaged: bool
) -> list[tuple[int, Fraction]]:
    per_family, raised = divmod(extra, size)
    lo = local_risk(per_family)
    if not raised:
        return [(size, lo)]
    hi = local_risk(per_family + 1)
    if averaged:
        return [(size, ((size - raised) * lo + raised * hi) / size)]
    return [(size - raised, lo), (raised, hi)]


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
    if len(costs) == 1:
        return lambda extra: costs[0] / (reserved + extra)

    @lru_cache(maxsize=128)
    def local_risk(extra: int) -> Fraction:
        rows = allocate(reserved + extra, lower, costs)
        return sum((cost / n for cost, n in zip(costs, rows, strict=True)), Fraction(0))

    return local_risk


def _minimum_averaged_family_budget(
    risk: Callable[[int, int], Fraction],
    target: Fraction,
    allowance: int,
    lower_bound: int = 0,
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

    low, high = lower_bound, min(max(1, lower_bound), allowance)
    step = 1
    while minimum(high)[0] > target:
        if high == allowance:
            return None
        low, high = high + 1, min(high + step, allowance)
        step *= 2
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


def _optimistic_private_family_risk(families: SymmetricChartFamilies, allowance: int) -> Fraction:
    return sum(
        (cost / (floor + allowance) for cost, floor in zip(families.costs, families.floors, strict=True)),
        Fraction(0),
    )


def _optimistic_mixed_family_risk(
    families: SymmetricChartFamilies, common_floors: list[int], allowance: int
) -> Fraction:
    common = sum(
        (cost / (floor + allowance) for cost, floor in zip(families.common_costs, common_floors, strict=True)),
        Fraction(0),
    )
    private = _optimistic_private_family_risk(families, allowance)
    return _family_box_risk(common, ((len(families.faces), private),), families.weights)


def _family_search_bounds(
    families: SymmetricChartFamilies,
    common_floors: list[int],
    target: Fraction,
    allowance: int,
    risk: Callable[[int, int, bool], Fraction],
    allocate: _AllocateRows,
    lower_bound: int,
) -> _BudgetBracket | None:
    size = len(families.faces)
    if families.mixed_scales:
        if _optimistic_mixed_family_risk(families, common_floors, allowance) > target:
            return None
        averaged = _minimum_averaged_family_budget(
            lambda total, shared: risk(total, shared, True), target, allowance, lower_bound
        )
        if averaged is None:
            return None
        lower, shared = averaged
        return lower, min(allowance, lower + size - 1), shared

    scale = _family_box_risk(Fraction(0), ((size, Fraction(1)),), families.weights)
    common, private, _, _ = families.weights[0]
    return _proportional_family_search_bounds(families, common_floors, target / scale, allowance, common / private, allocate)


def minimum_symmetric_chart_family_counts(
    families: SymmetricChartFamilies,
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
    allocate: _AllocateRows,
    *,
    lower_bound: int = 0,
) -> list[int] | None:
    size = len(families.faces)
    base = sum(families.floors)
    local_floors = list(families.floors)
    common_floors = [floors[i] for i in families.common]
    common_base = sum(common_floors)

    local_risk = _family_risk_inverse(families.costs, local_floors, base, allocate)
    common_risk = _family_risk_inverse(families.common_costs, common_floors, common_base, allocate) if families.common else lambda _: Fraction(0)

    def risk(total: int, shared: int, averaged: bool = False) -> Fraction:
        levels = _balanced_family_levels(local_risk, size, total - shared, averaged)
        return _family_box_risk(common_risk(shared), levels, families.weights)

    @lru_cache(maxsize=2)
    def best(total: int) -> tuple[Fraction, int]:
        return _minimum_shared_family_risk(total, size, risk) if families.common else (risk(total, 0), 0)

    budget = _family_search_bounds(families, common_floors, target, allowance, risk, allocate, lower_bound)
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


def two_disjoint_chart_orbits(
    profiles: Iterable[_Profile],
    floors: Sequence[int],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
) -> tuple[SymmetricChartFamilies, SymmetricChartFamilies] | None:
    normalized = _normalized_chart_families(profiles, lower, upper, ())
    if normalized is None:
        return None
    _, rows = normalized
    if len(rows) < 3:
        return None
    types: dict[tuple[tuple[tuple[Fraction, int], ...], tuple[_WeightInterval, ...]], list[tuple[int, ...]]] = {}
    for faces, (private_costs, intervals) in rows.items():
        weights = tuple(sorted(intervals))
        ordered = sorted(zip(private_costs, (floors[face] for face in faces), faces, strict=True))
        shape = tuple((cost, floor) for cost, floor, _ in ordered)
        types.setdefault((shape, weights), []).append(tuple(face for _, _, face in ordered))
        if len(types) > 2:
            return None
    if len(types) != 2:
        return None
    blocks = []
    for (shape, weights), groups in types.items():
        costs, minima = zip(*shape, strict=True)
        blocks.append(SymmetricChartFamilies(tuple(groups), costs, minima, weights, (), ()))
    first, second = blocks
    return first, second


class _TwoOrbitResidueWorkLimit(ArithmeticError):
    """The optional residue search would read too many risk values."""


def _check_two_orbit_residue_work(low: int, high: int, stride: int) -> None:
    residue_count = min(stride, high + 1)
    risks_per_residue = 1 + 2 * (high // stride).bit_length()
    split_searches = 2 + (high - low).bit_length()
    if residue_count * risks_per_residue * split_searches > 65_536:
        raise _TwoOrbitResidueWorkLimit


def minimum_two_orbit_chart_counts(
    orbits: tuple[SymmetricChartFamilies, SymmetricChartFamilies],
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
    allocate: _AllocateRows,
    *,
    lower_bound: int = 0,
) -> list[int] | None:
    optimism = [
        (((len(orbit.faces), _optimistic_private_family_risk(orbit, allowance)),), orbit.weights)
        for orbit in orbits
    ]
    if _joint_family_box_risk(Fraction(0), optimism) > target:
        return None

    first, second = orbits
    first_size, second_size = len(first.faces), len(second.faces)
    first_risk = _family_risk_inverse(first.costs, list(first.floors), sum(first.floors), allocate)
    second_risk = _family_risk_inverse(second.costs, list(second.floors), sum(second.floors), allocate)

    def risk(total: int, first_extra: int, averaged: bool = False) -> Fraction:
        first_levels = _balanced_family_levels(first_risk, first_size, first_extra, averaged)
        second_levels = _balanced_family_levels(second_risk, second_size, total - first_extra, averaged)
        return _joint_family_box_risk(Fraction(0), ((first_levels, first.weights), (second_levels, second.weights)))

    def realize(total: int, first_extra: int) -> list[int]:
        counts = _realize_symmetric_chart_families(first, floors, first_extra, 0, allocate)
        return _realize_symmetric_chart_families(second, counts, total - first_extra, 0, allocate)

    averaged = _minimum_averaged_family_budget(
        lambda total, shared: risk(total, shared, True), target, allowance, lower_bound
    )
    if averaged is None:
        return None
    low, first_extra = averaged
    if risk(low, first_extra) <= target:
        return realize(low, first_extra)
    high = min(allowance, low + first_size + second_size - 2)
    stride = lcm(first_size, second_size)
    _check_two_orbit_residue_work(low, high, stride)

    @lru_cache(maxsize=2)
    def optimum(total: int) -> tuple[Fraction, int]:
        return _minimum_shared_family_risk(total, stride, risk)

    if optimum(high)[0] > target:
        return None
    while low < high:
        middle = (low + high) // 2
        if optimum(middle)[0] <= target:
            high = middle
        else:
            low = middle + 1
    return realize(low, optimum(low)[1])
