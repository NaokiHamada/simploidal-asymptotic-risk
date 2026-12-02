"""Budget inversion for unrestricted charts with a proportional common block."""

from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache, partial
from math import ceil

from tools.risk_research.finite_marginals import minimum_marginal_allocation
from tools.risk_research.symmetric_chart_families import (
    _chart_families_with_common_layout,
    _ChartFamilyProfiles,
    _incidence_common_candidates,
    _normalized_chart_families,
    _Profile,
)
from tools.risk_research.target_risk_budget import (
    _first_true,
    _minimum_target_risk_budget,
)

_ChartScales = tuple[Fraction, Fraction]
_SharedBlockLayout = tuple[
    tuple[int, ...], tuple[Fraction, ...], _ChartFamilyProfiles, Fraction
]


class _UnrestrictedChartWorkExhausted(ArithmeticError):
    """The specialized budget search exhausted optional work."""


def unrestricted_shared_chart_layout(
    profiles: Sequence[_Profile],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
) -> _SharedBlockLayout | None:
    if any(lower) or any(cap != 1 for cap in upper):
        return None
    return _unrestricted_block_layout(profiles, lower, upper)


def _layout_with_common_only_charts(
    profiles: Sequence[_Profile],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    common: tuple[int, ...],
) -> _SharedBlockLayout | None:
    shared_rows = []
    private_rows = []
    private_lower = []
    private_upper = []
    for row, lo, hi in zip(profiles, lower, upper, strict=True):
        if tuple(face for face, _ in row) == common:
            shared_rows.append(tuple(cost for _, cost in row))
        else:
            private_rows.append(row)
            private_lower.append(lo)
            private_upper.append(hi)
    if not shared_rows:
        return None
    normalized = _normalized_chart_families(
        private_rows,
        private_lower,
        private_upper,
        common,
        optional_common=True,
        minimum_groups=1,
    )
    if normalized is None:
        return None
    common_costs, families = normalized
    maximum = Fraction(0)
    for costs in shared_rows:
        scale = sum(costs, Fraction(0))
        if any(
            cost != scale * direction
            for cost, direction in zip(costs, common_costs, strict=True)
        ):
            return None
        maximum = max(maximum, scale)
    return common, common_costs, families, maximum


def _unrestricted_block_layout(
    profiles: Sequence[_Profile], lower: Sequence[Fraction], upper: Sequence[Fraction]
) -> _SharedBlockLayout | None:
    layout = _chart_families_with_common_layout(profiles, lower, upper, None)
    if layout is not None and layout[0]:
        return (*layout, Fraction(0))
    for common in _incidence_common_candidates(
        partial(iter, profiles), common_only=True
    ):
        candidate = _layout_with_common_only_charts(profiles, lower, upper, common)
        if candidate is not None:
            return candidate
    return None


def binding_chart_positions(
    profiles: Iterable[_Profile], floors: Sequence[int], target: Fraction
) -> tuple[list[int], bool]:
    binding = []
    occupied: set[int] = set()
    disjoint = True
    for i, profile in enumerate(profiles):
        if sum(cost / floors[face] for face, cost in profile) <= target:
            continue
        binding.append(i)
        if disjoint:
            faces = [face for face, _ in profile]
            disjoint = occupied.isdisjoint(faces)
            occupied.update(faces)
    return binding, disjoint


def minimum_unrestricted_shared_chart_counts(
    layout: _SharedBlockLayout,
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
    *,
    work_limit: int,
) -> tuple[int, ...] | None:
    common, common_costs, families, common_only_scale = layout
    groups = [common, *families]
    costs = [common_costs, *(profile for profile, _ in families.values())]
    block_floors = [[floors[i] for i in group] for group in groups]
    scales = [[(a, b) for a, b, _, _ in intervals] for _, intervals in families.values()]
    subtotals = minimum_unrestricted_block_subtotals(
        costs,
        block_floors,
        scales,
        target,
        allowance,
        work_limit=work_limit,
        common_only_scale=common_only_scale,
    )
    if subtotals is None:
        return None
    shared_total, private_totals = subtotals
    counts = list(floors)
    for group, profile, minima, total in zip(groups, costs, block_floors, (shared_total, *private_totals), strict=True):
        for face, count in zip(group, minimum_marginal_allocation(profile, minima, total), strict=True):
            counts[face] = count
    return tuple(counts)


@dataclass(frozen=True)
class _RiskBlock:
    costs: tuple[Fraction, ...]
    floors: list[int]

    def score(self, total: int) -> Fraction:
        if len(self.costs) == 1:
            return self.costs[0] / total
        rows = minimum_marginal_allocation(self.costs, self.floors, total)
        return sum((cost / count for cost, count in zip(self.costs, rows, strict=True)), Fraction(0))

    def budget(self, target: Fraction, cap: int) -> int:
        if len(self.costs) == 1:
            return min(cap + 1, max(self.floors[0], ceil(self.costs[0] / target)))
        return _minimum_target_risk_budget(self.costs, self.floors, target, total_cap=cap)


def _common_risk_threshold(
    scales: Sequence[_ChartScales], private_risk: Fraction, target: Fraction
) -> Fraction | None:
    """A null threshold means that there is no upper restriction."""
    maximum = None
    for a, b in scales:
        residual = target - b * private_risk
        if not a:
            if residual < 0:
                return Fraction(0)
        else:
            threshold = residual / a
            maximum = threshold if maximum is None else min(maximum, threshold)
    return maximum


def _private_budget_inverse(
    block: _RiskBlock,
    floor: int,
    score: Callable[[int], Fraction],
    scales: Sequence[_ChartScales],
    target: Fraction,
    cap: int,
) -> Callable[[Fraction], tuple[int, Fraction]]:
    if not any(a for a, _ in scales):
        total = block.budget(target / max(b for _, b in scales), cap)
        return lambda _: (total, Fraction(total))

    def requirement(shared: Fraction) -> tuple[int, Fraction]:
        residual = min((target - a * shared) / b for a, b in scales)
        total = block.budget(residual, cap)
        if total == floor:
            return total, Fraction(floor)
        below, above = score(total - 1), score(total)
        return total, total - 1 + (below - residual) / (below - above)

    return requirement


def _first_permitted_shared_subtotal(
    shared: _RiskBlock,
    first: int,
    last: int,
    scales: Sequence[Sequence[_ChartScales]],
    private_risks: Sequence[Callable[[int], Fraction]],
    private_caps: Sequence[int],
    target: Fraction,
    common_only_scale: Fraction,
) -> int | None:
    thresholds = (
        _common_risk_threshold(profile, score(cap), target)
        for profile, score, cap in zip(scales, private_risks, private_caps, strict=True)
    )
    limit = min((limit for limit in thresholds if limit is not None), default=None)
    if common_only_scale:
        standalone = target / common_only_scale
        limit = standalone if limit is None else min(limit, standalone)
    if limit is None:
        return first
    if limit <= 0:
        return None
    subtotal = shared.budget(limit, last)
    return subtotal if subtotal <= last else None


def _minimum_convex_subtotal(
    first: int,
    last: int,
    relaxed: Callable[[int], Fraction],
    common_only_scale: Fraction,
    evaluate: Callable[[int], tuple[Fraction, tuple[int, ...]]],
) -> int:
    if first == last:
        return first
    # Common-only charts can place the lower endpoint at or above a minimizer.
    # Two preprocessing probes leave the original interior work allowance intact.
    if common_only_scale and evaluate(first)[0] <= evaluate(first + 1)[0]:
        return first
    return _first_true(first, last, lambda s: relaxed(s) <= relaxed(s + 1))


def minimum_unrestricted_block_subtotals(
    costs: Sequence[tuple[Fraction, ...]],
    floors: Sequence[list[int]],
    scales: Sequence[Sequence[_ChartScales]],
    target: Fraction,
    allowance: int,
    *,
    work_limit: int | None = None,
    common_only_scale: Fraction = Fraction(0),
) -> tuple[int, tuple[int, ...]] | None:
    """Minimize the total rows with proportional shared and private directions.

    The common block is first, followed by the disjoint private blocks.
    All directions have unit coefficient sum, and private chart scales
    are positive. The result contains the common and private subtotals.
    """
    work = work_limit
    per_probe = sum(map(len, floors)) + sum(map(len, scales))

    def charge() -> None:
        nonlocal work
        if work is not None:
            work -= per_probe
            if work < 0:
                raise _UnrestrictedChartWorkExhausted

    charge()
    blocks = [_RiskBlock(c, f) for c, f in zip(costs, floors, strict=True)]
    shared, *private = blocks
    common_floor, *private_floors = map(sum, floors)
    max_coefficient = max(
        common_only_scale, max(sum(pair) for profile in scales for pair in profile)
    )
    equal = ceil(max_coefficient / target)
    allowance = min(allowance, sum(max(0, equal - floor) for block in floors for floor in block))
    total_cap = common_floor + sum(private_floors) + allowance
    last = common_floor + allowance
    private_caps = [base + allowance for base in private_floors]
    local_scores = [lru_cache(maxsize=64)(block.score) for block in blocks]
    common_risk, *private_risks = local_scores

    first = _first_permitted_shared_subtotal(
        shared,
        common_floor,
        last,
        scales,
        private_risks,
        private_caps,
        target,
        common_only_scale,
    )
    if first is None:
        return None

    inverses = [
        _private_budget_inverse(block, base, score, profile, target, cap)
        for block, base, score, profile, cap in zip(
            private, private_floors, private_risks, scales, private_caps, strict=True
        )
    ]

    def evaluate(s: int) -> tuple[Fraction, tuple[int, ...]]:
        risk = common_risk(s)
        requirements = [inverse(risk) for inverse in inverses]
        return s + sum((relative for _, relative in requirements), Fraction(0)), tuple(n for n, _ in requirements)

    @lru_cache(maxsize=64)
    def budget(s: int) -> tuple[Fraction, tuple[int, ...]]:
        charge()
        return evaluate(s)

    def relaxed(s: int) -> Fraction:
        return budget(s)[0]

    best = _minimum_convex_subtotal(first, last, relaxed, common_only_scale, evaluate)
    lower = ceil(relaxed(best))
    if lower > total_cap:
        return None
    minimum = total_cap + 1
    witness = None
    pivot_rows = budget(best)[1]
    pivot = best + sum(pivot_rows)
    if pivot <= total_cap:
        minimum, witness = pivot, (best, pivot_rows)
    bound = minimum - 1
    if lower > bound:
        return witness

    first = _first_true(first, best, lambda s: relaxed(s) <= bound)
    last -= _first_true(0, last - best, lambda offset: relaxed(last - offset) <= bound)
    return _search_unrestricted_subtotal_drops(
        first, last, budget, shared, private_floors, private_risks, scales, target, lower, minimum, witness, charge
    )


def _search_unrestricted_subtotal_drops(
    subtotal: int,
    last: int,
    budget: Callable[[int], tuple[Fraction, tuple[int, ...]]],
    shared: _RiskBlock,
    private_floors: Sequence[int],
    private_risks: Sequence[Callable[[int], Fraction]],
    scales: Sequence[Sequence[_ChartScales]],
    target: Fraction,
    lower: int,
    minimum: int,
    witness: tuple[int, tuple[int, ...]] | None,
    charge: Callable[[], None],
) -> tuple[int, tuple[int, ...]] | None:
    while subtotal <= last:
        charge()
        _, counts = budget(subtotal)
        total = subtotal + sum(counts)
        if total < minimum:
            minimum, witness = total, (subtotal, counts)
            if total == lower:
                return witness
        next_subtotal = last + 1
        for profile, score, n, floor in zip(scales, private_risks, counts, private_floors, strict=True):
            if n == floor:
                continue
            threshold = _common_risk_threshold(profile, score(n - 1), target)
            if threshold is None or threshold <= 0:
                continue
            next_subtotal = min(next_subtotal, shared.budget(threshold, next_subtotal - 1))
        if next_subtotal <= subtotal:
            raise ArithmeticError("A private budget drop must strictly advance the common subtotal.")
        subtotal = next_subtotal
    return witness
