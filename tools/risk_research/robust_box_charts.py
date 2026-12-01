"""Exact robust row budgets for disjoint charts with interval weight bounds."""

from collections.abc import Sequence
from fractions import Fraction
from functools import cache
from heapq import heapify, heapreplace
from itertools import accumulate, pairwise
from math import ceil, isqrt, lcm

from tools.risk_research.finite_marginals import minimum_marginal_allocation
from tools.risk_research.robust_box_continuous import continuous_box_saddle_weights
from tools.risk_research.robust_box_weights import (
    _allowance_limits,
    _box_risk,
    _minimum_fixed_cost_counts,
    _minimum_score_budget,
    _rational,
    _tighten_box_weights,
    minimum_box_weight_counts,
)
from tools.risk_research.target_risk_budget import _first_true


def _effective_chart_scale(costs: Sequence[Fraction]) -> Fraction:
    reference = max(costs)
    roots = []
    unit = 1 << 64
    for cost in costs:
        normalized = cost / reference
        numerator, denominator = (
            isqrt(normalized.numerator),
            isqrt(normalized.denominator),
        )
        if (
            numerator**2 == normalized.numerator
            and denominator**2 == normalized.denominator
        ):
            root = Fraction(numerator, denominator)
        else:
            root = Fraction(
                isqrt(normalized.numerator * unit**2 // normalized.denominator), unit
            )
        roots.append(root)
    return reference * sum(roots, Fraction(0)) ** 2


def _chart_risk(costs: Sequence[Fraction], counts: Sequence[int]) -> Fraction:
    return sum(
        (cost / count for cost, count in zip(costs, counts, strict=True)), Fraction(0)
    )


def _chart_risk_prefix(
    costs: Sequence[Fraction], floors: Sequence[int], allowance: int
) -> list[Fraction]:
    counts = list(floors)
    risk = _chart_risk(costs, floors)
    scores = [risk]
    gains = [
        (-cost / (floor * (floor + 1)), i)
        for i, (cost, floor) in enumerate(zip(costs, floors, strict=True))
    ]
    heapify(gains)
    for _ in range(allowance):
        decrease, i = gains[0]
        risk += decrease
        scores.append(risk)
        counts[i] += 1
        heapreplace(gains, (-costs[i] / (counts[i] * (counts[i] + 1)), i))
    return scores


def _fixed_chart_weights(
    lower: tuple[Fraction, ...],
    upper: tuple[Fraction, ...],
    capacities: Sequence[Fraction],
    remaining: Fraction,
) -> tuple[Fraction, ...] | None:
    if not remaining:
        return lower
    if sum(capacities) == remaining:
        return upper
    variable = [i for i, capacity in enumerate(capacities) if capacity]
    if len(variable) != 1:
        return None
    i = variable[0]
    return (*lower[:i], lower[i] + remaining, *lower[i + 1 :])


def _minimum_fixed_chart_counts(
    groups: Sequence[Sequence[Fraction]],
    floors: Sequence[Sequence[int]],
    weights: Sequence[Fraction],
    target: Fraction,
    allowance: int,
) -> tuple[tuple[int, ...], ...] | None:
    costs = [
        weight * c for weight, group in zip(weights, groups, strict=True) for c in group
    ]
    result = _minimum_fixed_cost_counts(
        costs,
        [floor for group in floors for floor in group],
        target,
        allowance,
    )
    if result is None:
        return None
    ends = list(accumulate(map(len, floors), initial=0))
    return tuple(result[i:j] for i, j in pairwise(ends))


def _minimum_independent_chart_counts(
    groups: Sequence[Sequence[Fraction]],
    floors: Sequence[Sequence[int]],
    active: Sequence[Fraction],
    target: Fraction,
    allowance: int,
) -> tuple[tuple[int, ...], ...] | None:
    result = []
    for group, minima, cap in zip(groups, floors, active, strict=True):
        counts = tuple(minima)
        if cap:
            local = _minimum_fixed_cost_counts(group, minima, target / cap, allowance)
            if local is None:
                return None
            counts = local
            allowance -= sum(counts) - sum(minima)
        result.append(counts)
    return tuple(result)


def _minimum_symmetric_chart_increments(
    costs: Sequence[Fraction],
    floors: Sequence[int],
    size: int,
    lower: Fraction,
    upper: Fraction,
    goal: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    floor_total = sum(floors)

    def score(extra: int) -> Fraction:
        counts = minimum_marginal_allocation(costs, floors, floor_total + extra)
        return sum(
            (cost / count for cost, count in zip(costs, counts, strict=True)),
            Fraction(0),
        )

    def meets(extra: int) -> bool:
        base, raised = divmod(extra, size)
        high = score(base)
        if not raised:
            return high <= goal
        low = score(base + 1)
        mass = min((size - raised) * upper, 1 - raised * lower)
        return low + mass * (high - low) <= goal

    if not meets(allowance):
        return None
    base, raised = divmod(_first_true(0, allowance, meets), size)
    return (base + 1,) * raised + (base,) * (size - raised)


def _two_chart_classes(
    groups: Sequence[Sequence[Fraction]],
    floors: Sequence[Sequence[int]],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
) -> tuple[list[int], list[int]] | None:
    classes: dict[
        tuple[Fraction, Fraction, tuple[tuple[Fraction, int], ...]], list[int]
    ] = {}
    for i, (costs, minima, lo, hi) in enumerate(
        zip(groups, floors, lower, upper, strict=True)
    ):
        key = (lo, hi, tuple(sorted(zip(costs, minima, strict=True))))
        classes.setdefault(key, []).append(i)
        if len(classes) > 2:
            return None
    if len(classes) != 2:
        return None
    first, second = classes.values()
    return (first, second) if lcm(len(first), len(second)) <= 64 else None


def _minimum_two_class_increments(
    groups: Sequence[Sequence[Fraction]],
    floors: Sequence[Sequence[int]],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    goal: Fraction,
    allowance: int,
    minimum_total: int,
    classes: tuple[list[int], list[int]],
) -> tuple[int, ...] | None:
    first, second = classes
    stride = lcm(len(first), len(second))
    capacities = [b - a for a, b in zip(lower, upper, strict=True)]
    remaining = 1 - sum(lower, Fraction(0))
    totals = [sum(group) for group in floors]

    @cache
    def score(chart: int, extra: int) -> Fraction:
        rows = minimum_marginal_allocation(
            groups[chart], floors[chart], totals[chart] + extra
        )
        return _chart_risk(groups[chart], rows)

    def split_counts(total: int, split: int) -> tuple[int, ...]:
        counts = [0] * len(groups)
        for indices, extra in ((first, split), (second, total - split)):
            each, raised = divmod(extra, len(indices))
            for position, chart in enumerate(indices):
                counts[chart] = each + (position < raised)
        return tuple(counts)

    @cache
    def best_split(total: int) -> tuple[Fraction, int]:
        def risk(split: int) -> Fraction:
            increments = split_counts(total, split)
            ordered = [Fraction(0)] * len(groups)
            for indices in classes:
                for chart in indices:
                    ordered[chart] = score(indices[0], increments[chart])
            return _box_risk(ordered, lower, capacities, remaining)

        # Fixing residues keeps the number of raised charts constant in each
        # class. Every admissible weighted sum is then discretely convex in
        # the split, and so is its maximum over the weight box.
        best = None
        for residue in range(min(stride, total + 1)):
            last = (total - residue) // stride

            def increasing(i: int, residue: int = residue) -> bool:
                return risk(residue + (i + 1) * stride) >= risk(residue + i * stride)

            index = _first_true(0, last, increasing)
            split = residue + index * stride
            value = (risk(split), split)
            if best is None or value < best:
                best = value
        assert best is not None
        return best

    first_total = last_total = minimum_total
    step = 1
    while best_split(last_total)[0] > goal:
        if last_total == allowance:
            return None
        first_total, last_total = last_total + 1, min(allowance, last_total + step)
        step *= 2
    total = _first_true(first_total, last_total, lambda k: best_split(k)[0] <= goal)
    return split_counts(total, best_split(total)[1])


def _optimistic_chart_risks(
    groups: Sequence[Sequence[Fraction]],
    floors: Sequence[Sequence[int]],
    allowance: int,
) -> list[Fraction]:
    return [
        _chart_risk(
            group, minimum_marginal_allocation(group, minima, sum(minima) + allowance)
        )
        for group, minima in zip(groups, floors, strict=True)
    ]


def minimum_box_chart_counts(
    coefficients: Sequence[Sequence[Fraction | int]],
    floors: Sequence[Sequence[int]],
    lower: Sequence[Fraction | int],
    upper: Sequence[Fraction | int],
    target: Fraction | int,
    allowance: int,
) -> tuple[tuple[int, ...], ...] | None:
    """Minimize total rows for disjoint fitting supports with interval chart weights."""
    if not floors or not (len(floors) == len(coefficients) == len(lower) == len(upper)):
        raise ValueError(
            "Provide one floor, coefficient, and bound sequence per chart."
        )
    if type(allowance) is not int or allowance < 0:
        raise ValueError("The allowance must be a nonnegative integer.")
    if any(
        not group or any(type(floor) is not int or floor < 1 for floor in group)
        for group in floors
    ):
        raise ValueError("Each chart must have positive integer floors.")
    groups = [tuple(map(_rational, values)) for values in coefficients]
    if any(
        len(values) != len(group) or any(cost < 0 for cost in values)
        for values, group in zip(groups, floors, strict=True)
    ):
        raise ValueError(
            "Each chart must have nonnegative coefficients matching its floors."
        )
    lo, hi = tuple(map(_rational, lower)), tuple(map(_rational, upper))
    if any(not 0 <= a <= b <= 1 for a, b in zip(lo, hi, strict=True)) or not sum(
        lo
    ) <= 1 <= sum(hi):
        raise ValueError("Weight bounds must admit a probability vector.")
    goal = _rational(target)
    if goal < 0:
        raise ValueError("The target must be nonnegative.")

    lo, hi = _tighten_box_weights(lo, hi)
    capacities = [b - a for a, b in zip(lo, hi, strict=True)]
    remaining = 1 - sum(lo, Fraction(0))
    floor_risks = [
        _chart_risk(group, minima) for group, minima in zip(groups, floors, strict=True)
    ]
    if _box_risk(floor_risks, lo, capacities, remaining) <= goal:
        return tuple(map(tuple, floors))
    if not goal or not allowance:
        return None
    positions = [
        [j for j, cost in enumerate(group) if cost] if cap else []
        for group, cap in zip(groups, hi, strict=True)
    ]
    if any(
        len(keep) != len(group) for keep, group in zip(positions, groups, strict=True)
    ):
        active = [i for i, keep in enumerate(positions) if keep]
        mass = min(sum(hi[i] for i in active), remaining + sum(lo[i] for i in active))
        kept = minimum_box_chart_counts(
            [tuple(groups[i][j] * mass for j in positions[i]) for i in active],
            [tuple(floors[i][j] for j in positions[i]) for i in active],
            [lo[i] / mass for i in active],
            [min(Fraction(1), hi[i] / mass) for i in active],
            goal,
            allowance,
        )
        if kept is None:
            return None
        restored = list(map(list, floors))
        for i, local in zip(active, kept, strict=True):
            for j, count in zip(positions[i], local, strict=True):
                restored[i][j] = count
        return tuple(map(tuple, restored))
    if all(len(group) == 1 for group in groups):
        point_counts = minimum_box_weight_counts(
            [group[0] for group in groups],
            [floor[0] for floor in floors],
            lo,
            hi,
            goal,
            allowance,
        )
        return (
            tuple((count,) for count in point_counts)
            if point_counts is not None
            else None
        )
    weights = _fixed_chart_weights(lo, hi, capacities, remaining)
    if weights is not None:
        return _minimum_fixed_chart_counts(groups, floors, weights, goal, allowance)
    if remaining == 1 and all(cap in (0, 1) for cap in hi):
        return _minimum_independent_chart_counts(groups, floors, hi, goal, allowance)
    # A common count at least max_j sum_i c_ji / target attains the target.
    uniform_count = ceil(max(map(sum, groups)) / goal)
    allowance = min(
        allowance,
        sum(max(0, uniform_count - floor) for group in floors for floor in group),
    )

    def realize(increments: Sequence[int]) -> tuple[tuple[int, ...], ...]:
        return tuple(
            minimum_marginal_allocation(group, minima, sum(minima) + extra)
            for group, minima, extra in zip(groups, floors, increments, strict=True)
        )

    if lo.count(lo[0]) == hi.count(hi[0]) == len(groups):
        template = sorted(zip(groups[0], floors[0], strict=True))
        if all(
            sorted(zip(costs, minima, strict=True)) == template
            for costs, minima in zip(groups, floors, strict=True)
        ):
            increments = _minimum_symmetric_chart_increments(
                groups[0], floors[0], len(groups), lo[0], hi[0], goal, allowance
            )
            if increments is None:
                return None
            return realize(increments)
    optimistic = _optimistic_chart_risks(groups, floors, allowance)
    if _box_risk(optimistic, lo, capacities, remaining) > goal:
        return None
    max_weights = [
        min(hi_i, lo_i + remaining) for lo_i, hi_i in zip(lo, hi, strict=True)
    ]
    mandatory = _minimum_independent_chart_counts(
        groups, floors, max_weights, goal, allowance
    )
    if mandatory is None:
        return None
    mandatory_risks = [
        _chart_risk(group, local)
        for group, local in zip(groups, mandatory, strict=True)
    ]
    if _box_risk(mandatory_risks, lo, capacities, remaining) <= goal:
        return mandatory
    forced = sum(map(sum, mandatory)) - sum(map(sum, floors))
    allowance -= forced
    if not allowance:
        return None
    if forced:
        optimistic = _optimistic_chart_risks(groups, mandatory, allowance)
        if _box_risk(optimistic, lo, capacities, remaining) > goal:
            return None
    original_classes = _two_chart_classes(groups, floors, lo, hi)
    floors = mandatory
    uniform = Fraction(1, len(groups))
    fill = remaining / sum(capacities)
    witness_weights = (
        (uniform,) * len(groups)
        if all(a <= uniform <= b for a, b in zip(lo, hi, strict=True))
        else tuple(a + fill * cap for a, cap in zip(lo, capacities, strict=True))
    )
    scaled_weights = continuous_box_saddle_weights(
        [_effective_chart_scale(group) for group in groups], lo, hi
    )
    minimum_total = 0
    for weights in dict.fromkeys((scaled_weights, witness_weights)):
        witness = _minimum_fixed_chart_counts(groups, floors, weights, goal, allowance)
        if witness is None:
            return None
        minimum_total = max(
            minimum_total, sum(map(sum, witness)) - sum(map(sum, floors))
        )
        witness_risks = [
            _chart_risk(group, local)
            for group, local in zip(groups, witness, strict=True)
        ]
        if _box_risk(witness_risks, lo, capacities, remaining) <= goal:
            return witness
    # Tied last marginals can change the face counts without changing later scores.
    classes = original_classes or _two_chart_classes(groups, floors, lo, hi)
    if classes is not None:
        split = _minimum_two_class_increments(
            groups, floors, lo, hi, goal, allowance, minimum_total, classes
        )
        return realize(split) if split is not None else None
    template = sorted(zip(groups[0], floors[0], strict=True))
    if lo.count(lo[0]) == hi.count(hi[0]) == len(groups) and all(
        sorted(zip(costs, minima, strict=True)) == template
        for costs, minima in zip(groups, floors, strict=True)
    ):
        increments = _minimum_symmetric_chart_increments(
            groups[0], floors[0], len(groups), lo[0], hi[0], goal, allowance
        )
        return realize(increments) if increments is not None else None
    for limit in _allowance_limits(allowance):
        scores = [
            _chart_risk_prefix(group, minima, limit)
            for group, minima in zip(groups, floors, strict=True)
        ]
        thresholds = {Fraction(0)}
        thresholds.update(
            value
            for row, capacity in zip(scores, capacities, strict=True)
            if capacity
            for value in row
        )

        def score(
            j: int, extra: int, scores: list[list[Fraction]] = scores
        ) -> Fraction:
            return scores[j][extra]

        increments = _minimum_score_budget(
            score,
            (0,) * len(floors),
            sorted(thresholds),
            lo,
            capacities,
            remaining,
            goal,
            limit,
        )
        if increments is not None:
            return realize(increments)
    return None
