"""Exact robust row budgets for disjoint charts with interval weight bounds."""

from bisect import bisect_left, bisect_right
from collections.abc import Callable, Iterable, Iterator, Sequence
from fractions import Fraction
from functools import cache, lru_cache
from heapq import heapify, heapreplace, merge, nlargest, nsmallest
from itertools import accumulate, chain, combinations, groupby, pairwise, product
from math import ceil, comb, isqrt, lcm

from tools.risk_research.chart_floor_relaxation import floor_chart_weight_trials
from tools.risk_research.finite_marginals import minimum_marginal_allocation
from tools.risk_research.robust_bounded_cover import _minimum_rounding_hit, maximal_infeasible_rounding_cut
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

_CHART_SCORE_TABLE_LIMIT = 50_000
_CHART_TRIAL_THRESHOLD_WORK_LIMIT = 4_096


def _effective_chart_scale(costs: Sequence[Fraction], precision: int) -> Fraction:
    reference = max(costs)
    roots = []
    unit = 1 << precision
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


def _maximizing_chart_weights(
    scores: Sequence[Fraction],
    lower: Sequence[Fraction],
    capacities: Sequence[Fraction],
    remaining: Fraction,
) -> tuple[Fraction, ...]:
    weights = list(lower)
    for i in sorted(range(len(scores)), key=scores.__getitem__, reverse=True):
        if not remaining:
            break
        added = min(remaining, capacities[i])
        weights[i] += added
        remaining -= added
    return tuple(weights)


def _floor_sensitive_chart_weights(
    groups: Sequence[Sequence[Fraction]],
    floors: Sequence[Sequence[int]],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    goal: Fraction,
    allowance: int,
) -> tuple[Fraction, ...] | None:
    scales = []
    for costs, minima in zip(groups, floors, strict=True):
        counts = _minimum_fixed_cost_counts(costs, minima, goal, allowance)
        if counts is None:
            return None
        next_rate = max(
            cost / count**2 for cost, count in zip(costs, counts, strict=True)
        )
        scales.append(1 / next_rate)
    return continuous_box_saddle_weights(scales, lower, upper)


def _chart_risk(costs: Sequence[Fraction], counts: Sequence[int]) -> Fraction:
    return sum(
        (cost / count for cost, count in zip(costs, counts, strict=True)), Fraction(0)
    )


def _chart_risk_stream(
    costs: Sequence[Fraction], floors: Sequence[int], allowance: int
) -> Iterator[Fraction]:
    counts = list(floors)
    risk = _chart_risk(costs, floors)
    yield risk
    gains = [
        (-cost / (floor * (floor + 1)), i)
        for i, (cost, floor) in enumerate(zip(costs, floors, strict=True))
    ]
    heapify(gains)
    for _ in range(allowance):
        decrease, i = gains[0]
        risk += decrease
        yield risk
        counts[i] += 1
        heapreplace(gains, (-costs[i] / (counts[i] * (counts[i] + 1)), i))


def _chart_risk_prefix(
    costs: Sequence[Fraction], floors: Sequence[int], allowance: int
) -> list[Fraction]:
    return list(_chart_risk_stream(costs, floors, allowance))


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


def _capacity_extra_cutoff(
    capacities: Sequence[Fraction], remaining: Fraction, extra: int
) -> int:
    slack = sum(capacities, Fraction(0)) - remaining
    for size, capacity in enumerate(sorted(capacities, reverse=True), start=1):
        slack -= capacity
        if slack < 0:
            return extra // size
    raise AssertionError("Positive residual mass is required for a chart threshold.")


def _optimistic_threshold_range(
    smallest: Sequence[Fraction],
    lower: Sequence[Fraction],
    capacities: Sequence[Fraction],
    remaining: Fraction,
    target: Fraction,
) -> tuple[Fraction, Fraction] | None:
    """Bound useful thresholds from the largest optimistic minimizer onward."""
    risk = sum(
        (a * score for a, score in zip(lower, smallest, strict=True) if a),
        Fraction(0),
    )
    breakpoints = sorted(
        (score, cap) for score, cap in zip(smallest, capacities, strict=True) if cap
    )
    unfilled = remaining
    for index in range(len(breakpoints) - 1, -1, -1):
        value, capacity = breakpoints[index]
        added = min(unfilled, capacity)
        risk += added * value
        unfilled -= added
        if not unfilled:
            break
    else:
        raise AssertionError("Residual capacities must cover their remaining mass.")
    if risk > target:
        return None

    first = current = value
    higher = index + 1
    while higher < len(breakpoints) and breakpoints[higher][0] == current:
        higher += 1
    rate = remaining - sum((cap for _, cap in breakpoints[higher:]), Fraction(0))
    for value, capacity in breakpoints[higher:]:
        following = risk + rate * (value - current)
        if following > target:
            return first, current + (target - risk) / rate
        current, risk = value, following
        rate += capacity
    return first, current + (target - risk) / remaining


def _minimum_chart_threshold_by_prefixes(
    score: Callable[[int, int], Fraction],
    widths: Sequence[int],
    lower: Sequence[Fraction],
    capacities: Sequence[Fraction],
    remaining: Fraction,
    threshold: Fraction,
    target: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    @lru_cache(maxsize=512)
    def cost(chart: int, extra: int) -> Fraction:
        risk = score(chart, extra)
        return lower[chart] * risk + capacities[chart] * max(
            Fraction(0), risk - threshold
        )

    def risk(counts: Sequence[int]) -> Fraction:
        return remaining * threshold + sum(
            (cost(i, count) for i, count in enumerate(counts)), Fraction(0)
        )

    def gain(chart: int, extra: int) -> Fraction:
        return cost(chart, extra) - cost(chart, extra + 1)

    def prefix(chart: int, lo: int, hi: int, pivot: Fraction, tied: bool) -> int:
        def outside(extra: int) -> bool:
            value = gain(chart, extra)
            return value < pivot if tied else value <= pivot

        return _first_true(lo, hi, outside)

    size = len(widths)
    left, right = [0] * size, [min(allowance, width) for width in widths]
    if risk(left) <= target:
        return tuple(left)
    best = None
    while True:
        i = max(range(size), key=lambda j: right[j] - left[j])
        if left[i] == right[i]:
            return best
        pivot = gain(i, (left[i] + right[i]) // 2)

        higher = [prefix(j, left[j], right[j], pivot, False) for j in range(size)]
        higher_risk = risk(higher)
        if higher_risk <= target:
            if sum(higher) <= allowance:
                best = tuple(higher)
            right = higher
            continue
        tied_counts = [prefix(j, left[j], right[j], pivot, True) for j in range(size)]
        if risk(tied_counts) > target:
            if sum(tied_counts) >= allowance:
                return best
            left = tied_counts
            continue
        needed = ceil((higher_risk - target) / pivot)
        if sum(higher) + needed > allowance:
            return best
        for j, count in enumerate(tied_counts):
            added = min(needed, count - higher[j])
            higher[j] += added
            needed -= added
        return tuple(higher)


def _search_chart_thresholds(
    score: Callable[[int, int], Fraction],
    widths: Sequence[int],
    thresholds: Iterable[Fraction],
    lower: Sequence[Fraction],
    capacities: Sequence[Fraction],
    remaining: Fraction,
    target: Fraction,
    allowance: int,
    *,
    minimum_total: int = 0,
) -> tuple[int, ...] | None:
    smallest = [score(i, width) for i, width in enumerate(widths)]
    bounds = _optimistic_threshold_range(smallest, lower, capacities, remaining, target)
    if bounds is None:
        return None
    first, last = bounds

    def attainable_thresholds() -> Iterator[Fraction]:
        for threshold in thresholds:
            if threshold < first:
                continue
            if threshold > last:
                break
            yield threshold

    admissible = attainable_thresholds()
    if allowance < 128 and not minimum_total:
        return _minimum_score_budget(
            score,
            (0,) * len(widths),
            admissible,
            lower,
            capacities,
            remaining,
            target,
            allowance,
        )
    best = None
    for threshold in admissible:
        counts = _minimum_chart_threshold_by_prefixes(
            score, widths, lower, capacities, remaining, threshold, target, allowance
        )
        if counts is not None:
            best = counts
            allowance = sum(counts) - 1
            if allowance < minimum_total:
                return best
    return best


def _chart_threshold_range(
    score: Callable[[int, int], Fraction],
    chart: int,
    width: int,
    first: Fraction,
    last: Fraction,
) -> tuple[int, int]:
    start = _first_true(0, width + 1, lambda k: score(chart, k) <= last)
    stop = _first_true(start, width + 1, lambda k: score(chart, k) < first)
    return start, stop


def _chart_threshold_probe_work(
    groups: Sequence[Sequence[Fraction]],
    floors: Sequence[Sequence[int]],
    first: Sequence[int],
    last: Sequence[int],
    lower: Sequence[Fraction],
    capacities: Sequence[Fraction],
    remaining: Fraction,
    target: Fraction,
    residual: int,
) -> int:
    widths = [min(b - a, residual) for a, b in zip(first, last, strict=True)]
    raw = len(groups) * sum(
        width + 1 for width, cap in zip(widths, capacities, strict=True) if cap
    )
    if raw <= _CHART_TRIAL_THRESHOLD_WORK_LIMIT:
        return raw

    totals = [sum(plan) + extra for plan, extra in zip(floors, first, strict=True)]

    def allocation(chart: int, extra: int) -> tuple[int, ...]:
        return minimum_marginal_allocation(
            groups[chart], floors[chart], totals[chart] + extra
        )

    @lru_cache(maxsize=128)
    def score(chart: int, extra: int) -> Fraction:
        return _chart_risk(groups[chart], allocation(chart, extra))

    smallest = [score(j, width) for j, width in enumerate(widths)]
    bounds = _optimistic_threshold_range(smallest, lower, capacities, remaining, target)
    if bounds is None:
        return 0
    cutoff = _capacity_extra_cutoff(capacities, remaining, residual)
    first_threshold = min(score(j, min(width, cutoff)) for j, (width, cap) in enumerate(zip(widths, capacities, strict=True)) if cap)
    bounds = max(bounds[0], first_threshold), bounds[1]
    streams: dict[tuple[tuple[tuple[Fraction, int], ...], int, int], int] = {}
    for j, (costs, local_floors, extra, cap, width) in enumerate(
        zip(groups, floors, first, capacities, widths, strict=True)
    ):
        if cap:
            key = tuple(sorted(zip(costs, local_floors, strict=True))), extra, width
            streams.setdefault(key, j)
    selected = [(width, j) for (_, _, width), j in streams.items()]
    return _distinct_chart_threshold_work(groups, selected, bounds, score, allocation)


def _distinct_chart_threshold_work(
    groups: Sequence[Sequence[Fraction]],
    streams: Sequence[tuple[int, int]],
    bounds: tuple[Fraction, Fraction],
    score: Callable[[int, int], Fraction],
    allocation: Callable[[int, int], Sequence[int]],
) -> int:
    max_thresholds = _CHART_TRIAL_THRESHOLD_WORK_LIMIT // len(groups)
    thresholds: set[Fraction] = set()
    for width, j in streams:
        start, stop = _chart_threshold_range(score, j, width, *bounds)
        if start >= stop:
            continue
        costs = groups[j]
        if not any(costs):
            stop = start + 1
        elif stop - start > max_thresholds:
            # A positive coefficient gives strictly decreasing scores at
            # every subtotal, so this stream already exceeds the cutoff.
            return len(groups) * (max_thresholds + 1)
        plan = allocation(j, start)
        for value in _chart_risk_stream(costs, plan, stop - start - 1):
            thresholds.add(value)
            if len(thresholds) > max_thresholds:
                return len(groups) * len(thresholds)
    return len(groups) * len(thresholds)


def _minimum_streamed_chart_thresholds(
    groups: Sequence[Sequence[Fraction]],
    floors: Sequence[Sequence[int]],
    widths: Sequence[int],
    lower: Sequence[Fraction],
    capacities: Sequence[Fraction],
    remaining: Fraction,
    target: Fraction,
    allowance: int,
    *,
    minimum_total: int = 0,
) -> tuple[int, ...] | None:
    totals = [sum(plan) for plan in floors]

    @lru_cache(maxsize=128)
    def local_score(chart: int, extra: int) -> Fraction:
        plan = minimum_marginal_allocation(
            groups[chart], floors[chart], totals[chart] + extra
        )
        return _chart_risk(groups[chart], plan)

    def score(chart: int, extra: int) -> Fraction:
        return local_score(chart, min(extra, widths[chart]))

    smallest = [local_score(j, n) for j, n in enumerate(widths)]
    bounds = _optimistic_threshold_range(smallest, lower, capacities, remaining, target)
    if bounds is None:
        return None
    first_threshold, last_threshold = bounds
    cutoff = _capacity_extra_cutoff(capacities, remaining, allowance)
    floor = min(score(j, cutoff) for j, cap in enumerate(capacities) if cap)
    first_threshold = max(first_threshold, floor)

    def chart_thresholds(chart: int) -> Iterator[Fraction]:
        first_count, stop = _chart_threshold_range(
            local_score, chart, widths[chart], first_threshold, last_threshold
        )
        return (local_score(chart, k) for k in range(stop - 1, first_count - 1, -1))

    merged = merge(*(chart_thresholds(j) for j, cap in enumerate(capacities) if cap))
    thresholds = (value for value, _ in groupby(merged))
    return _search_chart_thresholds(
        score,
        widths,
        thresholds,
        lower,
        capacities,
        remaining,
        target,
        allowance,
        minimum_total=minimum_total,
    )


def _minimum_at_chart_thresholds(
    groups: Sequence[Sequence[Fraction]],
    floors: Sequence[Sequence[int]],
    widths: Sequence[int],
    lower: Sequence[Fraction],
    capacities: Sequence[Fraction],
    remaining: Fraction,
    target: Fraction,
    allowance: int,
    *,
    minimum_total: int = 0,
) -> tuple[int, ...] | None:
    if minimum_total > allowance:
        return None
    widths = [min(width, allowance) for width in widths]
    if sum(widths) + len(widths) > _CHART_SCORE_TABLE_LIMIT:
        return _minimum_streamed_chart_thresholds(
            groups,
            floors,
            widths,
            lower,
            capacities,
            remaining,
            target,
            allowance,
            minimum_total=minimum_total,
        )
    rows = [
        _chart_risk_prefix(group, minima, width)
        for group, minima, width in zip(groups, floors, widths, strict=True)
    ]
    cutoff = _capacity_extra_cutoff(capacities, remaining, allowance)
    floor = min(row[min(cutoff, len(row) - 1)] for row, cap in zip(rows, capacities, strict=True) if cap)
    thresholds = {
        value for row, cap in zip(rows, capacities, strict=True) if cap for value in row if value >= floor
    }

    def score(j: int, extra: int) -> Fraction:
        # A frozen tail adds no risk improvement once the last admissible count is reached.
        return rows[j][min(extra, len(rows[j]) - 1)]

    return _search_chart_thresholds(
        score,
        widths,
        sorted(thresholds),
        lower,
        capacities,
        remaining,
        target,
        allowance,
        minimum_total=minimum_total,
    )


def _chart_marginal_interval(
    costs: Sequence[Fraction],
    floors: Sequence[int],
    weight: Fraction,
    reference: Sequence[int],
    allowance: int,
    price: Fraction,
    slack: Fraction,
) -> tuple[int, int]:
    base = sum(floors)
    center = sum(reference) - base
    attained = _chart_risk(costs, reference)

    def allowed(extra: int) -> bool:
        design = minimum_marginal_allocation(costs, floors, base + extra)
        residual = weight * (_chart_risk(costs, design) - attained) + price * (
            extra - center
        )
        return residual <= slack

    first = _first_true(0, center, allowed)
    last = (
        allowance
        if allowed(allowance)
        else _first_true(center, allowance, lambda n: not allowed(n)) - 1
    )
    return first, last


def _chart_tilt_masses(
    weights: Sequence[Fraction], lower: Sequence[Fraction], upper: Sequence[Fraction]
) -> list[Fraction]:
    donors = nsmallest(
        2,
        (
            (1 - floor / weight, i)
            for i, (weight, floor) in enumerate(zip(weights, lower, strict=True))
            if weight
        ),
    )
    masses = []
    for chart, (weight, cap) in enumerate(zip(weights, upper, strict=True)):
        if weight == 1:
            masses.append(Fraction(1))
            continue
        other_limit = next((limit for limit, i in donors if i != chart), Fraction(1))
        masses.append(min((cap - weight) / (1 - weight), other_limit))
    return masses


def _chart_marginal_windows(
    groups: Sequence[Sequence[Fraction]],
    floors: Sequence[Sequence[int]],
    weights: Sequence[Fraction],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    witness: Sequence[Sequence[int]],
    target: Fraction,
    allowance: int,
) -> tuple[list[int], list[int]] | None:
    # Reoptimize the fixed profile at its certified minimum total. Its next
    # weighted marginal is a common supporting row price for all charts.
    weighted = [
        w * cost for w, group in zip(weights, groups, strict=True) for cost in group
    ]
    minima = [n for group in floors for n in group]
    total = sum(map(sum, witness))
    rows = minimum_marginal_allocation(weighted, minima, total)
    price = max(cost / (n * (n + 1)) for cost, n in zip(weighted, rows, strict=True))
    score = _chart_risk(weighted, rows)
    slack = target - score + price * (allowance - total + sum(minima))
    if slack < 0:
        return None

    ends = list(accumulate(map(len, floors), initial=0))
    intervals = [
        _chart_marginal_interval(
            group, local, weight, rows[a:b], allowance, price, slack
        )
        for group, local, weight, (a, b) in zip(
            groups, floors, weights, pairwise(ends), strict=True
        )
    ]
    first, last = map(list, zip(*intervals, strict=True))
    # Tilting toward a chart gives a separate upper bound on its score.
    # For interior weights this can force nearly all of the local rows.
    for i, tilt in enumerate(_chart_tilt_masses(weights, lower, upper)):
        if not tilt:
            continue
        cap = target + slack * (1 / tilt - 1)
        local = _minimum_fixed_cost_counts(groups[i], floors[i], cap, last[i])
        if local is None:
            return None
        first[i] = max(first[i], sum(local) - sum(floors[i]))
    return first, last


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


def _restrict_chart_box_by_risk_ranges(
    least_scores: Sequence[Fraction],
    greatest_scores: Sequence[Fraction],
    lower: tuple[Fraction, ...],
    upper: tuple[Fraction, ...],
) -> tuple[tuple[Fraction, ...], tuple[Fraction, ...]]:
    capacities = [b - a for a, b in zip(lower, upper, strict=True)]
    remaining = 1 - sum(lower, Fraction(0))

    def score_mass(
        scores: Sequence[Fraction],
    ) -> tuple[tuple[Fraction, ...], list[Fraction]]:
        values, masses = zip(*sorted(zip(scores, capacities, strict=True)), strict=True)
        return values, list(accumulate(masses, initial=Fraction(0)))

    least_values, least_mass = score_mass(least_scores)
    greatest_values, greatest_mass = score_mass(greatest_scores)
    lo, hi = list(lower), list(upper)
    for i, (a, b) in enumerate(zip(least_scores, greatest_scores, strict=True)):
        # Charts guaranteed strictly better than this one absorb all the residual mass.
        better = least_mass[-1] - least_mass[bisect_right(least_values, b)]
        if better >= remaining:
            hi[i] = lo[i]
            continue
        # There is enough residual mass even if every possible predecessor fills first.
        possible = greatest_mass[-1] - greatest_mass[bisect_left(greatest_values, a)]
        if possible <= remaining:
            lo[i] = hi[i]
    return _tighten_box_weights(tuple(lo), tuple(hi))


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
    precision = max(64, allowance.bit_length() + 16)
    scaled_weights = continuous_box_saddle_weights(
        [_effective_chart_scale(group, precision) for group in groups], lo, hi
    )
    minimum_total = 0
    reference: (
        tuple[Sequence[Fraction], tuple[tuple[int, ...], ...], list[Fraction], Fraction]
        | None
    ) = None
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
        robust_risk = _box_risk(witness_risks, lo, capacities, remaining)
        if robust_risk <= goal:
            return witness
        if reference is None:
            reference = weights, witness, witness_risks, robust_risk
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
    if allowance > 512:
        assert reference is not None
        selected_weights, witness, risks, robust_risk = reference
        worst_weights = _maximizing_chart_weights(risks, lo, capacities, remaining)
        floor_weights = _floor_sensitive_chart_weights(
            groups, floors, lo, hi, goal, allowance
        )
        for trial in dict.fromkeys((worst_weights, floor_weights)):
            if trial is None or trial in (scaled_weights, witness_weights):
                continue
            focused = _minimum_fixed_chart_counts(
                groups, floors, trial, goal, allowance
            )
            if focused is None:
                return None
            focused_risks = [
                _chart_risk(group, local)
                for group, local in zip(groups, focused, strict=True)
            ]
            focused_risk = _box_risk(focused_risks, lo, capacities, remaining)
            if focused_risk <= goal:
                return focused
            minimum_total = max(
                minimum_total, sum(map(sum, focused)) - sum(map(sum, floors))
            )
            if focused_risk < robust_risk:
                selected_weights, witness, risks, robust_risk = (
                    trial,
                    focused,
                    focused_risks,
                    focused_risk,
                )
        # Scaling the individual chart targets by one common factor scales
        # their worst weighted sum by the same factor.
        incumbent = _minimum_independent_chart_counts(
            groups, floors, [robust_risk / risk for risk in risks], goal, allowance
        )
        if incumbent is not None:
            allowance = sum(map(sum, incumbent)) - sum(map(sum, floors)) - 1
        if allowance < minimum_total:
            return incumbent
        reference_floors = sum(map(sum, floors))
        trials = floor_chart_weight_trials(
            groups,
            floors,
            lo,
            hi,
            selected_weights,
            goal,
            reference_floors + minimum_total,
            reference_floors + allowance,
        )
        may_resume = True
        bounds = previous_bounds = None
        for pass_index in range(2):
            if pass_index:
                if not may_resume:
                    break
                bounds = _chart_marginal_windows(
                    groups, floors, selected_weights, lo, hi, witness, goal, allowance
                )
                if bounds is None:
                    return incumbent
                first, last = bounds
                residual = allowance - sum(first)
                if (
                    residual < 0
                    or _chart_threshold_probe_work(
                        groups,
                        floors,
                        first,
                        last,
                        lo,
                        capacities,
                        remaining,
                        goal,
                        residual,
                    )
                    <= _CHART_TRIAL_THRESHOLD_WORK_LIMIT
                ):
                    break
            next_weight_trial = next(trials, None)
            if next_weight_trial is None:
                break
            relaxed, may_resume = next_weight_trial
            estimate = _minimum_fixed_chart_counts(
                groups, floors, relaxed, goal, allowance
            )
            if estimate is None:
                return incumbent
            minimum_total = max(
                minimum_total, sum(map(sum, estimate)) - reference_floors
            )
            scores = [
                _chart_risk(group, row)
                for group, row in zip(groups, estimate, strict=True)
            ]
            estimate_risk = _box_risk(scores, lo, capacities, remaining)
            if estimate_risk <= goal:
                return estimate
            if estimate_risk < robust_risk:
                previous_bounds = bounds
                bounds = None
                selected_weights, witness, risks, robust_risk = (
                    relaxed,
                    estimate,
                    scores,
                    estimate_risk,
                )
                improved = _minimum_independent_chart_counts(
                    groups,
                    floors,
                    [estimate_risk / score for score in scores],
                    goal,
                    allowance,
                )
                if improved is not None:
                    incumbent = improved
                    allowance = sum(map(sum, incumbent)) - reference_floors - 1
        if allowance < minimum_total:
            return incumbent
        # The incumbent makes the optimistic score ranges sharper. A chart
        # now forced to weight zero need not take part in any improvement.
        limited_risks = _optimistic_chart_risks(groups, floors, allowance)
        reduced_lo, reduced_hi = _restrict_chart_box_by_risk_ranges(
            limited_risks, mandatory_risks, lo, hi
        )
        active = [i for i, cap in enumerate(reduced_hi) if cap]
        if len(active) < len(groups):
            reduced = minimum_box_chart_counts(
                [groups[i] for i in active],
                [floors[i] for i in active],
                [reduced_lo[i] for i in active],
                [reduced_hi[i] for i in active],
                goal,
                allowance,
            )
            if reduced is None:
                return incumbent
            restored_counts = list(map(tuple, floors))
            for i, rows in zip(active, reduced, strict=True):
                restored_counts[i] = rows
            return tuple(restored_counts)
        if bounds is None:
            bounds = _chart_marginal_windows(
                groups, floors, selected_weights, lo, hi, witness, goal, allowance
            )
        if bounds is None:
            return incumbent
        first, last = bounds
        if previous_bounds is not None:
            original_first, original_last = previous_bounds
            first = [max(a, b) for a, b in zip(first, original_first, strict=True)]
            last = [min(a, b) for a, b in zip(last, original_last, strict=True)]
        if sum(first) > allowance or any(a > b for a, b in zip(first, last, strict=True)):
            return incumbent
        raised = realize(first)
        extra = _minimum_at_chart_thresholds(
            groups,
            raised,
            [b - a for a, b in zip(first, last, strict=True)],
            lo,
            capacities,
            remaining,
            goal,
            allowance - sum(first),
            minimum_total=max(0, minimum_total - sum(first)),
        )
        return (
            incumbent
            if extra is None
            else realize([a + b for a, b in zip(first, extra, strict=True)])
        )
    for limit in _allowance_limits(allowance):
        if limit < minimum_total:
            continue
        increments = _minimum_at_chart_thresholds(
            groups,
            floors,
            [limit] * len(groups),
            lo,
            capacities,
            remaining,
            goal,
            limit,
            minimum_total=minimum_total,
        )
        if increments is not None:
            return realize(increments)
    return None



def minimum_box_rounding_increases(
    baseline_scores: Sequence[Fraction | int],
    gains: Sequence[Sequence[Fraction | int]],
    lower: Sequence[Fraction | int],
    upper: Sequence[Fraction | int],
    target: Fraction | int,
    allowance: int,
    *,
    work_limit: int = 65_536,
    prefix_work_limit: int = 4_096,
) -> tuple[int, ...] | None:
    """Find a least set of one-row increases within a chart probability box.

    Each row of gains gives one chart's exact decreases from increasing
    each block separately. Return None if no set meets the target under
    the row allowance. Exhausting the search work limit raises ArithmeticError.
    The optional weighted prefix has a separate work limit. Set it to zero
    to disable that certificate.
    """
    if not baseline_scores or not (len(baseline_scores) == len(gains) == len(lower) == len(upper)):
        raise ValueError("supply one baseline, gain row, and probability interval per chart")
    if any(type(limit) is not int or limit < 0 for limit in (allowance, work_limit, prefix_work_limit)):
        raise ValueError("the row and work allowances must be nonnegative integers")
    def charge(units: int) -> None:
        nonlocal work_limit
        work_limit -= units
        if work_limit < 0:
            raise ArithmeticError("the exact chart-box rounding search exceeds its work limit")

    charge(len(gains))
    size = len(gains[0])
    charge(2 * len(gains) * size)
    if any(len(row) != size for row in gains):
        raise ValueError("every chart needs one gain per block")
    scores = tuple(map(_rational, baseline_scores))
    reductions = tuple(tuple(map(_rational, row)) for row in gains)
    minimum, maximum = tuple(map(_rational, lower)), tuple(map(_rational, upper))
    goal = _rational(target)
    if goal < 0 or any(gain < 0 for row in reductions for gain in row):
        raise ValueError("chart risks and gains must remain nonnegative")
    if any(not 0 <= lo <= hi <= 1 for lo, hi in zip(minimum, maximum, strict=True)) or not sum(minimum) <= 1 <= sum(maximum):
        raise ValueError("weight intervals must admit a probability vector")
    capacity = [hi - lo for lo, hi in zip(minimum, maximum, strict=True)]
    remaining = 1 - sum(minimum, Fraction(0))
    full_scores = tuple(score - sum(row) for score, row in zip(scores, reductions, strict=True))
    if any(score < 0 for score in full_scores):
        raise ValueError("chart risks and gains must remain nonnegative")

    def worst_risk(chosen: frozenset[int]) -> Fraction:
        current = [
            score - sum(row[i] for i in chosen)
            for score, row in zip(scores, reductions, strict=True)
        ]
        return _box_risk(current, minimum, capacity, remaining)

    @cache
    def feasible(chosen: frozenset[int]) -> bool:
        charge(len(scores) * (len(chosen) + len(scores).bit_length()))
        return worst_risk(chosen) <= goal

    if feasible(frozenset()):
        return ()
    if not allowance:
        return None
    charge(len(scores) * len(scores).bit_length())
    if _box_risk(full_scores, minimum, capacity, remaining) > goal:
        return None

    # A probability vector fixed at the floors gives a lower bound on every
    # feasible subset. Bound this probe separately if it cannot certify the budget.
    probe_work = len(scores) * (size + len(scores).bit_length()) + size * size.bit_length()
    if 2 * probe_work <= prefix_work_limit:
        weights = _maximizing_chart_weights(scores, minimum, capacity, remaining)
        deficit = sum(w * score for w, score in zip(weights, scores, strict=True)) - goal
        effective = [
            sum(w * gain for w, gain in zip(weights, column, strict=True))
            for column in zip(*reductions, strict=True)
        ]
        ranked = sorted(range(size), key=effective.__getitem__, reverse=True)
        for k, i in enumerate(ranked[:allowance], start=1):
            deficit -= effective[i]
            if deficit <= 0:
                prefix = frozenset(ranked[:k])
                if worst_risk(prefix) <= goal:
                    return tuple(sorted(prefix))
                break
        else:
            return None

    cuts: list[frozenset[int]] = []
    while True:
        candidate = _minimum_rounding_hit(cuts, min(size, allowance), charge)
        if candidate is None:
            return None
        if feasible(candidate):
            return tuple(sorted(candidate))
        charge(size)
        cut = frozenset(maximal_infeasible_rounding_cut(size, candidate, feasible, charge=charge))
        cuts = [prior for prior in cuts if not cut <= prior]
        cuts.append(cut)



def two_chart_rounding_relaxation(
    baseline_scores: tuple[Fraction | int, Fraction | int],
    gains: tuple[Sequence[Fraction | int], Sequence[Fraction | int]],
    first_probability_interval: tuple[Fraction | int, Fraction | int],
    allowance: int,
    *,
    work_limit: int = 65_536,
) -> tuple[Fraction, Fraction]:
    """Return the fractional lower bound and its maximizing first-chart probability.

    The second chart has the complementary probability. Exhausting the
    conservative work allowance raises ArithmeticError.
    """
    if type(allowance) is not int or type(work_limit) is not int or work_limit < 0:
        raise ValueError("the row and work allowances must be integers and the work allowance nonnegative")
    size = len(gains[0])
    if len(gains[1]) != size or not 0 <= allowance <= size:
        raise ValueError("gains must have equal width and the row allowance must fit that width")
    lower, upper = map(_rational, first_probability_interval)
    if not 0 <= lower <= upper <= 1:
        raise ValueError("the first-chart probability interval must lie in [0, 1]")
    crossings = lower < upper and 0 < allowance < size
    tests = 2 + size * (size - 1) // 2 if crossings else 2
    if max(1, size) * (2 + (tests + 1) * (1 + size.bit_length())) > work_limit:
        raise ArithmeticError("the exact two-chart rounding relaxation exceeds its work limit")
    b0, b1 = map(_rational, baseline_scores)
    first, second = (tuple(map(_rational, row)) for row in gains)
    if b0 < sum(first) or b1 < sum(second) or any(gain < 0 for row in (first, second) for gain in row):
        raise ValueError("chart risks and gains must remain nonnegative")
    slopes = [g0 - g1 for g0, g1 in zip(first, second, strict=True)]
    weights = {lower, upper}
    if crossings:
        for i, (slope, intercept) in enumerate(zip(slopes, second, strict=True)):
            for j in range(i):
                if slope != slopes[j]:
                    weight = (second[j] - intercept) / (slope - slopes[j])
                    if lower < weight < upper:
                        weights.add(weight)

    def bound(weight: Fraction) -> Fraction:
        values = (intercept + weight * slope for intercept, slope in zip(second, slopes, strict=True))
        gain = sum(nlargest(allowance, values), Fraction(0))
        return b1 + weight * (b0 - b1) - gain

    weight = max(weights, key=lambda value: (bound(value), -value))
    return bound(weight), weight



def _choose_tied_differences(
    differences: Sequence[Fraction], needed: int, target: Fraction, work_limit: int
) -> tuple[int, ...] | None:
    reached: list[dict[Fraction, int]] = [{Fraction(0): 0}] + [{} for _ in range(needed - 1)]
    mask_cost = 1 + len(differences) // 32
    for i, difference in enumerate(differences):
        selected_bit = 1 << i
        for count in range(min(i + 1, needed), 0, -1):
            for subtotal, mask in reached[count - 1].items():
                work_limit -= mask_cost
                if work_limit < 0:
                    raise ArithmeticError("the exact two-chart rounding ties exceed their work limit")
                total = subtotal + difference
                selected = mask | selected_bit
                if count < needed:
                    reached[count].setdefault(total, selected)
                elif total == target:
                    return tuple(j for j in range(len(differences)) if (selected >> j) & 1)
    return None


def two_chart_rounding_integral_witness(
    baseline_scores: tuple[Fraction | int, Fraction | int],
    gains: tuple[Sequence[Fraction | int], Sequence[Fraction | int]],
    first_probability_interval: tuple[Fraction | int, Fraction | int],
    allowance: int,
    *,
    work_limit: int = 65_536,
    tie_work_limit: int = 65_536,
) -> tuple[int, ...] | None:
    """Return an integer allocation attaining the fractional two-chart bound.

    A completed search without a witness returns None. Exhausting either
    the relaxation allowance or the interior tie-search allowance
    raises ArithmeticError.
    """
    if type(tie_work_limit) is not int or tie_work_limit < 0:
        raise ValueError("the tie work allowance must be a nonnegative integer")
    bound, weight = two_chart_rounding_relaxation(
        baseline_scores, gains, first_probability_interval, allowance, work_limit=work_limit
    )
    size = len(gains[0])
    if allowance in (0, size):
        return tuple(range(allowance))
    first, second = (tuple(map(_rational, row)) for row in gains)
    b0, b1 = map(_rational, baseline_scores)
    lower, upper = map(_rational, first_probability_interval)
    values = [weight * g0 + (1 - weight) * g1 for g0, g1 in zip(first, second, strict=True)]
    ranked = sorted(range(size), key=values.__getitem__, reverse=True)
    last = values[ranked[allowance - 1]]
    fixed = [i for i in ranked if values[i] > last]
    ties = [i for i in ranked if values[i] == last]
    needed = allowance - len(fixed)
    differences = [first[i] - second[i] for i in ties]

    if needed == len(ties) or lower == upper:
        chosen = ranked[:allowance]
    elif weight in (lower, upper):
        order = sorted(range(len(ties)), key=differences.__getitem__, reverse=weight == lower)
        chosen = fixed + [ties[i] for i in order[:needed]]
    else:
        omitted = 2 * needed > len(ties)
        count = len(ties) - needed if omitted else needed
        budget = tie_work_limit - len(ties) - count
        if budget < 0:
            raise ArithmeticError("the exact two-chart rounding ties exceed their work limit")
        target = b0 - b1 - sum(first[i] - second[i] for i in fixed)
        if omitted:
            target = sum(differences) - target
        selection = _choose_tied_differences(differences, count, target, budget)
        if selection is None:
            return None
        if omitted:
            skipped = set(selection)
            chosen = fixed + [i for j, i in enumerate(ties) if j not in skipped]
        else:
            chosen = fixed + [ties[i] for i in selection]

    r0 = b0 - sum(first[i] for i in chosen)
    r1 = b1 - sum(second[i] for i in chosen)
    if max(r1 + endpoint * (r0 - r1) for endpoint in (lower, upper)) == bound:
        return tuple(sorted(chosen))
    return None



def _two_chart_gain_bundles(
    pairs: Sequence[tuple[Fraction, Fraction]], allowance: int, charge: Callable[[int], None], mask_cost: int
) -> Iterator[tuple[Fraction, Fraction, int, int]]:
    size = len(pairs)
    charge(size * (1 + size.bit_length()))
    ordered = sorted(range(size), key=pairs.__getitem__)
    for (low, high), members in groupby(ordered, key=pairs.__getitem__):
        indices = list(members)
        remaining = min(len(indices), allowance)
        offset, step = 0, 1
        while remaining:
            take = min(step, remaining)
            charge(mask_cost * take)
            mask = sum(1 << index for index in indices[offset : offset + take])
            yield low * take, high * take, take, mask
            offset += take
            remaining -= take
            step *= 2


def minimum_two_chart_rounding_risk(
    baseline_scores: tuple[Fraction | int, Fraction | int],
    gains: tuple[Sequence[Fraction | int], Sequence[Fraction | int]],
    first_probability_interval: tuple[Fraction | int, Fraction | int],
    allowance: int,
    *,
    work_limit: int = 65_536,
) -> tuple[Fraction, tuple[int, ...]]:
    """Return the exact two-chart worst risk and a minimizing rounded allocation.

    The second chart has the complementary probability. If the exact
    nondominated search exceeds its work allowance, raise ArithmeticError.
    """
    risks, chosen = _two_chart_rounding_endpoints(
        baseline_scores, gains, first_probability_interval, allowance,
        work_limit=work_limit, all_allowances=False,
    )
    return risks[0], chosen


def two_chart_rounding_risk_curve(
    baseline_scores: tuple[Fraction | int, Fraction | int],
    gains: tuple[Sequence[Fraction | int], Sequence[Fraction | int]],
    first_probability_interval: tuple[Fraction | int, Fraction | int],
    allowance: int,
    *,
    work_limit: int = 65_536,
) -> tuple[Fraction, ...]:
    """Return exact worst risks for every row budget from zero to allowance."""
    risks, _ = _two_chart_rounding_endpoints(
        baseline_scores, gains, first_probability_interval, allowance,
        work_limit=work_limit, all_allowances=True,
    )
    return risks


def _two_chart_rounding_endpoints(
    baseline_scores: tuple[Fraction | int, Fraction | int],
    gains: tuple[Sequence[Fraction | int], Sequence[Fraction | int]],
    first_probability_interval: tuple[Fraction | int, Fraction | int],
    allowance: int,
    *,
    work_limit: int,
    all_allowances: bool,
) -> tuple[tuple[Fraction, ...], tuple[int, ...]]:
    if type(allowance) is not int or type(work_limit) is not int or work_limit < 0:
        raise ValueError("the row and work allowances must be integers and the work allowance nonnegative")
    size = len(gains[0])
    if len(gains[1]) != size or not 0 <= allowance <= size:
        raise ValueError("gains must have equal width and the row allowance must fit that width")
    lower, upper = map(_rational, first_probability_interval)
    if not 0 <= lower <= upper <= 1:
        raise ValueError("the first-chart probability interval must lie in [0, 1]")

    def charge(units: int) -> None:
        nonlocal work_limit
        work_limit -= units
        if work_limit < 0:
            raise ArithmeticError("the exact two-chart endpoint search exceeds its work limit")

    omitted = not all_allowances and 2 * allowance > size
    search_size = size - allowance if omitted else allowance
    charge(4 * size + search_size + 1)
    first, second = (tuple(map(_rational, row)) for row in gains)
    b0, b1 = map(_rational, baseline_scores)
    if b0 < sum(first) or b1 < sum(second) or any(gain < 0 for row in (first, second) for gain in row):
        raise ValueError("chart risks and gains must remain nonnegative")
    if omitted:
        b0, b1 = b0 - sum(first), b1 - sum(second)
    base_low, base_high = (b1 + weight * (b0 - b1) for weight in (lower, upper))
    if allowance == 0 or (not all_allowances and allowance == size):
        return (max(base_low, base_high),), tuple(range(allowance))
    sign = -1 if omitted else 1
    endpoint_gains = [
        (sign * (g1 + lower * (g0 - g1)), sign * (g1 + upper * (g0 - g1)))
        for g0, g1 in zip(first, second, strict=True)
    ]
    def risk(pair: tuple[Fraction, Fraction]) -> Fraction:
        low, high = pair
        return max(base_low - low, base_high - high)

    if search_size == 1:
        charge(size)
        index = min(range(size), key=lambda i: risk(endpoint_gains[i]))
        optimum = risk(endpoint_gains[index])
        if all_allowances:
            return (max(base_low, base_high), optimum), ()
        chosen = tuple(i for i in range(size) if i != index) if omitted else (index,)
        return (optimum,), chosen

    fronts: list[list[tuple[Fraction, Fraction, int]]] = [
        [(Fraction(0), Fraction(0), 0)], *([] for _ in range(search_size))
    ]
    mask_cost = 1 + (size + 31) // 32
    processed = 0
    for low_gain, high_gain, rows, bundle in _two_chart_gain_bundles(
        endpoint_gains, search_size, charge, mask_cost
    ):
        processed += rows
        for count in range(min(processed, search_size), rows - 1, -1):
            existing, previous = fronts[count], fronts[count - rows]
            charge(mask_cost * (len(existing) + len(previous)))
            added = ((low + low_gain, high + high_gain, mask | bundle) for low, high, mask in previous)
            retained: list[tuple[Fraction, Fraction, int]] = []
            for low, high, mask in merge(existing, added, reverse=True):
                if not retained or high > retained[-1][1]:
                    retained.append((low, high, mask))
            fronts[count] = retained

    if all_allowances:
        charge(sum(map(len, fronts)))
        return tuple(min(risk((low, high)) for low, high, _ in front) for front in fronts), ()

    charge(size + len(fronts[search_size]))

    low, high, mask = min(fronts[search_size], key=lambda pair: risk((pair[0], pair[1])))
    bits = mask.to_bytes((size + 7) // 8, byteorder="little")
    chosen = tuple(i for i in range(size) if bool(bits[i // 8] & (1 << (i % 8))) != omitted)
    return (risk((low, high)),), chosen

def _prepare_three_chart_rounding(
    baseline_scores: tuple[Fraction | int, Fraction | int, Fraction | int],
    gains: tuple[Sequence[Fraction | int], Sequence[Fraction | int], Sequence[Fraction | int]],
    lower: tuple[Fraction | int, Fraction | int, Fraction | int],
    upper: tuple[Fraction | int, Fraction | int, Fraction | int],
    allowance: int,
    work_limit: int,
    charge: Callable[[int], None],
) -> tuple[
    tuple[Fraction, ...],
    tuple[tuple[Fraction, ...], ...],
    tuple[Fraction, ...],
    tuple[Fraction, ...],
    tuple[Fraction, ...],
]:
    if not (len(baseline_scores) == len(gains) == len(lower) == len(upper) == 3):
        raise ValueError("supply exactly three charts")
    if type(allowance) is not int or type(work_limit) is not int or work_limit < 0:
        raise ValueError("the row and work allowances must be integers and the work allowance nonnegative")
    size = len(gains[0])
    if any(len(row) != size for row in gains) or not 0 <= allowance <= size:
        raise ValueError("gains must have equal width and the row allowance must fit that width")
    lo, hi = tuple(map(_rational, lower)), tuple(map(_rational, upper))
    if any(not 0 <= a <= b <= 1 for a, b in zip(lo, hi, strict=True)) or not sum(lo) <= 1 <= sum(hi):
        raise ValueError("weight intervals must admit a probability vector")
    charge(6 * size + 1)
    scores = tuple(map(_rational, baseline_scores))
    reductions = tuple(tuple(map(_rational, row)) for row in gains)
    final = tuple(score - sum(row) for score, row in zip(scores, reductions, strict=True))
    if any(score < 0 for score in final) or any(
        gain < 0 for row in reductions for gain in row
    ):
        raise ValueError("chart risks and gains must remain nonnegative")
    return scores, reductions, lo, hi, final


def _three_chart_probability_vertices(
    lo: Sequence[Fraction], hi: Sequence[Fraction]
) -> list[tuple[Fraction, Fraction, Fraction]]:
    vertices = set()
    for free in range(3):
        first, second = (j for j in range(3) if j != free)
        for a in (lo[first], hi[first]):
            for b in (lo[second], hi[second]):
                c = 1 - a - b
                if lo[free] <= c <= hi[free]:
                    weight = [Fraction(0)] * 3
                    weight[first], weight[second], weight[free] = a, b, c
                    vertices.add((weight[0], weight[1], weight[2]))
    return sorted(vertices)


def _undominated_chart_vertices(
    base: tuple[Fraction, ...], gains: Sequence[tuple[Fraction, ...]], count: int, *, all_allowances: bool
) -> tuple[int, ...]:
    size = len(gains)
    ratio = Fraction(count, 2 * size if all_allowances else size)
    means = [value - ratio * sum(gain[i] for gain in gains) for i, value in enumerate(base)]
    ordered = sorted(range(len(base)), key=means.__getitem__, reverse=True)
    retained: list[int] = []
    for vertex in ordered:
        for other in retained:
            least = nsmallest(count, (gain[vertex] - gain[other] for gain in gains))
            if all_allowances:
                least = [gain for gain in least if gain < 0]
            if base[vertex] - base[other] <= sum(least):
                break
        else:
            retained.append(vertex)
    return tuple(sorted(retained))


def minimum_three_chart_rounding_risk(
    baseline_scores: tuple[Fraction | int, Fraction | int, Fraction | int],
    gains: tuple[Sequence[Fraction | int], Sequence[Fraction | int], Sequence[Fraction | int]],
    lower: tuple[Fraction | int, Fraction | int, Fraction | int],
    upper: tuple[Fraction | int, Fraction | int, Fraction | int],
    allowance: int,
    *,
    work_limit: int = 65_536,
    prune_vertices: bool = False,
) -> tuple[Fraction, tuple[int, ...]]:
    """Return the exact three-chart worst risk and a minimizing set of rows.

    Search a finite cell with one optional increase per block. Exhausting
    the conservative work allowance raises ArithmeticError.
    Opt into fixed-count vertex pruning with prune_vertices.
    """
    risks, chosen = _three_chart_rounding_endpoints(
        baseline_scores, gains, lower, upper, allowance, work_limit=work_limit, all_allowances=False, prune_vertices=prune_vertices
    )
    return risks[0], chosen


def three_chart_rounding_risk_curve(
    baseline_scores: tuple[Fraction | int, Fraction | int, Fraction | int],
    gains: tuple[Sequence[Fraction | int], Sequence[Fraction | int], Sequence[Fraction | int]],
    lower: tuple[Fraction | int, Fraction | int, Fraction | int],
    upper: tuple[Fraction | int, Fraction | int, Fraction | int],
    allowance: int,
    *,
    work_limit: int = 65_536,
    prune_vertices: bool = False,
) -> tuple[Fraction, ...]:
    """Return exact worst risks for every row budget from zero to allowance."""
    risks, _ = _three_chart_rounding_endpoints(
        baseline_scores, gains, lower, upper, allowance, work_limit=work_limit, all_allowances=True, prune_vertices=prune_vertices
    )
    return risks


def _three_vertex_rounding_front(
    candidates: Iterator[tuple[tuple[Fraction, ...], int]], size: int, charge: Callable[[int], None]
) -> list[tuple[tuple[Fraction, ...], int]]:
    retained: list[tuple[tuple[Fraction, ...], int]] = []
    saved = 0
    first_gain = None
    group_start = 0
    for seen, (vector, mask) in enumerate(candidates, start=1):
        if retained:
            charge(1)
            saved -= 1
        if vector[0] != first_gain:
            first_gain = vector[0]
            group_start = len(retained)
        for prior in range(group_start):
            earlier = retained[prior][0]
            charge(2)
            saved += 1
            if earlier[1] >= vector[1] and earlier[2] >= vector[2]:
                break
        else:
            # Within a tied first-gain group the second gains already
            # descend, so the retained third gains strictly increase.
            group_count = len(retained) - group_start
            if group_count:
                charge(1)
                if retained[-1][0][2] >= vector[2]:
                    saved += 2  # The old scan checks at least one pair.
                else:
                    saved += 3 * group_count - 1
                    retained.append((vector, mask))
            else:
                retained.append((vector, mask))

        # The original direct scan charged all three coordinates per pair.
        # It also has at least one pair to check per remaining candidate.
        remaining = size - seen
        if remaining >= 32:
            indexed_size = len(retained) + remaining
            depth = indexed_size.bit_length()
            # Setup and updates can touch every indexed item, but the
            # already-retained prefix needs no query.
            upper = indexed_size * (2 + 2 * depth) + remaining * depth
            if upper <= saved + 3 * remaining:
                return _indexed_three_vertex_rounding_front(chain(retained, candidates), indexed_size, len(retained), charge)
    return retained


def _indexed_three_vertex_rounding_front(
    candidates: Iterator[tuple[tuple[Fraction, ...], int]], size: int, kept: int, charge: Callable[[int], None]
) -> list[tuple[tuple[Fraction, ...], int]]:
    # Rank the second gains by comparisons. The first gain is already
    # nonincreasing in the stable merge.
    charge(size * (2 + size.bit_length()))
    items = list(candidates)
    ranks = [0] * size
    distinct = 0
    last = None
    for i in sorted(range(size), key=lambda i: items[i][0][1], reverse=True):
        second = items[i][0][1]
        if second != last:
            distinct += 1
            last = second
        ranks[i] = distinct

    maxima: list[Fraction | None] = [None] * (distinct + 1)
    retained = []
    for i, (item, rank) in enumerate(zip(items, ranks, strict=True)):
        third = item[0][2]
        # A Fenwick prefix contains precisely the earlier entries
        # whose second gain is at least this candidate's second gain.
        prefix = rank if i >= kept else 0
        while prefix:
            charge(1)
            maximum = maxima[prefix]
            if maximum is not None and maximum >= third:
                break
            prefix -= prefix & -prefix
        if prefix:
            continue
        retained.append(item)
        while rank <= distinct:
            charge(1)
            maximum = maxima[rank]
            if maximum is not None and maximum >= third:
                break
            maxima[rank] = third
            rank += rank & -rank
    return retained


def _three_chart_rounding_endpoints(
    baseline_scores: tuple[Fraction | int, Fraction | int, Fraction | int],
    gains: tuple[Sequence[Fraction | int], Sequence[Fraction | int], Sequence[Fraction | int]],
    lower: tuple[Fraction | int, Fraction | int, Fraction | int],
    upper: tuple[Fraction | int, Fraction | int, Fraction | int],
    allowance: int,
    *,
    work_limit: int,
    all_allowances: bool,
    prune_vertices: bool,
) -> tuple[tuple[Fraction, ...], tuple[int, ...]]:
    def charge(units: int) -> None:
        nonlocal work_limit
        work_limit -= units
        if work_limit < 0:
            raise ArithmeticError("the exact three-chart vertex search exceeds its work limit")

    scores, reductions, lo, hi, final = _prepare_three_chart_rounding(
        baseline_scores, gains, lower, upper, allowance, work_limit, charge
    )
    size = len(reductions[0])
    omitted = not all_allowances and 2 * allowance > size
    count = size - allowance if omitted else allowance
    charge(count)

    weights = _three_chart_probability_vertices(lo, hi)
    width = len(weights)

    def project(values: Sequence[Fraction]) -> tuple[Fraction, ...]:
        return tuple(sum((a * b for a, b in zip(weight, values, strict=True)), Fraction(0)) for weight in weights)

    base = project(final if omitted else scores)

    def risk(vector: tuple[Fraction, ...]) -> Fraction:
        return max(value - gain for value, gain in zip(base, vector, strict=True))

    if not count:
        return (max(base),), tuple(range(allowance))
    charge(4 * size * width)
    sign = -1 if omitted else 1
    vertex_gains = [
        project(tuple(sign * gain for gain in column))
        for column in zip(*reductions, strict=True)
    ]
    if count == 1:
        charge(size * (width + 1))
        index = min(range(size), key=lambda row: risk(vertex_gains[row]))
        chosen = tuple(i for i in range(size) if i != index) if omitted else (index,)
        optimum = risk(vertex_gains[index])
        if all_allowances:
            return (max(base), optimum), ()
        return (optimum,), chosen

    selection_work = size * (1 + count.bit_length())
    probe_work = 2 * width * size + width * width.bit_length() + comb(width, 2) * selection_work
    if prune_vertices and width > 1 and probe_work <= min(4_096, work_limit - selection_work):
        charge(probe_work)
        active = _undominated_chart_vertices(base, vertex_gains, count, all_allowances=all_allowances)
        if len(active) < width:
            base = tuple(base[i] for i in active)
            vertex_gains = [tuple(gain[i] for i in active) for gain in vertex_gains]
            width = len(active)
    if width == 1:
        charge(selection_work)
        ranked = nlargest(count, range(size), key=lambda row: vertex_gains[row][0])
        if all_allowances:
            totals = accumulate((vertex_gains[i][0] for i in ranked), initial=Fraction(0))
            return tuple(base[0] - total for total in totals), ()
        selected_rows = set(ranked)
        chosen = tuple(i for i in range(size) if (i in selected_rows) != omitted)
        return (base[0] - sum(vertex_gains[i][0] for i in selected_rows),), chosen

    fronts: list[list[tuple[tuple[Fraction, ...], int]]] = [
        [((Fraction(0),) * width, 0)], *([] for _ in range(count))
    ]
    # Risk-only states use a constant sentinel instead of growing masks.
    mask_cost = 1 if all_allowances else 1 + (size + 31) // 32
    for i, gain in enumerate(vertex_gains):
        for rows in range(min(i + 1, count), 0, -1):
            existing, previous = fronts[rows], fronts[rows - 1]
            candidate_count = len(existing) + len(previous)
            charge((width + mask_cost) * (1 + candidate_count))
            selected = 0 if all_allowances else 1 << i
            added = (
                (tuple(a + b for a, b in zip(vector, gain, strict=True)), mask | selected)
                for vector, mask in previous
            )
            # Translation preserves descending lexicographic order. Comparing
            # only vectors already retained suffices in that traversal order.
            candidates = merge(existing, added, key=lambda item: item[0], reverse=True)
            retained: list[tuple[tuple[Fraction, ...], int]] = []
            if width == 2:
                for vector, mask in candidates:
                    if retained:
                        charge(1)
                        if retained[-1][0][1] >= vector[1]:
                            continue
                    retained.append((vector, mask))
            elif width == 3:
                retained = _three_vertex_rounding_front(candidates, candidate_count, charge)
            else:
                for vector, mask in candidates:
                    for earlier, _ in retained:
                        charge(width)
                        if all(a >= b for a, b in zip(earlier, vector, strict=True)):
                            break
                    else:
                        retained.append((vector, mask))
            fronts[rows] = retained

    if all_allowances:
        charge(width * sum(map(len, fronts)))
        return tuple(min(risk(vector) for vector, _ in front) for front in fronts), ()
    charge(size + width * len(fronts[count]))
    vector, mask = min(fronts[count], key=lambda item: risk(item[0]))
    bits = mask.to_bytes((size + 7) // 8, byteorder="little")
    chosen = tuple(i for i in range(size) if bool(bits[i // 8] & (1 << (i % 8))) != omitted)
    return (risk(vector),), chosen

def _ordered_distinct_probabilities(
    candidates: Iterable[tuple[Fraction, Fraction, Fraction]], charge: Callable[[int], None]
) -> list[tuple[Fraction, Fraction, Fraction]]:
    # Merge small sorted runs so repeated intersections shrink before a
    # large sort. Using comparisons keeps the cost independent of hashes.
    runs: dict[int, list[tuple[Fraction, Fraction, Fraction]]] = {}
    pending: list[tuple[Fraction, Fraction, Fraction]] = []

    def add_run() -> None:
        charge(len(pending) * len(pending).bit_length())
        current = [value for value, _ in groupby(sorted(pending))]
        pending.clear()
        level = 0
        while level in runs:
            prior = runs.pop(level)
            charge(len(prior) + len(current))
            current = [value for value, _ in groupby(merge(prior, current))]
            level += 1
        runs[level] = current

    previous = None
    for candidate in candidates:
        if candidate != previous:
            pending.append(candidate)
            previous = candidate
            if len(pending) == 64:
                add_run()
    if pending:
        add_run()
    charge(sum(map(len, runs.values())) * (1 + len(runs).bit_length()))
    return [value for value, _ in groupby(merge(*runs.values()))]


def three_chart_rounding_relaxation(
    baseline_scores: tuple[Fraction | int, Fraction | int, Fraction | int],
    gains: tuple[Sequence[Fraction | int], Sequence[Fraction | int], Sequence[Fraction | int]],
    lower: tuple[Fraction | int, Fraction | int, Fraction | int],
    upper: tuple[Fraction | int, Fraction | int, Fraction | int],
    allowance: int,
    *,
    work_limit: int = 65_536,
) -> tuple[Fraction, tuple[Fraction, Fraction, Fraction]]:
    """Return the fractional lower bound and a maximizing three-chart probability.

    The arrangement consists of probability bounds and pairwise gain
    ties. Exhausting the conservative work allowance raises ArithmeticError.
    """
    def charge(units: int) -> None:
        nonlocal work_limit
        work_limit -= units
        if work_limit < 0:
            raise ArithmeticError("the exact three-chart rounding relaxation exceeds its work limit")

    scores, reductions, lo, hi, final = _prepare_three_chart_rounding(
        baseline_scores, gains, lower, upper, allowance, work_limit, charge
    )
    size = len(reductions[0])

    vertices = _three_chart_probability_vertices(lo, hi)
    if allowance in (0, size):
        residual = final if allowance else scores

        def affine_risk(weight: tuple[Fraction, Fraction, Fraction]) -> Fraction:
            return sum((w * r for w, r in zip(weight, residual, strict=True)), Fraction(0))

        weight = max(vertices, key=affine_risk)
        return affine_risk(weight), weight

    # Write each affine form as a*x + b*y + c after substituting
    # the third probability 1 - x - y.
    a, b, c = scores
    base = a - c, b - c, c
    forms = [(a - c, b - c, c) for a, b, c in zip(*reductions, strict=True)]

    def bound(x: Fraction, y: Fraction) -> Fraction:
        a, b, c = base
        values = (i * x + j * y + k for i, j, k in forms)
        return a * x + b * y + c - sum(nlargest(allowance, values), Fraction(0))

    bound_work = 1 + size * (1 + allowance.bit_length())
    if len(vertices) == 1:
        charge(bound_work)
        x, y, z = vertices[0]
        return bound(x, y), (x, y, z)

    # A line (a, b, c) denotes a*x + b*y = c.
    zero, one = Fraction(0), Fraction(1)
    walls = [(one, zero, x) for x in (lo[0], hi[0])]
    walls.extend((zero, one, y) for y in (lo[1], hi[1]))
    walls.extend((one, one, 1 - z) for z in (lo[2], hi[2]))
    charge(size * (1 + size.bit_length()))
    distinct = [form for form, _ in groupby(sorted(forms))]
    width = len(distinct)
    charge(len(vertices) * width + (1 + len(vertices)) * comb(width, 2))
    vertex_gains = [tuple(a * x + b * y + c for x, y, _ in vertices) for a, b, c in distinct]
    incident: list[list[tuple[Fraction, Fraction, Fraction]]] = [[] for _ in distinct]
    tie_lines: list[tuple[Fraction, Fraction, Fraction]] = []
    for i, (a, b, c) in enumerate(distinct):
        for j in range(i):
            d, e, f = distinct[j]
            da, db, dc = a - d, b - e, f - c
            unit = da or db
            if not unit:
                continue
            differences = [u - v for u, v in zip(vertex_gains[i], vertex_gains[j], strict=True)]
            if min(differences) <= 0 <= max(differences):
                line = da / unit, db / unit, dc / unit
                # At a triple intersection the earliest tied row is
                # enough to span both independent tie lines.
                for lines in (tie_lines, incident[j]):
                    if not lines or lines[-1] != line:
                        lines.append(line)

    def unique_lines(
        lines: list[tuple[Fraction, Fraction, Fraction]],
    ) -> list[tuple[Fraction, Fraction, Fraction]]:
        charge(len(lines) * len(lines).bit_length())
        return [line for line, _ in groupby(sorted(lines))]

    tie_lines = unique_lines(tie_lines)
    line_groups = [unique_lines(lines) for lines in incident if len(lines) > 1]
    charge(len(walls) * len(tie_lines) + sum(comb(len(lines), 2) for lines in line_groups))

    def intersect(
        first: tuple[Fraction, Fraction, Fraction],
        second: tuple[Fraction, Fraction, Fraction],
    ) -> tuple[Fraction, Fraction, Fraction] | None:
        a, b, c = first
        d, e, f = second
        det = a * e - b * d
        if det:
            x, y = (c * e - b * f) / det, (a * f - c * d) / det
            z = 1 - x - y
            if lo[0] <= x <= hi[0] and lo[1] <= y <= hi[1] and lo[2] <= z <= hi[2]:
                return x, y, z
        return None

    def intersections() -> Iterator[tuple[Fraction, Fraction, Fraction]]:
        yield from vertices
        for line in tie_lines:
            for wall in walls:
                weight = intersect(line, wall)
                if weight is not None:
                    yield weight
        for lines in line_groups:
            for first, second in combinations(lines, 2):
                weight = intersect(first, second)
                if weight is not None:
                    yield weight

    unique_weights = _ordered_distinct_probabilities(intersections(), charge)
    charge((len(unique_weights) + 1) * bound_work)
    optimum = max(unique_weights, key=lambda weight: bound(weight[0], weight[1]))
    return bound(optimum[0], optimum[1]), optimum


def three_chart_rounding_integral_witness(
    baseline_scores: tuple[Fraction | int, Fraction | int, Fraction | int],
    gains: tuple[Sequence[Fraction | int], Sequence[Fraction | int], Sequence[Fraction | int]],
    lower: tuple[Fraction | int, Fraction | int, Fraction | int],
    upper: tuple[Fraction | int, Fraction | int, Fraction | int],
    allowance: int,
    *,
    work_limit: int = 65_536,
    tie_work_limit: int = 65_536,
) -> tuple[int, ...] | None:
    """Return an integer allocation attaining the fractional three-chart bound.

    Search only the rows tied at the cutoff gain at a maximizing probability.
    A completed search without a witness returns None. Exhausting either
    work allowance raises ArithmeticError.
    """
    if type(tie_work_limit) is not int or tie_work_limit < 0:
        raise ValueError("the tie work allowance must be a nonnegative integer")
    bound, weights = three_chart_rounding_relaxation(
        baseline_scores, gains, lower, upper, allowance, work_limit=work_limit
    )
    size = len(gains[0])
    if allowance in (0, size):
        return tuple(range(allowance))

    tie_work_limit -= size * (1 + size.bit_length())
    if tie_work_limit < 0:
        raise ArithmeticError("the exact three-chart rounding ties exceed their work limit")
    effective = [
        sum((w * value for w, value in zip(weights, column, strict=True)), Fraction(0))
        for column in zip(*gains, strict=True)
    ]
    ranked = sorted(range(size), key=effective.__getitem__, reverse=True)
    cutoff = effective[ranked[allowance - 1]]
    fixed = [i for i in ranked if effective[i] > cutoff]
    tied = [i for i in ranked if effective[i] == cutoff]
    needed = allowance - len(fixed)
    reduced_scores = tuple(
        _rational(score) - sum(row[i] for i in fixed)
        for score, row in zip(baseline_scores, gains, strict=True)
    )
    first, second, third = (tuple(row[i] for i in tied) for row in gains)
    a, b, c = reduced_scores
    optimum, chosen = minimum_three_chart_rounding_risk(
        (a, b, c), (first, second, third), lower, upper, needed, work_limit=tie_work_limit
    )
    if optimum != bound:
        return None
    return tuple(sorted([*fixed, *(tied[i] for i in chosen)]))


def _solve_cutoff_equalities(matrix: list[list[Fraction]]) -> tuple[Fraction, ...] | None:
    """Solve a square augmented system, skipping dependent equalities."""
    size = len(matrix)
    for column in range(size):
        pivot = next((i for i in range(column, size) if matrix[i][column]), None)
        if pivot is None:
            return None
        matrix[column], matrix[pivot] = matrix[pivot], matrix[column]
        row = matrix[column]
        pivot_value = row[column]
        row[column:] = [value / pivot_value for value in row[column:]]
        for i, other in enumerate(matrix):
            if i != column and other[column]:
                scale = other[column]
                other[column:] = [a - scale * b for a, b in zip(other[column:], row[column:], strict=True)]
    return tuple(row[-1] for row in matrix)


def box_rounding_relaxation(
    baseline_scores: Sequence[Fraction | int],
    gains: Sequence[Sequence[Fraction | int]],
    lower: Sequence[Fraction | int],
    upper: Sequence[Fraction | int],
    allowance: int,
    *,
    work_limit: int = 65_536,
) -> tuple[Fraction, tuple[Fraction, ...]]:
    """Return the exact fractional cell bound and a maximizing box probability.

    Enumerate a bounded number of cutoff equalities. The general search
    can require work exponential in the number of varying probabilities.
    Exhausting the work allowance raises ArithmeticError.
    """
    charts = len(baseline_scores)
    if not charts or not (charts == len(gains) == len(lower) == len(upper)):
        raise ValueError("supply one baseline, gain row, and probability interval per chart")
    if type(allowance) is not int or type(work_limit) is not int or work_limit < 0:
        raise ValueError("the row and work allowances must be integers and the work allowance nonnegative")
    size = len(gains[0])
    if not 0 <= allowance <= size or any(len(row) != size for row in gains):
        raise ValueError("gains must have equal width and the row allowance must fit that width")

    def charge(units: int) -> None:
        nonlocal work_limit
        work_limit -= units
        if work_limit < 0:
            raise ArithmeticError("the exact chart-box rounding relaxation exceeds its work limit")

    charge(charts * (3 + 2 * size))
    lo, hi = tuple(map(_rational, lower)), tuple(map(_rational, upper))
    if any(not 0 <= a <= b <= 1 for a, b in zip(lo, hi, strict=True)) or not sum(lo) <= 1 <= sum(hi):
        raise ValueError("weight intervals must admit a probability vector")
    scores = tuple(map(_rational, baseline_scores))
    reductions = tuple(tuple(map(_rational, row)) for row in gains)
    final = tuple(score - sum(row) for score, row in zip(scores, reductions, strict=True))
    if any(score < 0 for score in final) or any(gain < 0 for row in reductions for gain in row):
        raise ValueError("chart risks and gains must remain nonnegative")
    lo, hi = _tighten_box_weights(lo, hi)

    def dot(weights: Sequence[Fraction], values: Sequence[Fraction]) -> Fraction:
        return sum((w * value for w, value in zip(weights, values, strict=True)), Fraction(0))

    def maximize_affine(residual: Sequence[Fraction]) -> tuple[Fraction, tuple[Fraction, ...]]:
        charge(charts * (1 + charts.bit_length()))
        capacity = tuple(b - a for a, b in zip(lo, hi, strict=True))
        weight = _maximizing_chart_weights(residual, lo, capacity, 1 - sum(lo, Fraction(0)))
        return dot(weight, residual), weight

    if allowance in (0, size):
        return maximize_affine(final if allowance else scores)

    columns = list(zip(*reductions, strict=True))
    bound_work = charts + size * (charts + allowance.bit_length())

    def bound(weights: tuple[Fraction, ...]) -> Fraction:
        charge(bound_work)
        return dot(weights, scores) - sum(
            nlargest(allowance, (dot(weights, gain) for gain in columns)), Fraction(0)
        )

    varying = tuple(i for i, (a, b) in enumerate(zip(lo, hi, strict=True)) if a < b)
    if not varying:
        return bound(lo), lo
    fixed = tuple(i for i in range(charts) if lo[i] == hi[i])
    reference = varying[-1]
    residual_mass = 1 - sum((lo[i] for i in fixed), Fraction(0))

    def affine_key(gain: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
        anchor = gain[reference]
        offset = residual_mass * anchor + sum((lo[i] * gain[i] for i in fixed), Fraction(0))
        return (offset, *(gain[i] - anchor for i in varying[:-1]))

    charge(charts * size * (1 + size.bit_length()))
    forms = sorted((affine_key(gain), gain) for gain in columns)
    distinct = [next(group)[1] for _, group in groupby(forms, key=lambda entry: entry[0])]
    if len(distinct) == 1:
        residual = tuple(score - allowance * gain for score, gain in zip(scores, distinct[0], strict=True))
        return maximize_affine(residual)

    dimension = len(varying) - 1
    best: tuple[Fraction, tuple[Fraction, ...]] | None = None

    for ties in range(min(dimension, len(distinct) - 1) + 1):
        order = ties + 1
        for pinned in combinations(varying, dimension - ties):
            charge(charts)
            pinned_set = set(pinned)
            free = tuple(i for i in varying if i not in pinned_set)
            assigned = (*fixed, *pinned)
            minimum = sum(lo[i] for i in free)
            maximum = sum(hi[i] for i in free)
            for limits in product(*((lo[i], hi[i]) for i in pinned)):
                charge(charts)
                weights = list(lo)
                for i, q in zip(pinned, limits, strict=True):
                    weights[i] = q
                remaining = 1 - sum((weights[i] for i in assigned), Fraction(0))
                if not minimum <= remaining <= maximum:
                    continue
                for equal in combinations(distinct, order if ties else 0):
                    charge(order**3 + order * charts)
                    matrix = [[Fraction(1)] * order + [remaining]]
                    if equal:
                        anchor, *others = equal
                        for gain in others:
                            rhs = -sum((weights[i] * (anchor[i] - gain[i]) for i in assigned), Fraction(0))
                            matrix.append([anchor[i] - gain[i] for i in free] + [rhs])
                    solution = _solve_cutoff_equalities(matrix)
                    if solution is None or any(
                        not lo[i] <= value <= hi[i] for i, value in zip(free, solution, strict=True)
                    ):
                        continue
                    for i, q in zip(free, solution, strict=True):
                        weights[i] = q
                    candidate = tuple(weights)
                    value = bound(candidate)
                    if best is None or value > best[0] or (value == best[0] and candidate < best[1]):
                        best = value, candidate
    assert best is not None  # Every nonempty probability box has a vertex.
    return best
