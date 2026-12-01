"""Exact robust row budgets for box-constrained evaluation weights."""

from collections.abc import Callable, Iterable, Iterator, Sequence
from fractions import Fraction
from heapq import heapify, heapreplace
from math import ceil

from tools.risk_research.finite_marginals import minimum_marginal_allocation
from tools.risk_research.robust_dual_budget import minimum_disjoint_robust_counts
from tools.risk_research.robust_two_face_target import minimum_two_face_robust_counts


def _threshold_counts(
    score: Callable[[int, int], Fraction],
    floors: Sequence[int],
    lower: Sequence[Fraction],
    capacities: Sequence[Fraction],
    remaining: Fraction,
    threshold: Fraction,
    target: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    def cost(i: int, count: int) -> Fraction:
        value = score(i, count)
        return lower[i] * value + capacities[i] * max(Fraction(0), value - threshold)

    counts = list(floors)
    costs = [cost(i, floor) for i, floor in enumerate(floors)]
    risk = remaining * threshold + sum(costs)
    if risk <= target:
        return tuple(counts)
    if not allowance:
        return None
    gains = [(cost(i, floor + 1) - costs[i], i) for i, floor in enumerate(floors)]
    heapify(gains)
    for extra in range(1, allowance + 1):
        gain, i = gains[0]
        if not gain:
            break
        risk += gain
        counts[i] += 1
        if risk <= target:
            return tuple(counts)
        if extra < allowance:
            heapreplace(gains, (cost(i, counts[i] + 1) - cost(i, counts[i]), i))
    return None


def _allowance_limits(allowance: int) -> Iterator[int]:
    limit = min(1, allowance)
    yield limit
    while limit < allowance:
        limit = min(2 * limit, allowance)
        yield limit


def _minimum_score_budget(
    score: Callable[[int, int], Fraction],
    floors: Sequence[int],
    thresholds: Iterable[Fraction],
    lower: Sequence[Fraction],
    capacities: Sequence[Fraction],
    remaining: Fraction,
    target: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    best = None
    floor_total = sum(floors)
    for threshold in thresholds:
        counts = _threshold_counts(
            score, floors, lower, capacities, remaining, threshold, target, allowance
        )
        if counts is not None:
            best = counts
            allowance = sum(counts) - floor_total - 1
            if allowance < 0:
                break
    return best


def _box_risk(
    scores: Sequence[Fraction],
    lower: Sequence[Fraction],
    capacities: Sequence[Fraction],
    remaining: Fraction,
) -> Fraction:
    risk = sum(
        (mass * score for mass, score in zip(lower, scores, strict=True)), Fraction()
    )
    if remaining:
        for i in sorted(range(len(scores)), key=scores.__getitem__, reverse=True):
            mass = min(remaining, capacities[i])
            risk += mass * scores[i]
            remaining -= mass
            if not remaining:
                break
    return risk


def _rational(value: Fraction | int) -> Fraction:
    if isinstance(value, bool) or not isinstance(value, (int, Fraction)):
        raise ValueError(
            "Coefficients, weight bounds, and target must be integers or fractions."
        )
    return Fraction(value)


def _minimum_fixed_box_counts(
    costs: Sequence[Fraction],
    floors: Sequence[int],
    weights: Sequence[Fraction],
    goal: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    effective = [cost * weight for cost, weight in zip(costs, weights, strict=True)]
    return _minimum_fixed_cost_counts(effective, floors, goal, allowance)


def _minimum_fixed_cost_counts(
    effective: Sequence[Fraction], floors: Sequence[int], goal: Fraction, allowance: int
) -> tuple[int, ...] | None:
    active = [i for i, cost in enumerate(effective) if cost]
    if len(active) == 1:
        i = active[0]
        count = max(floors[i], ceil(effective[i] / goal))
        if count - floors[i] > allowance:
            return None
        return (*floors[:i], count, *floors[i + 1 :])
    uniform_count = ceil(sum(effective) / goal)
    if allowance < sum(max(0, uniform_count - floors[i]) for i in active):
        counts = minimum_marginal_allocation(effective, floors, sum(floors) + allowance)
        if (
            sum(cost / count for cost, count in zip(effective, counts, strict=True))
            > goal
        ):
            return None
    return minimum_disjoint_robust_counts((effective,), floors, (goal,))


def _symmetric_counts(
    size: int, cost: Fraction, lower: Fraction, upper: Fraction, target: Fraction
) -> tuple[int, ...]:
    base = int(cost / target)
    mass = base * ((base + 1) * target / cost - 1)
    if mass == 1:
        return (base,) * size
    raised = ceil(size - mass / upper)
    if lower:
        raised = min(raised, ceil((1 - mass) / lower))
    return (base + 1,) * raised + (base,) * (size - raised)


def _floor_respecting_balanced_counts(
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    cost: Fraction,
    floors: Sequence[int],
    total: int,
) -> tuple[tuple[int, ...], Fraction] | None:
    size = len(floors)
    base, raised = divmod(total, size)
    forced = {i for i, floor in enumerate(floors) if floor > base}
    if len(forced) > raised or max(floors) > base + 1:
        return None
    eligible = [i for i in range(size) if i not in forced]
    small_caps = set(sorted(eligible, key=upper.__getitem__)[: size - raised])
    free_raised = raised - len(forced)
    large_lowers = forced | set(
        sorted(eligible, key=lower.__getitem__, reverse=True)[:free_raised]
    )
    cap_mass = sum((upper[i] for i in small_caps), Fraction(0))
    residual_mass = 1 - sum((lower[i] for i in large_lowers), Fraction(0))
    if cap_mass <= residual_mass:
        counts = tuple(base if i in small_caps else base + 1 for i in range(size))
        mass = cap_mass
    else:
        counts = tuple(base + 1 if i in large_lowers else base for i in range(size))
        mass = residual_mass
    risk = cost * (Fraction(1, base + 1) + mass / (base * (base + 1)))
    return counts, risk


def _uniform_complement_count_bound(
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    cost: Fraction,
    floors: Sequence[int],
    target: Fraction,
) -> int:
    indices = range(len(floors))
    size = len(floors) - 1
    smallest_caps = sorted(indices, key=upper.__getitem__)[:2]
    largest_lowers = sorted(indices, key=lower.__getitem__, reverse=True)[:2]
    floor_total = sum(floors)
    bounds = []
    for excluded in indices:
        cap_index = (
            smallest_caps[1] if smallest_caps[0] == excluded else smallest_caps[0]
        )
        lower_index = (
            largest_lowers[1] if largest_lowers[0] == excluded else largest_lowers[0]
        )
        cap = upper[cap_index]
        floor = lower[lower_index]
        level = min((1 - lower[excluded]) / size, cap)
        bound = floor_total - floors[excluded]
        if level >= floor and 1 - size * level <= upper[excluded]:
            bound = max(bound, ceil(cost * size**2 * level / target))
        bounds.append(bound)
    return max(
        ceil(Fraction(sum(bounds), size)),
        max(floor + bound for floor, bound in zip(floors, bounds, strict=True)),
    )


def _floor_water_level(floors: Sequence[int], total: int) -> int:
    low, high = min(floors), total // len(floors) + 1
    while high - low > 1:
        middle = (low + high) // 2
        if sum(max(floor, middle) for floor in floors) <= total:
            low = middle
        else:
            high = middle
    return low


def _uniform_optimum_box_counts(
    floors: Sequence[int],
    total: int,
    cost: Fraction,
    lower: Sequence[Fraction],
    capacities: Sequence[Fraction],
    remaining: Fraction,
) -> tuple[int, ...]:
    level = _floor_water_level(floors, total)
    base = tuple(max(floor, level) for floor in floors)
    extra = total - sum(base)
    if not extra:
        return base
    tied = [i for i, floor in enumerate(floors) if floor <= level]
    scores = [cost / count for count in base]
    next_score = cost / (level + 1)

    def at_threshold(threshold: Fraction) -> tuple[Fraction, tuple[int, ...]]:
        def penalty(i: int, score: Fraction) -> Fraction:
            return lower[i] * score + capacities[i] * max(
                Fraction(0), score - threshold
            )

        chosen = set(
            sorted(
                tied,
                key=lambda i: penalty(i, scores[i]) - penalty(i, next_score),
                reverse=True,
            )[:extra]
        )
        risk = remaining * threshold + sum(
            penalty(i, next_score if i in chosen else score)
            for i, score in enumerate(scores)
        )
        return risk, tuple(count + (i in chosen) for i, count in enumerate(base))

    return min(at_threshold(t) for t in {*scores, next_score, Fraction(0)})[1]


def _symmetric_floor_counts(floors: Sequence[int], total: int) -> tuple[int, ...]:
    low = _floor_water_level(floors, total)
    counts = [max(floor, low) for floor in floors]
    extra = total - sum(counts)
    for i, floor in enumerate(floors):
        if extra and floor <= low:
            counts[i] += 1
            extra -= 1
    return tuple(counts)


def _minimum_symmetric_floor_counts(
    floors: Sequence[int],
    cost: Fraction,
    lo: Fraction,
    hi: Fraction,
    goal: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    direct = _symmetric_counts(len(floors), cost, lo, hi, goal)
    ordered = sorted(range(len(floors)), key=floors.__getitem__)
    ordered_counts = sorted(direct)
    if all(
        floors[i] <= count for i, count in zip(ordered, ordered_counts, strict=True)
    ):
        if sum(direct) - sum(floors) > allowance:
            return None
        result = list(floors)
        for i, count in zip(ordered, ordered_counts, strict=True):
            result[i] = count
        return tuple(result)

    def meets(total: int) -> bool:
        scores = [cost / count for count in _symmetric_floor_counts(floors, total)]
        risk = _box_risk(
            scores, (lo,) * len(floors), (hi - lo,) * len(floors), 1 - lo * len(floors)
        )
        return risk <= goal

    lower = sum(floors)
    equal = ceil(cost / goal)
    upper = min(lower + allowance, sum(max(floor, equal) for floor in floors))
    if not meets(upper):
        return None
    while lower < upper:
        middle = (lower + upper) // 2
        if meets(middle):
            upper = middle
        else:
            lower = middle + 1
    return _symmetric_floor_counts(floors, lower)


def _tighten_box_weights(
    minimum: Sequence[Fraction], maximum: Sequence[Fraction]
) -> tuple[tuple[Fraction, ...], tuple[Fraction, ...]]:
    """Find attainable endpoints under the unit-sum constraint."""
    lo_total, hi_total = sum(minimum, Fraction(0)), sum(maximum, Fraction(0))
    tightened_minimum = tuple(
        max(lo, 1 - hi_total + hi) for lo, hi in zip(minimum, maximum, strict=True)
    )
    tightened_maximum = tuple(
        min(hi, 1 - lo_total + lo) for lo, hi in zip(minimum, maximum, strict=True)
    )
    return tightened_minimum, tightened_maximum


def minimum_box_weight_counts(
    coefficients: Sequence[Fraction | int],
    floors: Sequence[int],
    lower: Sequence[Fraction | int],
    upper: Sequence[Fraction | int],
    target: Fraction | int,
    allowance: int,
) -> tuple[int, ...] | None:
    """Minimize total rows with at most an allowance above the floors.

    The robust risk is the maximum of sum(w[i]*coefficients[i]/n[i])
    over weights in the specified intervals that sum to one.
    """
    if not floors or not (len(coefficients) == len(floors) == len(lower) == len(upper)):
        raise ValueError(
            "Provide equal nonempty coefficient, floor, and weight bound sequences."
        )
    if (
        any(type(floor) is not int or floor < 1 for floor in floors)
        or type(allowance) is not int
        or allowance < 0
    ):
        raise ValueError("Floors must be positive and the allowance nonnegative.")
    costs = tuple(map(_rational, coefficients))
    minimum = tuple(map(_rational, lower))
    maximum = tuple(map(_rational, upper))
    goal = _rational(target)
    if any(cost < 0 for cost in costs) or goal < 0:
        raise ValueError("Coefficients and target must be nonnegative.")
    if any(
        not 0 <= lo <= hi <= 1 for lo, hi in zip(minimum, maximum, strict=True)
    ) or not sum(minimum) <= 1 <= sum(maximum):
        raise ValueError("Weight bounds must admit a probability vector.")

    minimum, maximum = _tighten_box_weights(minimum, maximum)
    capacities = [hi - lo for lo, hi in zip(minimum, maximum, strict=True)]
    remaining = 1 - sum(minimum, Fraction())
    floor_scores = [cost / floor for cost, floor in zip(costs, floors, strict=True)]
    if _box_risk(floor_scores, minimum, capacities, remaining) <= goal:
        return tuple(floors)
    if not goal or not allowance:
        return None
    required = tuple(
        max(floor, ceil(cost * cap / goal))
        for cost, floor, cap in zip(costs, floors, maximum, strict=True)
    )
    forced = sum(required) - sum(floors)
    if forced > allowance:
        return None
    if forced:
        floors = required
        allowance -= forced
        floor_scores = [cost / floor for cost, floor in zip(costs, floors, strict=True)]
        if _box_risk(floor_scores, minimum, capacities, remaining) <= goal:
            return tuple(floors)
        if not allowance:
            return None
    optimistic_scores = [
        cost / (floor + allowance) for cost, floor in zip(costs, floors, strict=True)
    ]
    if _box_risk(optimistic_scores, minimum, capacities, remaining) > goal:
        return None
    active = [
        i
        for i, (cost, cap) in enumerate(zip(costs, maximum, strict=True))
        if cost and cap
    ]
    if len(active) < len(floors):
        mass = min(
            sum(maximum[i] for i in active), remaining + sum(minimum[i] for i in active)
        )
        local = minimum_box_weight_counts(
            [costs[i] * mass for i in active],
            [floors[i] for i in active],
            [minimum[i] / mass for i in active],
            [min(Fraction(1), maximum[i] / mass) for i in active],
            goal,
            allowance,
        )
        if local is None:
            return None
        counts = list(floors)
        for i, count in zip(active, local, strict=True):
            counts[i] = count
        return tuple(counts)
    if not remaining or sum(maximum) == 1:
        fixed = minimum if not remaining else maximum
        return _minimum_fixed_box_counts(costs, floors, fixed, goal, allowance)
    if remaining == 1 and all(cap in (0, 1) for cap in maximum):
        direct = tuple(
            max(floor, ceil(cost / goal)) if cap else floor
            for cost, floor, cap in zip(costs, floors, maximum, strict=True)
        )
        return direct if sum(direct) - sum(floors) <= allowance else None
    size = len(floors)
    equal_costs = costs.count(costs[0]) == size
    symmetric = (
        equal_costs and minimum.count(minimum[0]) == maximum.count(maximum[0]) == size
    )
    if equal_costs:
        uniform = Fraction(1, size)
        lower_total = max(
            sum(floors),
            _uniform_complement_count_bound(minimum, maximum, costs[0], floors, goal),
        )
        admit_uniform = all(
            lo <= uniform <= hi for lo, hi in zip(minimum, maximum, strict=True)
        )
        if admit_uniform:
            symmetric_counts = (
                _minimum_fixed_box_counts(
                    costs, floors, (uniform,) * size, goal, allowance
                )
                if symmetric
                else _minimum_symmetric_floor_counts(
                    floors, costs[0], max(minimum), min(maximum), goal, allowance
                )
            )
            if symmetric_counts is None:
                return None
            lower_total = max(lower_total, sum(symmetric_counts))
        if lower_total > sum(floors) + allowance:
            return None
        balanced = _floor_respecting_balanced_counts(
            minimum, maximum, costs[0], floors, lower_total
        )
        if balanced is not None and balanced[1] <= goal:
            return balanced[0]
        base, raised = divmod(lower_total, size)
        uniform_risk = costs[0] * (
            Fraction(size - raised, size * base) + Fraction(raised, size * (base + 1))
        )
        if admit_uniform and uniform_risk == goal:
            lower_total += 1
            if lower_total > sum(floors) + allowance:
                return None
            balanced = _floor_respecting_balanced_counts(
                minimum, maximum, costs[0], floors, lower_total
            )
            if balanced is not None and balanced[1] <= goal:
                return balanced[0]
        if admit_uniform:
            floor_witness = _uniform_optimum_box_counts(
                floors, lower_total, costs[0], minimum, capacities, remaining
            )
            scores = [
                cost / count for cost, count in zip(costs, floor_witness, strict=True)
            ]
            if _box_risk(scores, minimum, capacities, remaining) <= goal:
                return floor_witness
    if symmetric:
        return _minimum_symmetric_floor_counts(
            floors, costs[0], minimum[0], maximum[0], goal, allowance
        )
    if not equal_costs:
        mass = sum(costs, Fraction(0))
        proportional = tuple(cost / mass for cost in costs)
        if all(
            lo <= weight <= hi
            for lo, weight, hi in zip(minimum, proportional, maximum, strict=True)
        ):
            if mass > goal * (sum(floors) + allowance):
                return None
            witness = _minimum_fixed_box_counts(
                costs, floors, proportional, goal, allowance
            )
            if witness is None:
                return None
            scores = [cost / count for cost, count in zip(costs, witness, strict=True)]
            if _box_risk(scores, minimum, capacities, remaining) <= goal:
                return witness
    if size == 2:
        endpoints = [
            (costs[0] * weight, costs[1] * (1 - weight))
            for weight in (minimum[0], maximum[0])
        ]
        direct = minimum_two_face_robust_counts(endpoints, (floors[0], floors[1]), goal)
        return direct if sum(direct) - sum(floors) <= allowance else None
    uniform_count = ceil(max(costs) / goal)
    allowance = min(allowance, sum(max(0, uniform_count - floor) for floor in floors))

    def score(i: int, count: int) -> Fraction:
        return costs[i] / count

    for limit in _allowance_limits(allowance):
        thresholds = {Fraction(0)}
        thresholds.update(
            coefficient / count
            for coefficient, floor, capacity in zip(
                costs, floors, capacities, strict=True
            )
            if coefficient and capacity
            for count in range(floor, floor + limit + 1)
        )
        best = _minimum_score_budget(
            score,
            floors,
            sorted(thresholds),
            minimum,
            capacities,
            remaining,
            goal,
            limit,
        )
        if best is not None:
            return best
    return None
