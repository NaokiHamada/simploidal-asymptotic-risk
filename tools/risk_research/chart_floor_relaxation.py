"""Select candidate chart weights from a continuous row-budget relaxation."""

from collections.abc import Sequence
from fractions import Fraction
from math import isfinite, sqrt


def _continuous_chart_scores(
    costs: Sequence[Sequence[float]],
    minima: Sequence[Sequence[float]],
    weights: Sequence[float],
    total: float,
) -> list[float]:
    faces = [
        (j, cost, floor, sqrt(cost * max(0.0, weight)))
        for j, (group, floors, weight) in enumerate(
            zip(costs, minima, weights, strict=True)
        )
        for cost, floor in zip(group, floors, strict=True)
    ]
    remaining = total - sum(floor for _, _, floor, root in faces if not root)
    active = [index for index, (_, _, _, root) in enumerate(faces) if root]
    level = 0.0
    while active:
        level = remaining / sum(faces[index][3] for index in active)
        keep = [index for index in active if level * faces[index][3] >= faces[index][2]]
        if len(keep) == len(active):
            break
        remaining -= sum(
            faces[index][2]
            for index in active
            if level * faces[index][3] < faces[index][2]
        )
        active = keep
    scores = [0.0] * len(weights)
    for chart, cost, floor, root in faces:
        scores[chart] += cost / max(floor, level * root)
    return scores


def _refine_continuous_weights(
    costs: Sequence[Sequence[float]],
    floors: Sequence[Sequence[float]],
    weights: list[float],
    lower: Sequence[float],
    upper: Sequence[float],
    total: float,
) -> list[float]:
    for _ in range(24 * len(weights)):
        scores = _continuous_chart_scores(costs, floors, weights, total)
        high = max(
            (i for i, w in enumerate(weights) if w < upper[i] - 1e-15),
            key=scores.__getitem__,
            default=None,
        )
        low = min(
            (i for i, w in enumerate(weights) if w > lower[i] + 1e-15),
            key=scores.__getitem__,
            default=None,
        )
        if (
            high is None
            or low is None
            or scores[high] - scores[low] <= 1e-13 * max(1.0, scores[high])
        ):
            return scores
        first, second = weights[high], weights[low]
        left, right = 0.0, min(upper[high] - first, second - lower[low])
        for _ in range(45):
            middle = (left + right) / 2
            weights[high], weights[low] = first + middle, second - middle
            evaluated = _continuous_chart_scores(costs, floors, weights, total)
            if evaluated[high] > evaluated[low]:
                left = middle
            else:
                right = middle
        weights[high], weights[low] = first + left, second - left
    return _continuous_chart_scores(costs, floors, weights, total)


def _worst_continuous_risk(
    scores: Sequence[float], lower: Sequence[float], upper: Sequence[float]
) -> float:
    remaining = max(0.0, 1.0 - sum(lower))
    risk = sum(w * value for w, value in zip(lower, scores, strict=True))
    for i in sorted(range(len(scores)), key=scores.__getitem__, reverse=True):
        added = min(remaining, upper[i] - lower[i])
        risk += added * scores[i]
        remaining -= added
        if remaining <= 0:
            break
    return risk


def relaxed_floor_chart_weights(
    groups: Sequence[Sequence[Fraction]],
    floors: Sequence[Sequence[int]],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    initial: Sequence[Fraction],
    target: Fraction,
    minimum_total: int,
    maximum_total: int,
) -> tuple[Fraction, ...] | None:
    """Select an admissible rational trial profile. Estimates supply no budget certificate."""
    if minimum_total > maximum_total:
        return None
    scale = max(max(group) for group in groups)
    target_scale = target * maximum_total / scale
    try:
        goal = float(target_scale)
    except OverflowError:
        return None
    costs = [[float(cost / scale) for cost in row] for row in groups]
    minima = [
        [float(Fraction(floor, maximum_total)) for floor in row] for row in floors
    ]
    if (
        not isfinite(goal)
        or not goal
        or any(value < 1e-280 for row in costs + minima for value in row)
    ):
        return None
    weights = list(map(float, initial))
    low, high = list(map(float, lower)), list(map(float, upper))
    first, last = float(Fraction(minimum_total, maximum_total)), 1.0
    for _ in range(55):
        total = (first + last) / 2
        if total in (first, last):
            break
        scores = _refine_continuous_weights(costs, minima, weights, low, high, total)
        if _worst_continuous_risk(scores, low, high) > goal:
            first = total
        else:
            last = total

    exact = [
        min(hi, max(lo, Fraction(w).limit_denominator(1 << 52)))
        for w, lo, hi in zip(weights, lower, upper, strict=True)
    ]
    difference = 1 - sum(exact, Fraction(0))
    for i, (lo, hi) in enumerate(zip(lower, upper, strict=True)):
        step = min(hi - exact[i], max(lo - exact[i], difference))
        exact[i] += step
        difference -= step
        if not difference:
            return tuple(exact)
    return None
