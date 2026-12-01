"""Exact count-limited allocation when the budget makes the floors inactive."""

from collections import deque
from collections.abc import Callable, Sequence
from fractions import Fraction
from itertools import accumulate, combinations, pairwise
from math import ceil, gcd

from tools.risk_research.minimum_count_budget import _validate_budget_floors
from tools.risk_research.penalized_pooling import _radical_order


def _last_true(lower: int, upper: int, feasible: Callable[[int], bool]) -> int:
    """Find the last true point in a true-to-false search interval."""
    while lower + 1 < upper:
        middle = (lower + upper) // 2
        if feasible(middle):
            lower = middle
        else:
            upper = middle
    return lower


def _balance_rounding(counts: list[int], sizes: tuple[int, ...], budget: int) -> None:
    """Repair the weighted total by a shortest path in a cyclic residue group."""
    divisor = gcd(*sizes)
    remainder = (budget - sum(count * size for count, size in zip(counts, sizes, strict=True))) // divisor
    normalized = tuple(size // divisor for size in sizes)
    modulus = normalized[0]
    target = remainder % modulus
    parent = {0: (0, 0)}
    queue = deque([0])
    while target not in parent:
        residue = queue.popleft()
        for index, step in enumerate(normalized[1:], start=1):
            update = (residue + step) % modulus
            if update not in parent:
                parent[update] = residue, index
                queue.append(update)
    while target:
        target, index = parent[target]
        counts[index] += 1
        remainder -= normalized[index]
    counts[0] += remainder // modulus


def _group_reference(
    sizes: tuple[int, ...],
    costs: tuple[Fraction, ...],
    terms: tuple[Fraction, ...],
    budget: int,
    max_bits: int,
) -> list[int]:
    """Round each relaxed count down and repair the budget."""
    counts = []
    for size, cost in zip(sizes, costs, strict=True):
        numerator = (budget**2 * cost / size,)

        def under_ideal(count: int) -> bool:
            return _radical_order(tuple(count**2 * term for term in terms), numerator, max_bits) <= 0

        counts.append(_last_true(0, budget // size + 1, under_ideal))
    _balance_rounding(counts, sizes, budget)
    return counts


def _group_windows(
    sizes: tuple[int, ...],
    costs: tuple[Fraction, ...],
    terms: tuple[Fraction, ...],
    reference: list[int],
    floor: int,
    budget: int,
    max_bits: int,
) -> list[tuple[int, int]]:
    """Exclude counts with a relaxed lower bound above the reference risk."""
    upper_risk = sum((cost / count for cost, count in zip(costs, reference, strict=True)), Fraction(0))
    windows = []
    for i, (size, cost, center) in enumerate(zip(sizes, costs, reference, strict=True)):
        other = terms[:i] + terms[i + 1 :]

        def competitive(count: int) -> bool:
            allowance = (upper_risk - cost / count) * (budget - size * count)
            return allowance >= 0 and _radical_order(other, (allowance,), max_bits) <= 0

        low = -_last_true(-center, 1 - floor, lambda count: competitive(-count))
        high = _last_true(center, (budget - (sum(sizes) - size) * floor) // size + 1, competitive)
        windows.append((low, high))
    return windows


def _best_window_allocation(
    sizes: tuple[int, ...],
    costs: tuple[Fraction, ...],
    windows: list[tuple[int, int]],
    budget: int,
) -> tuple[Fraction, tuple[int, ...]]:
    slack = budget - sum(size * low for size, (low, _) in zip(sizes, windows, strict=True))
    previous: dict[int, tuple[Fraction, tuple[int, ...]]] = {0: (Fraction(0), ())}
    for size, cost, (low, high) in zip(sizes, costs, windows, strict=True):
        row: dict[int, tuple[Fraction, tuple[int, ...]]] = {}
        for count in range(low, high + 1):
            contribution = size * (count - low)
            cost_here = cost / count
            for spent, (partial, counts) in previous.items():
                new_spent = spent + contribution
                if new_spent <= slack:
                    risk = partial + cost_here
                    incumbent = row.get(new_spent)
                    if incumbent is None or risk < incumbent[0]:
                        row[new_spent] = risk, (*counts, count)
        previous = row
    return previous[slack]


def minimum_large_budget_count_allocation(
    coefficients: Sequence[Fraction],
    minima: Sequence[int],
    max_distinct_counts: int,
    budget: int,
    *,
    max_bits: int = 4096,
) -> tuple[int, ...] | None:
    """Solve a positive-coefficient, count-limited allocation at ample budget.

    The exact algorithm enumerates interval partitions and searches only
    counts competitive with a rounded relaxation. Raise ValueError for
    budgets below the sufficient large-budget bound when two or more
    counts are allowed. Return None for an infeasible one-count budget.
    """
    _validate_budget_floors(minima, max_distinct_counts)
    if len(coefficients) != len(minima) or any(not isinstance(cost, Fraction) or cost <= 0 for cost in coefficients):
        raise ValueError("coefficients must supply one positive fraction per floor")
    if type(budget) is not int or budget < 0:
        raise ValueError("budget must be a nonnegative integer")
    if type(max_bits) is not int or max_bits < 1:
        raise ValueError("max_bits must be a positive integer")
    size = len(minima)
    floor = max(minima)
    equal, residue = divmod(budget, size)
    if max_distinct_counts == 1 or size == 1:
        return None if residue or equal < floor else (equal,) * size

    ratio = sum(coefficients, Fraction(0)) / min(coefficients)
    threshold = max(size * max(floor, 1 + int((floor - 1) * ratio)), ceil((floor + size + 1) * ratio))
    if budget < threshold:
        raise ValueError(f"budget must be at least {threshold} for the large-budget search")
    face_order = sorted(range(size), key=coefficients.__getitem__)
    prefix = list(accumulate((coefficients[i] for i in face_order), initial=Fraction(0)))
    best = (prefix[-1] / equal, (equal,) * size) if not residue else None
    for groups in range(2, min(max_distinct_counts, size) + 1):
        for cuts in combinations(range(1, size), groups - 1):
            blocks = tuple(pairwise((0, *cuts, size)))
            sizes = tuple(end - start for start, end in blocks)
            if budget % gcd(*sizes):
                continue
            costs = tuple(prefix[end] - prefix[start] for start, end in blocks)
            terms = tuple(m * cost for m, cost in zip(sizes, costs, strict=True))
            if best is not None and _radical_order(terms, (budget * best[0],), max_bits) >= 0:
                continue
            reference = _group_reference(sizes, costs, terms, budget, max_bits)
            windows = _group_windows(sizes, costs, terms, reference, floor, budget, max_bits)
            risk, counts = _best_window_allocation(sizes, costs, windows, budget)
            if best is None or risk < best[0]:
                best = risk, tuple(count for count, m in zip(counts, sizes, strict=True) for _ in range(m))
    assert best is not None
    result = [0] * size
    for i, count in zip(face_order, best[1], strict=True):
        result[i] = count
    return tuple(result)
