"""Exact count-limited allocation when the budget makes the floors inactive."""

from collections import deque
from collections.abc import Callable, Sequence
from fractions import Fraction
from heapq import heappop, heappush
from itertools import accumulate, combinations, pairwise
from math import ceil, gcd

from tools.risk_research.minimum_count_budget import _validate_budget_floors
from tools.risk_research.penalized_pooling import _radical_order


def _compare_root_sum(terms: tuple[Fraction, ...], squared_target: Fraction, max_bits: int | None) -> int:
    if len(terms) == 2:
        first, second = terms
        remainder = squared_target - first - second
        if remainder < 0:
            return 1
        product = 4 * first * second
        return (product > remainder**2) - (product < remainder**2)
    return _radical_order(terms, (squared_target,), max_bits)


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
    max_bits: int | None,
) -> list[int]:
    """Round each relaxed count down and repair the budget."""
    counts = []
    for size, cost in zip(sizes, costs, strict=True):
        numerator = budget**2 * cost / size

        def under_ideal(count: int) -> bool:
            return _compare_root_sum(terms, numerator / count**2, max_bits) <= 0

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
    max_bits: int | None,
) -> list[tuple[int, int]]:
    """Exclude counts with a relaxed lower bound above the reference risk."""
    upper_risk = sum((cost / count for cost, count in zip(costs, reference, strict=True)), Fraction(0))
    windows = []
    for i, (size, cost, center) in enumerate(zip(sizes, costs, reference, strict=True)):
        other = terms[:i] + terms[i + 1 :]

        def competitive(count: int) -> bool:
            allowance = (upper_risk - cost / count) * (budget - size * count)
            return allowance >= 0 and _compare_root_sum(other, allowance, max_bits) <= 0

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


def _solve_positive_groups(
    sizes: tuple[int, ...],
    costs: tuple[Fraction, ...],
    terms: tuple[Fraction, ...],
    floor: int,
    budget: int,
    max_bits: int | None,
) -> tuple[Fraction, tuple[int, ...]]:
    if len(sizes) == 1:
        count = budget // sizes[0]
        return costs[0] / count, (count,)
    reference = _group_reference(sizes, costs, terms, budget, max_bits)
    windows = _group_windows(sizes, costs, terms, reference, floor, budget, max_bits)
    return _best_window_allocation(sizes, costs, windows, budget)


def minimum_large_budget_count_allocation(
    coefficients: Sequence[Fraction],
    minima: Sequence[int],
    max_distinct_counts: int,
    budget: int,
    *,
    max_bits: int | None = None,
) -> tuple[int, ...] | None:
    """Solve a positive-coefficient, count-limited allocation at ample budget.

    The exact algorithm enumerates interval partitions and searches only
    counts competitive with a rounded relaxation. Raise ValueError for
    budgets below the sufficient large-budget bound when two or more
    counts are allowed. Return None for an infeasible one-count budget.
    Radical comparisons refine their bounds until resolved by default.
    An explicit max_bits limit can cause ArithmeticError.
    """
    _validate_budget_floors(minima, max_distinct_counts)
    if len(coefficients) != len(minima) or any(not isinstance(cost, Fraction) or cost <= 0 for cost in coefficients):
        raise ValueError("coefficients must supply one positive fraction per floor")
    if type(budget) is not int or budget < 0:
        raise ValueError("budget must be a nonnegative integer")
    if max_bits is not None and (type(max_bits) is not int or max_bits < 1):
        raise ValueError("max_bits must be a positive integer or None")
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
            if best is not None and _compare_root_sum(terms, budget * best[0], max_bits) >= 0:
                continue
            risk, counts = _solve_positive_groups(sizes, costs, terms, floor, budget, max_bits)
            if best is None or risk < best[0]:
                best = risk, tuple(count for count, m in zip(counts, sizes, strict=True) for _ in range(m))
    assert best is not None
    result = [0] * size
    for i, count in zip(face_order, best[1], strict=True):
        result[i] = count
    return tuple(result)


def _least_zero_counts(groups: list[tuple[int, int]], divisor: int, budget: int) -> tuple[int, ...] | None:
    """Recover zero-group counts for the least weighted total in a residue."""
    baseline = sum(size * floor for size, floor in groups)
    target = (budget - baseline) % divisor
    steps = {size: index for index, (size, _) in enumerate(groups)}
    distance: list[int | None] = [0] + [None] * (divisor - 1)
    predecessor: dict[int, tuple[int, int]] = {}
    queue = [(0, 0)]
    while queue:
        cost, residue = heappop(queue)
        if residue == target:
            counts = [floor for _, floor in groups]
            while residue:
                residue, index = predecessor[residue]
                counts[index] += 1
            return tuple(counts)
        if distance[residue] != cost:
            continue
        for step, index in steps.items():
            update = (residue + step) % divisor
            candidate = cost + step
            incumbent = distance[update]
            if incumbent is None or candidate < incumbent:
                distance[update] = candidate
                predecessor[update] = residue, index
                heappush(queue, (candidate, update))
    return None



def minimum_nonnegative_large_budget_allocation(
    coefficients: Sequence[Fraction],
    minima: Sequence[int],
    max_distinct_counts: int,
    budget: int,
    *,
    max_bits: int | None = None,
) -> tuple[int, ...] | None:
    """Solve a capped allocation with zero coefficients at ample budget.

    An explicit max_bits limit can cause ArithmeticError when the
    enclosed comparison remains unresolved.
    """
    _validate_budget_floors(minima, max_distinct_counts)
    if len(coefficients) != len(minima) or any(not isinstance(cost, Fraction) or cost < 0 for cost in coefficients):
        raise ValueError("coefficients must supply one nonnegative fraction per floor")
    if type(budget) is not int or budget < 0:
        raise ValueError("budget must be a nonnegative integer")
    if max_bits is not None and (type(max_bits) is not int or max_bits < 1):
        raise ValueError("max_bits must be a positive integer or None")
    if all(coefficients):
        return minimum_large_budget_count_allocation(coefficients, minima, max_distinct_counts, budget, max_bits=max_bits)
    size, floor = len(minima), max(minima)
    equal, residue = divmod(budget, size)
    if max_distinct_counts == 1 or size == 1:
        return None if residue or equal < floor else (equal,) * size
    if not any(coefficients) and equal >= floor:
        return (equal + 1,) * residue + (equal,) * (size - residue)
    if not any(coefficients):
        raise ValueError("budget must allow a balanced allocation for the large-budget search")
    ratio = sum(coefficients, Fraction(0)) / min(cost for cost in coefficients if cost)
    error = size + 1
    threshold = max(
        size * max(floor, 1 + int((floor - 1) * ratio)),
        size * floor + size**2 + ceil(size * ratio * max(floor + error, 2 * size * error**2)),
    )
    if budget < threshold:
        raise ValueError(f"budget must be at least {threshold} for the large-budget search")

    order = sorted(range(size), key=lambda i: (coefficients[i], minima[i]))
    prefix = list(accumulate((coefficients[i] for i in order), initial=Fraction(0)))
    best = (prefix[-1] / equal, (equal,) * size) if not residue else None
    for groups in range(2, min(max_distinct_counts, size) + 1):
        for cuts in combinations(range(1, size), groups - 1):
            blocks = tuple(pairwise((0, *cuts, size)))
            sizes = tuple(end - start for start, end in blocks)
            costs = tuple(prefix[end] - prefix[start] for start, end in blocks)
            zero_groups = sum(not cost for cost in costs)
            zero = [(sizes[i], minima[order[blocks[i][1] - 1]]) for i in range(zero_groups)]
            positive_sizes, positive_costs = sizes[zero_groups:], costs[zero_groups:]
            zero_counts = _least_zero_counts(zero, gcd(*positive_sizes), budget)
            if zero_counts is None:
                continue
            available = budget - sum(rows * m for rows, (m, _) in zip(zero_counts, zero, strict=True))
            terms = tuple(m * cost for m, cost in zip(positive_sizes, positive_costs, strict=True))
            if best is not None and _compare_root_sum(terms, available * best[0], max_bits) >= 0:
                continue
            risk, positive_counts = _solve_positive_groups(positive_sizes, positive_costs, terms, floor, available, max_bits)
            if best is None or risk < best[0]:
                counts = zero_counts + positive_counts
                best = risk, tuple(count for count, m in zip(counts, sizes, strict=True) for _ in range(m))
    assert best is not None
    result = [0] * size
    for i, count in zip(order, best[1], strict=True):
        result[i] = count
    return tuple(result)
