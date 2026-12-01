"""Leading finite-design risk coefficients conditioned on the budget residue."""

from collections import Counter
from collections.abc import Sequence
from fractions import Fraction
from heapq import heappop, heappush
from itertools import accumulate, combinations, pairwise
from math import gcd

from tools.risk_research.minimum_count_budget import _validate_budget_floors
from tools.risk_research.penalized_pooling import _radical_order


def residue_leading_risk_terms(
    coefficients: Sequence[Fraction],
    max_distinct_counts: int,
    budget_residue: int,
    *,
    max_bits: int = 4096,
) -> tuple[Fraction, ...] | None:
    """Return radicands whose summed square roots squared give the leading risk.

    Return None if every budget in the residue class is infeasible. Positive
    rational coefficients are required. If comparisons cannot be certified
    within the given precision limit, raise ArithmeticError.
    """
    if not coefficients or any(not isinstance(cost, Fraction) or cost <= 0 for cost in coefficients):
        raise ValueError("coefficients must be a nonempty sequence of positive fractions")
    if type(max_distinct_counts) is not int or max_distinct_counts < 1:
        raise ValueError("max_distinct_counts must be a positive integer")
    if type(budget_residue) is not int or not 0 <= budget_residue < len(coefficients):
        raise ValueError("budget_residue must be an integer from zero through the face count minus one")
    if type(max_bits) is not int or max_bits < 1:
        raise ValueError("max_bits must be a positive integer")
    size = len(coefficients)
    costs = sorted(coefficients)
    if max_distinct_counts >= size:
        return tuple(costs)
    prefix = list(accumulate(costs, initial=Fraction(0)))
    previous: list[dict[int, tuple[Fraction, ...]]] = [{} for _ in range(size + 1)]
    previous[0][0] = ()
    best = None
    for groups in range(1, max_distinct_counts + 1):
        row: list[dict[int, tuple[Fraction, ...]]] = [{} for _ in previous]
        first_end = size if groups == max_distinct_counts else groups
        for end in range(first_end, size + 1):
            tail = size - end
            for start in range(groups - 1, end):
                if not previous[start]:
                    continue
                length = end - start
                term = length * (prefix[end] - prefix[start])
                for divisor, terms in previous[start].items():
                    common = gcd(divisor, length)
                    # Two available suffix groups can always include a singleton.
                    if (not tail or groups + 1 == max_distinct_counts) and budget_residue % gcd(common, tail):
                        continue
                    candidate = (*terms, term)
                    incumbent = row[end].get(common)
                    if incumbent is None or _radical_order(candidate, incumbent, max_bits) < 0:
                        row[end][common] = candidate
        for candidate in row[size].values():
            if best is None or _radical_order(candidate, best, max_bits) < 0:
                best = candidate
        previous = row
    return best


def _least_zero_budget(groups: list[tuple[int, int]], divisor: int, budget: int) -> int | None:
    """Find the least weighted zero-group count in the required residue."""
    baseline = sum(size * floor for size, floor in groups)
    target = (budget - baseline) % divisor
    steps = {size for size, _ in groups}
    distance: list[int | None] = [0] + [None] * (divisor - 1)
    queue = [(0, 0)]
    while queue:
        cost, residue = heappop(queue)
        if residue == target:
            return baseline + cost
        if distance[residue] != cost:
            continue
        for step in steps:
            update = (residue + step) % divisor
            candidate = cost + step
            incumbent = distance[update]
            if incumbent is None or candidate < incumbent:
                distance[update] = candidate
                heappush(queue, (candidate, update))
    return None


def _unrestricted_zero_terms(
    coefficients: Sequence[Fraction], floors: Sequence[int], limit: int, budget: int
) -> tuple[tuple[Fraction, ...], int] | None:
    """Certify both lower bounds by groups of equal coefficients or zero floors."""
    zero_floors = [floor for cost, floor in zip(coefficients, floors, strict=True) if not cost]
    baseline = sum(zero_floors)
    positive = Counter(cost for cost in coefficients if cost)
    group_count = len(set(zero_floors)) + len(positive)
    if group_count > limit:
        return None
    if (budget - baseline) % gcd(*positive.values()) == 0:
        return tuple(cost * size**2 for cost, size in sorted(positive.items())), baseline
    if group_count == limit:
        return None
    # One singleton makes the positive group sizes coprime.
    split = min(positive)
    positive[split] -= 1
    return (split, *(cost * size**2 for cost, size in sorted(positive.items()))), baseline


def nonnegative_residue_risk_terms(
    coefficients: Sequence[Fraction],
    floors: Sequence[int],
    max_distinct_counts: int,
    budget: int,
    *,
    max_bits: int = 4096,
) -> tuple[tuple[Fraction, ...], int] | None:
    """Enumerate interval partitions to find the first two asymptotic terms.

    The result contains radicands for the leading constant and the smallest
    zero-group budget among leading minimizers. Only residues of the budget
    are relevant. Return None if the residue is infeasible. For an identically
    zero objective, both terms are represented by an empty sum and zero.
    """
    _validate_budget_floors(floors, max_distinct_counts)
    if len(coefficients) != len(floors) or any(not isinstance(cost, Fraction) or cost < 0 for cost in coefficients):
        raise ValueError("coefficients must supply one nonnegative fraction per floor")
    if type(budget) is not int or budget < 0:
        raise ValueError("budget must be a nonnegative integer")
    if type(max_bits) is not int or max_bits < 1:
        raise ValueError("max_bits must be a positive integer")
    size = len(floors)
    if not any(coefficients):
        return None if max_distinct_counts == 1 and budget % size != 0 else ((), 0)
    if max_distinct_counts >= size:
        return tuple(sorted(cost for cost in coefficients if cost)), sum(
            floor for cost, floor in zip(coefficients, floors, strict=True) if not cost
        )
    if all(coefficients):
        terms = residue_leading_risk_terms(coefficients, max_distinct_counts, budget % size, max_bits=max_bits)
        return None if terms is None else (terms, 0)
    unrestricted = _unrestricted_zero_terms(coefficients, floors, max_distinct_counts, budget)
    if unrestricted is not None:
        return unrestricted

    ordered = sorted(zip(coefficients, floors, strict=True))
    prefix = list(accumulate((cost for cost, _ in ordered), initial=Fraction(0)))
    best: tuple[tuple[Fraction, ...], int] | None = None
    for cuts in range(min(size, max_distinct_counts)):
        for internal in combinations(range(1, size), cuts):
            zero = []
            terms_list = []
            divisor = 0
            for start, end in pairwise((0, *internal, size)):
                cost = prefix[end] - prefix[start]
                length = end - start
                if cost:
                    terms_list.append(length * cost)
                    divisor = gcd(divisor, length)
                else:
                    zero.append((length, ordered[end - 1][1]))
            zero_budget = _least_zero_budget(zero, divisor, budget)
            if zero_budget is None:
                continue
            terms = tuple(terms_list)
            order = -1 if best is None else _radical_order(terms, best[0], max_bits)
            if order < 0 or (order == 0 and best is not None and zero_budget < best[1]):
                best = terms, zero_budget
    return best
