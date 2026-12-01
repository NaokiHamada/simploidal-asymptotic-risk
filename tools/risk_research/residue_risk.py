"""Leading finite-design risk coefficients conditioned on the budget residue."""

from collections import Counter
from collections.abc import Sequence
from fractions import Fraction
from itertools import accumulate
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


def _append_zero_block(previous: list[int | None], row: list[int | None], size: int, floor: int) -> None:
    """Sweep the residue cycles for one constant-count zero block."""
    divisor = len(previous)
    base = size * floor
    cycles = gcd(divisor, size)
    period = divisor // cycles
    for first in range(cycles):
        residue = first
        best = None
        for visit in range(2 * period):
            if best is not None:
                best += size
            cost = previous[residue]
            if cost is not None and (best is None or cost < best):
                best = cost
            if visit >= period and best is not None:
                destination = (residue + base) % divisor
                candidate = best + base
                incumbent = row[destination]
                if incumbent is None or candidate < incumbent:
                    row[destination] = candidate
            residue = (residue + size) % divisor


def _zero_prefix_budgets(
    floors: list[int], divisor: int, limit: int, budget: int
) -> list[list[int | None]]:
    """Return minimum budgets at the prescribed residue by prefix and group cap."""
    size = len(floors)
    residue = budget % divisor
    previous: list[list[int | None]] = [[None] * divisor for _ in range(size + 1)]
    previous[0][0] = 0
    best = [[entry[residue] for entry in previous]]
    for groups in range(1, min(size, limit) + 1):
        row: list[list[int | None]] = [[None] * divisor for _ in range(size + 1)]
        best_layer = best[-1].copy()
        reachable = [start for start, costs in enumerate(previous) if any(cost is not None for cost in costs)]
        for end in range(groups, size + 1):
            for start in reachable:
                if start >= end:
                    break
                _append_zero_block(previous[start], row[end], end - start, floors[end - 1])
            candidate = row[end][residue]
            incumbent = best_layer[end]
            if candidate is not None and (incumbent is None or candidate < incumbent):
                best_layer[end] = candidate
        previous = row
        best.append(best_layer)
    return best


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


def _mixed_risk_terms(
    ordered: list[tuple[Fraction, int]], limit: int, budget: int, max_bits: int
) -> tuple[tuple[Fraction, ...], int] | None:
    floors = [floor for cost, floor in ordered if not cost]
    zero_size = len(floors)
    size = len(ordered)
    prefix = list(accumulate((cost for cost, _ in ordered), initial=Fraction(0)))

    previous: list[dict[int, tuple[Fraction, ...]]] = [{} for _ in range(size + 1)]
    previous[size][0] = ()
    best: tuple[Fraction, ...] | None = None
    leading: dict[tuple[int, int], tuple[int, tuple[Fraction, ...]]] = {}
    for groups in range(1, min(limit, size - zero_size) + 1):
        row: list[dict[int, tuple[Fraction, ...]]] = [{} for _ in previous]
        available = limit - groups
        for start in range(size - groups + 1 if available else 1):
            for end in range(max(start, zero_size) + 1, size + 1):
                if not previous[end]:
                    continue
                length = end - start
                term = length * (prefix[end] - prefix[start])
                for divisor, tail in previous[end].items():
                    common = gcd(length, divisor)
                    # With room for two prefix groups, one can have size one.
                    if (not start or available == 1) and budget % gcd(common, start):
                        continue
                    candidate = (term, *tail)
                    incumbent = row[start].get(common)
                    if incumbent is None or _radical_order(candidate, incumbent, max_bits) < 0:
                        row[start][common] = candidate
            if start <= zero_size:
                for divisor, terms in row[start].items():
                    order = -1 if best is None else _radical_order(terms, best, max_bits)
                    if order < 0:
                        leading.clear()
                        best = terms
                    if order <= 0:
                        key = (start, divisor)
                        current = leading.get(key)
                        if current is None or available > current[0]:
                            leading[key] = available, terms
        previous = row
    return _best_zero_reservation(floors, leading, budget)


def _best_zero_reservation(
    floors: list[int],
    leading: dict[tuple[int, int], tuple[int, tuple[Fraction, ...]]],
    budget: int,
) -> tuple[tuple[Fraction, ...], int] | None:
    """Compare minimal zero budgets only among compatible leading minimizers."""
    required: dict[int, tuple[int, int]] = {}
    for (start, divisor), (available, _) in leading.items():
        if start > 1 and available > 1:
            largest_start, largest_limit = required.get(divisor, (0, 0))
            required[divisor] = max(start, largest_start), max(available, largest_limit)
    tables = {
        divisor: _zero_prefix_budgets(floors[:start], divisor, available, budget)
        for divisor, (start, available) in required.items()
    }
    best: tuple[tuple[Fraction, ...], int] | None = None
    for (start, divisor), (available, terms) in leading.items():
        if not start:
            zero_budget = 0
        elif start == 1 or available == 1:
            base = start * floors[start - 1]
            common = gcd(start, divisor)
            remainder = (budget - base) % divisor
            period = divisor // common
            offset = (remainder // common) * pow(start // common, -1, period) % period
            zero_budget = base + start * offset
        else:
            layers = tables[divisor]
            value = layers[min(available, len(layers) - 1)][start]
            assert value is not None
            zero_budget = value
        if best is None or zero_budget < best[1]:
            best = terms, zero_budget
    return best


def nonnegative_residue_risk_terms(
    coefficients: Sequence[Fraction],
    floors: Sequence[int],
    max_distinct_counts: int,
    budget: int,
    *,
    max_bits: int = 4096,
) -> tuple[tuple[Fraction, ...], int] | None:
    """Optimize the first two asymptotic terms over interval partitions.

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

    return _mixed_risk_terms(sorted(zip(coefficients, floors, strict=True)), max_distinct_counts, budget, max_bits)
