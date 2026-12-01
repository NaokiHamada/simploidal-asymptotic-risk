"""Leading finite-design risk coefficients conditioned on the budget residue."""

from collections.abc import Sequence
from fractions import Fraction
from itertools import accumulate
from math import gcd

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
