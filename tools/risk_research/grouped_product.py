"""Certify finite product risk comparisons under additive face grouping."""

from collections.abc import Sequence
from fractions import Fraction
from math import comb, prod

from .comparison import RadicalComparison, _radical_comparison_bounds
from .exact import Case, exact_coefficient

Label = tuple[int, ...]
Labels = Sequence[Sequence[Label]]


def product_group_coefficients(
    factors: Sequence[tuple[int, int]], *, labels: Labels | None = None, oracle: str = "scalar"
) -> tuple[dict[Label, Fraction], int]:
    """Return exact coefficients by group label and the all-at-once benchmark.

    Each factor is a pair of vertex count and degree. A label row gives one
    vector per active face dimension, starting at zero. The default label is
    face dimension. Use the Gram oracle for independent checks on small factors.
    """
    cases = [Case(vertices, degree, 0, oracle) for vertices, degree in factors]
    active_dimensions = [range(min(case.vertices, case.degree)) for case in cases]
    if labels is None:
        labels = [tuple((m,) for m in dimensions) for dimensions in active_dimensions]
    if len(labels) != len(cases) or any(
        len(row) != len(dimensions) for row, dimensions in zip(labels, active_dimensions, strict=True)
    ):
        raise ValueError("provide one label per active face dimension of each factor")
    if any(type(value) is not int for row in labels for label in row for value in label):
        raise ValueError("label coordinates must be integers")
    widths = {len(label) for row in labels for label in row}
    if len(widths) > 1:
        raise ValueError("all labels must have the same length")

    groups: dict[Label, tuple[int, Fraction]] = {(0,) * next(iter(widths), 0): (1, Fraction(1))}
    oracles: dict[Case, list[tuple[int, Fraction]]] = {}
    for case, dimensions, row in zip(cases, active_dimensions, labels, strict=True):
        if case not in oracles:
            data = []
            for m in dimensions:
                count = comb(case.vertices, m + 1)
                coefficient = exact_coefficient(Case(case.vertices, case.degree, m, case.oracle))
                data.append((count, coefficient / count))
            oracles[case] = data
        updated: dict[Label, tuple[int, Fraction]] = {}
        for label, (count, trace) in groups.items():
            for part, (factor_count, factor_trace) in zip(row, oracles[case], strict=True):
                key = tuple(x + y for x, y in zip(label, part, strict=True))
                old_count, old_trace = updated.get(key, (0, Fraction(0)))
                updated[key] = old_count + count * factor_count, old_trace + trace * factor_trace
        groups = updated

    benchmark = prod(comb(case.vertices + case.degree - 1, case.degree) for case in cases)
    return {label: count * trace for label, (count, trace) in groups.items()}, benchmark


def compare_grouped_product(
    factors: Sequence[tuple[int, int]], *, labels: Labels | None = None, oracle: str = "scalar", max_bits: int = 4096
) -> RadicalComparison:
    """Return integer certificate data, or raise if the enclosure permits a tie."""
    coefficients, benchmark = product_group_coefficients(factors, labels=labels, oracle=oracle)
    return _radical_comparison_bounds(tuple(coefficients.values()), benchmark, max_bits=max_bits)
