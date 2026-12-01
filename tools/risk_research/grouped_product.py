"""Certify finite product risk comparisons under additive face grouping."""

from collections import Counter
from collections.abc import Mapping, Sequence
from fractions import Fraction
from math import comb, gcd, lcm, prod

from .comparison import RadicalComparison, _radical_comparison_bounds
from .exact import Case, exact_coefficient
from .label_polynomial import powered_product

Label = tuple[int, ...]
Labels = Sequence[Sequence[Label]]
FaceData = list[tuple[int, Fraction]]


def _scalar_label_product(
    cases: Sequence[Case], labels: Labels, oracles: Mapping[Case, FaceData]
) -> dict[Label, Fraction] | None:
    """Use a coefficient recurrence for repeated scalar labels on a short lattice."""
    rows: Counter[tuple[Case, tuple[int, ...]]] = Counter()
    offset = 0
    for case, row in zip(cases, labels, strict=True):
        minimum = min(label[0] for label in row)
        offset += minimum
        rows[case, tuple(label[0] - minimum for label in row)] += 1
    step = gcd(*(value for _, row in rows for value in row)) or 1
    degrees = {key: max(key[1]) // step for key in rows}
    degree = sum(degrees[key] * multiplicity for key, multiplicity in rows.items())
    label_variation = sum((len(set(row)) - 1) * multiplicity for (_, row), multiplicity in rows.items())
    # For sparse or mostly unrepeated rows, the direct convolution preserves sparsity.
    if not degree or degree < 4 * sum(degrees.values()) or degree > 4 * label_variation:
        return None

    count_powers: Counter[tuple[int, ...]] = Counter()
    trace_powers: Counter[tuple[int, ...]] = Counter()
    scale = 1
    constant_scale = Fraction(1)
    for key, multiplicity in rows.items():
        case, normalized = key
        if not degrees[key]:
            count = sum(count for count, _ in oracles[case])
            trace_sum = sum((trace for _, trace in oracles[case]), Fraction(0))
            constant_scale *= (count * trace_sum) ** multiplicity
            continue
        counts = [0] * (degrees[key] + 1)
        traces = [Fraction(0)] * len(counts)
        for label, (count, trace) in zip(normalized, oracles[case], strict=True):
            exponent = label // step
            counts[exponent] += count
            traces[exponent] += trace
        denominator = lcm(*(value.denominator for value in traces))
        count_powers[tuple(counts)] += multiplicity
        trace_powers[tuple(value.numerator * (denominator // value.denominator) for value in traces)] += multiplicity
        scale *= denominator**multiplicity

    coefficients: dict[Label, Fraction] = {}
    product_counts = powered_product(count_powers)
    product_traces = powered_product(trace_powers)
    for n, (group_count, scaled_trace) in enumerate(zip(product_counts, product_traces, strict=True)):
        if group_count:
            coefficients[(offset + n * step,)] = Fraction(group_count * scaled_trace, scale) * constant_scale
    return coefficients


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

    oracles: dict[Case, FaceData] = {}
    for case, dimensions in zip(cases, active_dimensions, strict=True):
        if case not in oracles:
            data = []
            for m in dimensions:
                count = comb(case.vertices, m + 1)
                coefficient = exact_coefficient(Case(case.vertices, case.degree, m, case.oracle))
                data.append((count, coefficient / count))
            oracles[case] = data

    benchmark = prod(comb(case.vertices + case.degree - 1, case.degree) for case in cases)
    if widths == {1}:
        coefficients = _scalar_label_product(cases, labels, oracles)
        if coefficients is not None:
            return coefficients, benchmark

    groups: dict[Label, tuple[int, Fraction]] = {(0,) * next(iter(widths), 0): (1, Fraction(1))}
    for case, row in zip(cases, labels, strict=True):
        updated: dict[Label, tuple[int, Fraction]] = {}
        for label, (count, trace) in groups.items():
            for part, (factor_count, factor_trace) in zip(row, oracles[case], strict=True):
                key = tuple(x + y for x, y in zip(label, part, strict=True))
                old_count, old_trace = updated.get(key, (0, Fraction(0)))
                updated[key] = old_count + count * factor_count, old_trace + trace * factor_trace
        groups = updated

    return {label: count * trace for label, (count, trace) in groups.items()}, benchmark


def compare_grouped_product(
    factors: Sequence[tuple[int, int]], *, labels: Labels | None = None, oracle: str = "scalar", max_bits: int = 4096
) -> RadicalComparison:
    """Return integer certificate data, or raise if the enclosure permits a tie."""
    coefficients, benchmark = product_group_coefficients(factors, labels=labels, oracle=oracle)
    return _radical_comparison_bounds(tuple(coefficients.values()), benchmark, max_bits=max_bits)
