"""Verify the penalized lower envelope against independent partition enumeration."""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, pairwise
from random import Random

import pytest

from tools.risk_research.comparison import radical_sums_equal
from tools.risk_research.penalized_pooling import (
    _PenalizedCosts,
    _SecantPenalty,
    minimum_trace_partition,
    penalized_trace_partition,
)


def test_exact_penalty_ties_return_both_extreme_counts():
    traces = [(1, Fraction(1)), (1, Fraction(49))]
    assert penalized_trace_partition(traces, Fraction(2), max_bits=1) == ((0, 2),)
    assert penalized_trace_partition(traces, Fraction(2), prefer_more=True, max_bits=1) == ((0, 1), (1, 2))


def test_algebraic_tie_with_a_shared_irrational_prefix():
    traces = [(100, Fraction(1, 50_000_000)), (1, Fraction(1)), (1, Fraction(49))]
    assert penalized_trace_partition(traces, Fraction(2), max_bits=32) == ((0, 1), (1, 3))
    assert penalized_trace_partition(traces, Fraction(2), prefer_more=True, max_bits=32) == ((0, 1), (1, 2), (2, 3))


def test_equal_irrational_costs_choose_an_optimum():
    traces = [(10_000, Fraction(1, 100_000_000)), (5, Fraction(2)), (11, Fraction(8)), (9, Fraction(18))]
    result = penalized_trace_partition(traces, Fraction(2), max_bits=32)
    assert result in {((0, 1), (1, 2), (2, 4)), ((0, 1), (1, 3), (3, 4))}


def test_penalty_can_support_three_group_counts():
    traces = [(100, Fraction(1)), (100, Fraction(49)), (1, Fraction(10_000)), (1, Fraction(490_000))]
    assert penalized_trace_partition(traces, Fraction(200)) == ((0, 2), (2, 4))
    assert penalized_trace_partition(traces, Fraction(200), prefer_more=True) == ((0, 1), (1, 2), (2, 3), (3, 4))


def test_repeated_ties_compare_only_unshared_prefix_terms(monkeypatch):
    traces = [(10_000, Fraction(1, 50_000_000))] + [
        (1, Fraction(m * m + sign * 2 * m - 1, 6) ** 2)
        for m in range(6, 1920, 12)
        for sign in (-1, 1)
    ]
    terms = []

    def record(left, right):
        terms.append(len(left) + len(right))
        return radical_sums_equal(left, right)

    monkeypatch.setattr("tools.risk_research.penalized_pooling.radical_sums_equal", record)
    partition = penalized_trace_partition(traces, Fraction(2, 3), max_bits=32)
    assert partition == ((0, 1),) + tuple((i, i + 2) for i in range(1, len(traces), 2))
    assert sum(terms) < 20 * len(traces)


def test_rational_prefix_totals_resolve_long_ties(monkeypatch):
    traces = [(1, Fraction(2 * m * m - 1, 6) ** 2) for m in range(2, 322)]

    def exact_fallback(left, right):
        assert len(left) + len(right) < 12
        return radical_sums_equal(left, right)

    monkeypatch.setattr("tools.risk_research.penalized_pooling.radical_sums_equal", exact_fallback)
    partition = penalized_trace_partition(traces, Fraction(1, 3))
    assert partition == tuple((i, i + 2) for i in range(0, len(traces), 2))
    assert penalized_trace_partition(traces, Fraction(1, 3), prefer_more=True) == tuple(
        (i, i + 1) for i in range(len(traces))
    )
    traces.insert(0, (100, Fraction(1, 50_000_000)))
    assert penalized_trace_partition(traces, Fraction(1, 3)) == ((0, 1),) + tuple(
        (i, i + 2) for i in range(1, len(traces), 2)
    )


@pytest.mark.parametrize(("scale", "multiplier", "penalty"), [(2**60, 1, Fraction(1, 3 * 2**60)), (1, 2, Fraction(1, 2))])
def test_prefix_comparisons_handle_tiny_or_irrational_roots(monkeypatch, scale, multiplier, penalty):
    traces = [(1, multiplier * Fraction(2 * m * m - 1, 6 * scale) ** 2) for m in range(2, 322)]
    lengths = []
    original = _PenalizedCosts.difference_terms

    def record(self, new, old, column, *, limit=None):
        terms = original(self, new, old, column, limit=limit)
        if terms is not None:
            lengths.append(sum(map(len, terms)))
        return terms

    monkeypatch.setattr(_PenalizedCosts, "difference_terms", record)
    result = penalized_trace_partition(traces, penalty)
    assert result == tuple((i, i + 2) for i in range(0, len(traces), 2))
    assert sum(lengths) < 20 * len(traces)
    if multiplier == 2:
        lengths.clear()
        traces.insert(0, (100, Fraction(1, 10_000)))
        result = penalized_trace_partition(traces, penalty)
        assert result == ((0, 1),) + tuple((i, i + 2) for i in range(1, len(traces), 2))
        assert sum(lengths) < 20 * len(traces)


def test_large_close_prefixes_refine_cached_bounds_before_rebuilding_paths(monkeypatch):
    traces = [(1, Fraction(2 * m * m - 1, 6) ** 2 - Fraction(1, 2**40)) for m in range(2, 322)]
    lengths = []
    original = _PenalizedCosts.difference_terms

    def record(self, new, old, column, *, limit=None):
        terms = original(self, new, old, column, limit=limit)
        if terms is not None:
            lengths.append(sum(map(len, terms)))
        return terms

    monkeypatch.setattr(_PenalizedCosts, "difference_terms", record)
    result = penalized_trace_partition(traces, Fraction(1, 3) + Fraction(1, 2**16))
    assert result == tuple((i, i + 2) for i in range(0, len(traces), 2))
    assert sum(lengths) < 20 * len(traces)


def test_short_tie_after_a_long_prefix_avoids_refining_the_prefix(monkeypatch):
    size = 1000
    count = 1024 * size**2
    traces = [(count, Fraction(i, 16 * size) ** 2) for i in range(1, size + 1)]
    traces.extend([(count, Fraction(1, 32)), (4, Fraction(1)), (1, Fraction(4)), (1, Fraction(16))])
    largest_refined_prefix = []
    original = _PenalizedCosts.candidate_bounds

    def record(self, row, column, bits):
        bounds = original(self, row, column, bits)
        if bits > self.initial_bits:
            largest_refined_prefix.append(len(self.bounds[bits]))
        return bounds

    monkeypatch.setattr(_PenalizedCosts, "candidate_bounds", record)
    result = penalized_trace_partition(traces, Fraction(1))
    assert result == tuple((i, i + 1) for i in range(size + 2)) + ((size + 2, size + 4),)
    assert max(largest_refined_prefix, default=0) < size


def test_close_unequal_penalties_require_sufficient_precision():
    traces = [(1, Fraction(1)), (1, Fraction(2))]
    penalty = Fraction(1, 32)
    with pytest.raises(ArithmeticError, match="overlap at 1 bits"):
        penalized_trace_partition(traces, penalty, max_bits=1)
    assert penalized_trace_partition(traces, penalty, max_bits=128) == ((0, 1), (1, 2))


def test_strict_enclosures_can_touch_zero():
    traces = [(1, Fraction(1)), (1, Fraction(2))]
    assert penalized_trace_partition(traces, Fraction(1, 2), max_bits=1) == ((0, 2),)


def test_expired_rows_only_compete_at_their_active_columns():
    traces = [(8, Fraction(1, 64)), (7, Fraction(49, 256)), (1, Fraction(625, 256))]
    assert penalized_trace_partition(traces, Fraction(1), max_bits=1) == ((0, 2), (2, 3))


def test_cancel_shared_irrational_prefix_before_strict_comparison():
    traces = [(1000, Fraction(1, 100_000)), (1000, Fraction(9, 1000)), (1, Fraction(1)), (1, Fraction(49))]
    penalty = Fraction(2) - Fraction(1, 2**32)
    assert penalized_trace_partition(traces, penalty, max_bits=32) == ((0, 1), (1, 2), (2, 3), (3, 4))


def test_penalized_envelope_matches_exhaustive_weighted_rational_partitions():
    generator = Random(195)
    with localcontext() as context:
        context.prec = 70
        for _ in range(50):
            size = generator.randint(3, 8)
            values = [Fraction(value, 11) for value in sorted(generator.sample(range(1, 250), size))]
            traces = [(generator.randint(1, 15), value) for value in values]
            penalty = Fraction(generator.randint(0, 100), 7)
            penalty_decimal = Decimal(penalty.numerator) / Decimal(penalty.denominator)
            interval_costs = {}
            for start in range(size):
                for end in range(start + 1, size + 1):
                    entries = traces[start:end]
                    radicand = sum(n for n, _ in entries) * sum((n * t for n, t in entries), Fraction(0))
                    interval_costs[(start, end)] = (Decimal(radicand.numerator) / Decimal(radicand.denominator)).sqrt()
            expected = min(
                sum(interval_costs[part] for part in pairwise((0, *splits, size))) + groups * penalty_decimal
                for groups in range(1, size + 1)
                for splits in combinations(range(1, size), groups - 1)
            )
            partition = penalized_trace_partition(traces, penalty)
            actual = sum(interval_costs[part] for part in partition) + len(partition) * penalty_decimal
            assert actual == expected


def test_relative_budget_includes_the_exact_threshold():
    traces = [(1, Fraction(1)), (1, Fraction(49))]
    assert minimum_trace_partition(traces, Fraction(9, 16)) == ((0, 2),)
    assert minimum_trace_partition(traces, Fraction(9, 16) - Fraction(1, 2**100)) == ((0, 1), (1, 2))


def test_zero_relative_tolerance_separates_distinct_traces_at_any_precision():
    traces = [(1, Fraction(1)), (1, Fraction(1) + Fraction(1, 2**300))]
    assert minimum_trace_partition(traces, Fraction(0), max_bits=1) == ((0, 1), (1, 2))
    assert penalized_trace_partition(traces, Fraction(0), max_bits=1) == ((0, 1), (1, 2))


def test_one_trace_class_is_feasible_without_rounding():
    assert minimum_trace_partition([(1, Fraction(2))], Fraction(1, 100), max_bits=1) == ((0, 1),)


def test_relative_budget_reconstructs_an_intermediate_tied_count():
    traces = [(100, Fraction(1)), (100, Fraction(49)), (1, Fraction(10_000)), (1, Fraction(490_000))]
    expected = {((0, 2), (2, 3), (3, 4)), ((0, 1), (1, 2), (2, 4))}
    assert minimum_trace_partition(traces, Fraction(17, 64)) in expected


def test_minimum_budget_reuses_secant_bounds(monkeypatch):
    traces = [(1, Fraction(i * i)) for i in range(1, 129)]
    calls = []
    original = _SecantPenalty.add_difference

    def record(self, left, right, difference):
        if difference:
            calls.append(difference)
        original(self, left, right, difference)

    monkeypatch.setattr(_SecantPenalty, "add_difference", record)
    partition = minimum_trace_partition(traces, Fraction(1, len(traces) ** 4))
    assert partition == tuple((i, i + 1) for i in range(len(traces)))
    assert len(calls) < len(traces)


@pytest.mark.parametrize("shared_outlier", [False, True])
def test_irrational_secant_ties_reuse_square_class_coefficients(monkeypatch, shared_outlier):
    size = 320
    roots = [Fraction(2 * m * m - 1, 6) for m in range(2, size + 2)]
    traces = [(1, 2 * root**2) for root in roots]
    normalizer = sum(roots)
    if shared_outlier:
        outlier = 10 * size**2
        traces.append((1, Fraction(outlier**2)))
        normalizer += Fraction(7071, 10_000) * outlier
    tolerance = (1 + Fraction(size, 12) / normalizer) ** 2 - 1
    expansions = []
    precisions = []
    original = _SecantPenalty.add_difference
    bounds = _SecantPenalty.difference_bounds

    def record(self, left, right, difference):
        before = len(left) + len(right)
        original(self, left, right, difference)
        expansions.append(len(left) + len(right) - before)

    def record_bounds(self, bits, difference):
        precisions.append(bits)
        return bounds(self, bits, difference)

    monkeypatch.setattr(_SecantPenalty, "add_difference", record)
    monkeypatch.setattr(_SecantPenalty, "difference_bounds", record_bounds)
    result = minimum_trace_partition(traces, tolerance)
    # Each pair increases the unscaled root cost by one third.
    assert len(result) == 3 * size // 4 + shared_outlier
    assert all(right - left <= 2 for left, right in result)
    assert sum(expansions) < 8 * size
    assert max(precisions) <= 256


def test_nearby_but_distinct_secants_need_no_full_square_class_search(monkeypatch):
    primes: list[int] = []
    for value in range(2, 1000):
        if all(value % prime for prime in primes):
            primes.append(value)
    traces = [(1, Fraction(prime)) for prime in primes[:128]]

    def unexpected(*args):
        pytest.fail("the outward bounds resolve the comparisons without a full square-class search")

    monkeypatch.setattr("tools.risk_research.penalized_pooling._radical_difference_classes", unexpected)
    result = minimum_trace_partition(traces, Fraction(1, len(traces) ** 6))
    assert result == tuple((i, i + 1) for i in range(len(traces)))


def test_short_multiclass_ties_resolve_before_the_precision_cap(monkeypatch):
    size = 128
    traces = [
        (2 ** (size - exponent), trace)
        for exponent in range(size)
        for trace in (Fraction(4**exponent), Fraction(9 * 4**exponent, 8))
    ]
    precisions = []
    bounds = _SecantPenalty.difference_bounds

    def record_bounds(self, bits, difference):
        precisions.append(bits)
        return bounds(self, bits, difference)

    monkeypatch.setattr(_SecantPenalty, "difference_bounds", record_bounds)
    result = minimum_trace_partition(traces, Fraction(1, 5000), max_bits=1024)
    assert len(result) == 227
    assert max(precisions) < 1024


def test_minimum_group_budget_matches_exhaustive_partitions():
    generator = Random(781)
    with localcontext() as context:
        context.prec = 70
        for _ in range(50):
            size = generator.randint(3, 8)
            values = [Fraction(value, 11) for value in sorted(generator.sample(range(1, 250), size))]
            traces = [(generator.randint(1, 15), value) for value in values]
            tolerance = Fraction(generator.randint(1, 30), 1000)
            costs = {}
            for start in range(size):
                for end in range(start + 1, size + 1):
                    entries = traces[start:end]
                    radicand = sum(n for n, _ in entries) * sum((n * t for n, t in entries), Fraction(0))
                    costs[(start, end)] = (Decimal(radicand.numerator) / Decimal(radicand.denominator)).sqrt()
            threshold = sum(costs[(i, i + 1)] for i in range(size)) * (
                1 + Decimal(tolerance.numerator) / Decimal(tolerance.denominator)
            ).sqrt()
            for groups in range(1, size + 1):
                optimum = min(
                    sum(costs[part] for part in pairwise((0, *cuts, size)))
                    for cuts in combinations(range(1, size), groups - 1)
                )
                if optimum <= threshold:
                    break
            partition = minimum_trace_partition(traces, tolerance)
            assert len(partition) == groups
            assert sum(costs[part] for part in partition) == optimum
