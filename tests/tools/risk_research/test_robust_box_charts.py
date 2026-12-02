"""Check interval-constrained chart budgets against exact enumeration."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from random import Random

import pytest

from tools.risk_research.robust_box_charts import minimum_box_chart_counts


def test_box_chart_counts_match_independent_weight_grid_and_count_enumeration() -> None:
    rng = Random(7751)
    for _ in range(120):
        size = rng.randrange(1, 4)
        minima = tuple(
            tuple(rng.randrange(1, 4) for _ in range(rng.randrange(1, 4)))
            for _ in range(size)
        )
        costs = tuple(
            tuple(Fraction(rng.randrange(9), 4) for _ in group) for group in minima
        )
        caps = [0, *sorted(rng.choices(range(5), k=size - 1)), 4]
        nominal = [b - a for a, b in zip(caps[:-1], caps[1:], strict=True)]
        limits = [(rng.randrange(mass + 1), rng.randrange(mass, 5)) for mass in nominal]
        weight_grid = [
            weights
            for weights in product(*(range(a, b + 1) for a, b in limits))
            if sum(weights) == 4
        ]
        lower = tuple(Fraction(a, 4) for a, _ in limits)
        upper = tuple(Fraction(b, 4) for _, b in limits)
        allowance = rng.randrange(5)
        target = Fraction(rng.randrange(13), 8)

        def robust_risk(counts: tuple[tuple[int, ...], ...]) -> Fraction:
            chart_risks = [
                sum((c / n for c, n in zip(block, rows, strict=True)), Fraction())
                for block, rows in zip(costs, counts, strict=True)
            ]
            return max(
                sum(
                    (
                        Fraction(mass, 4) * risk
                        for mass, risk in zip(weights, chart_risks, strict=True)
                    ),
                    Fraction(),
                )
                for weights in weight_grid
            )

        locations = [
            (j, i) for j, floors in enumerate(minima) for i in range(len(floors))
        ]
        optimum = None
        for extra in range(allowance + 1):
            for increments in combinations_with_replacement(locations, extra):
                added = Counter(increments)
                counts = tuple(
                    tuple(floor + added[j, i] for i, floor in enumerate(floors))
                    for j, floors in enumerate(minima)
                )
                if robust_risk(counts) <= target:
                    optimum = extra
                    break
            if optimum is not None:
                break
        result = minimum_box_chart_counts(
            costs, minima, lower, upper, target, allowance
        )
        if optimum is None:
            assert result is None
        else:
            assert result is not None and robust_risk(result) <= target
            assert sum(map(sum, result)) == sum(map(sum, minima)) + optimum
            assert all(
                n >= p
                for out, floors in zip(result, minima, strict=True)
                for n, p in zip(out, floors, strict=True)
            )


def test_implicit_fixed_chart_weights_need_no_threshold_search(monkeypatch):
    from tools.risk_research import robust_box_charts

    def unexpected_prefix(*args, **kwargs):
        raise AssertionError("Fixed chart weights give a single target profile.")

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", unexpected_prefix)
    n = 10**55
    assert minimum_box_chart_counts(
        ((1,),), ((1,),), (0,), (1,), Fraction(1, n), n - 1
    ) == ((n,),)
    assert minimum_box_chart_counts(
        ((1,), (1,)),
        ((1,), (2,)),
        (Fraction(1, 2), 0),
        (Fraction(1, 2), 1),
        Fraction(1, n),
        2 * n - 3,
    ) == ((n,), (n,))
    assert (
        minimum_box_chart_counts(
            ((1,), (1,)),
            ((1,), (2,)),
            (0, 0),
            (Fraction(1, 2), Fraction(1, 2)),
            Fraction(1, n),
            2 * n - 4,
        )
        is None
    )


def test_permuted_identical_charts_can_invert_huge_balanced_budgets(monkeypatch):
    from tools.risk_research import robust_box_charts

    def unexpected_prefix(*args, **kwargs):
        raise AssertionError("Balanced chart totals bypass score enumeration.")

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", unexpected_prefix)
    n = 10**55
    costs = ((1, 4), (4, 1), (1, 4))
    floors = ((1, 2), (2, 1), (1, 2))
    lower, upper = (0,) * 3, (Fraction(1, 2),) * 3
    goal = Fraction(3, n)
    assert (
        minimum_box_chart_counts(costs, floors, lower, upper, goal, 9 * n - 10) is None
    )
    assert minimum_box_chart_counts(costs, floors, lower, upper, goal, 9 * n - 9) == (
        (n, 2 * n),
        (2 * n, n),
        (n, 2 * n),
    )


def test_unrestricted_box_with_different_charts_separates_targets(monkeypatch):
    from tools.risk_research import robust_box_charts

    def unexpected_prefix(*args, **kwargs):
        raise AssertionError("Unrestricted weights separate the chart target budgets.")

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", unexpected_prefix)
    n = 10**55
    groups = ((1, 4), (2, 8), (12,))
    floors = ((1, 1), (1, 1), (3,))
    lower, upper = (0, 0, 0), (1, 1, 0)
    target = Fraction(3, n)
    assert (
        minimum_box_chart_counts(groups, floors, lower, upper, target, 9 * n - 5)
        is None
    )
    assert minimum_box_chart_counts(
        groups, floors, lower, upper, target, 9 * n - 4
    ) == ((n, 2 * n), (2 * n, 4 * n), (3,))


def test_chart_shortcuts_ignore_excluded_support_and_reuse_point_solver(monkeypatch):
    from tools.risk_research import robust_box_charts

    def unexpected_prefix(*args, **kwargs):
        raise AssertionError("Known reductions give exact chart totals.")

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", unexpected_prefix)
    n = 10**55
    assert minimum_box_chart_counts(
        ((1,), (2,)),
        ((1,), (1,)),
        (0, 0),
        (Fraction(3, 4), Fraction(3, 4)),
        Fraction(1, n),
        3 * n - 2,
    ) == ((n,), (2 * n,))
    assert minimum_box_chart_counts(
        ((1, 4), (10,), (4, 1), (1, 4)),
        ((1, 2), (7,), (2, 1), (1, 2)),
        (0, 0, 0, 0),
        (Fraction(1, 2), 0, Fraction(1, 2), Fraction(1, 2)),
        Fraction(3, n),
        9 * n - 9,
    ) == ((n, 2 * n), (7,), (2 * n, n), (n, 2 * n))


def test_evaluate_optimistic_chart_totals_and_remove_zero_risk_charts(monkeypatch):
    from tools.risk_research import robust_box_charts

    def unexpected_prefix(*args, **kwargs):
        raise AssertionError(
            "The full-allowance bounds or zero-risk projection settle the budget."
        )

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", unexpected_prefix)
    n = 10**55
    upper = (Fraction(3, 4),) * 2
    assert (
        minimum_box_chart_counts(
            ((1, 4), (1, 9)), ((1, 1), (1, 1)), (0, 0), upper, Fraction(1, n), n
        )
        is None
    )
    assert minimum_box_chart_counts(
        ((1, 4), (0,)), ((1, 2), (1,)), (0, 0), upper, Fraction(9, 4 * n), 3 * n - 3
    ) == ((n, 2 * n), (1,))


def test_noncontributing_faces_and_combined_chart_minima_avoid_enumeration(monkeypatch):
    from tools.risk_research import robust_box_charts

    def unexpected_prefix(*args, **kwargs):
        raise AssertionError(
            "The positive support and mandatory totals determine this budget."
        )

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", unexpected_prefix)
    n = 10**55
    caps = (Fraction(3, 4),) * 2
    assert minimum_box_chart_counts(
        ((1, 0), (2,)), ((1, 1), (1,)), (0, 0), caps, Fraction(1, n), 3 * n - 2
    ) == ((n, 1), (2 * n,))
    assert (
        minimum_box_chart_counts(
            ((1, 1), (1, 1)),
            ((1, 1), (1, 1)),
            (0, 0),
            (Fraction(3, 4), Fraction(2, 3)),
            Fraction(1, n),
            4 * n,
        )
        is None
    )


def test_chart_symmetry_uses_tightened_probability_bounds(monkeypatch):
    from tools.risk_research import robust_box_charts

    def unexpected_prefix(*args, **kwargs):
        raise AssertionError("The probability sum implies identical bounds.")

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", unexpected_prefix)
    n = 10**55
    costs, floors = ((1, 4), (1, 4)), ((1, 2), (1, 2))
    lower, upper = (0, Fraction(1, 4)), (Fraction(3, 4),) * 2
    assert minimum_box_chart_counts(
        costs, floors, lower, upper, Fraction(3, n), 6 * n - 6
    ) == ((n, 2 * n), (n, 2 * n))


def test_two_disjoint_chart_totals_can_be_inverted_by_convex_bisection(monkeypatch):
    from tools.risk_research import robust_box_charts

    def unexpected_prefix(*args, **kwargs):
        raise AssertionError("The two endpoint risks give a convex split problem.")

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", unexpected_prefix)
    eighth = Fraction(1, 8)
    costs = ((eighth, eighth, 1), (1,))
    floors = ((1, 1, 1), (1,))
    lower, upper = (0, 0), (Fraction(3, 4),) * 2
    target = Fraction(1, 300)
    result = minimum_box_chart_counts(costs, floors, lower, upper, target, 1500)
    assert result is not None and sum(map(sum, result)) == 1175
    assert minimum_box_chart_counts(costs, floors, lower, upper, target, 1170) is None


def test_coefficient_proportional_weights_certify_heterogeneous_chart_budgets(
    monkeypatch,
):
    from tools.risk_research import robust_box_charts

    def unexpected_prefix(*args, **kwargs):
        raise AssertionError(
            "The proportional chart profile certifies the integer optimum."
        )

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", unexpected_prefix)
    n = 10**55
    costs, floors = ((1, 1), (4, 4), (4, 4)), ((1, 1),) * 3
    lo, hi = (0,) * 3, (Fraction(1, 2),) * 3
    target = Fraction(2, n)
    assert minimum_box_chart_counts(costs, floors, lo, hi, target, 18 * n - 7) is None
    assert minimum_box_chart_counts(costs, floors, lo, hi, target, 18 * n - 6) == (
        (n, n),
        (4 * n, 4 * n),
        (4 * n, 4 * n),
    )


@pytest.mark.parametrize("floor", [1, 2])
def test_two_chart_classes_keep_the_fixed_profile_budget_bound(monkeypatch, floor):
    from tools.risk_research import robust_box_charts

    def unexpected_prefix(*args, **kwargs):
        raise AssertionError("Two balanced classes need no chart-score tables.")

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", unexpected_prefix)
    coefficients, floors = ((1,), (1,), (1, 9)), ((1,), (floor,), (1, 1))
    lower, upper = (0,) * 3, (Fraction(1, 2),) * 3
    target = Fraction(1, 10**9)
    optimum = 14_656_854_250
    minimum_allowance = optimum - sum(map(sum, floors))
    for allowance in (minimum_allowance, 10**11):
        result = minimum_box_chart_counts(
            coefficients, floors, lower, upper, target, allowance
        )
        assert result is not None
        assert sum(map(sum, result)) == optimum
        scores = sorted(
            sum(
                Fraction(cost, count) for cost, count in zip(costs, counts, strict=True)
            )
            for costs, counts in zip(coefficients, result, strict=True)
        )
        assert (scores[-1] + scores[-2]) / 2 <= target
    assert (
        minimum_box_chart_counts(
            coefficients, floors, lower, upper, target, minimum_allowance - 1
        )
        is None
    )


def test_mandatory_ties_preserve_classes_of_permuted_charts(monkeypatch):
    from tools.risk_research import robust_box_charts

    def unexpected_prefix(*args, **kwargs):
        raise AssertionError("Different tie choices preserve the local score sequence.")

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", unexpected_prefix)
    n = 10**9
    ratio = Fraction(n + 2, n)
    costs = ((1, ratio), (ratio, 1), (1, 4))
    floors = ((n, n + 1), (n + 1, n), (1, 1))
    lower, upper = (0,) * 3, (Fraction(1, 2),) * 3
    target = Fraction(1, n)
    optimum = 16_985_281_383
    result = minimum_box_chart_counts(costs, floors, lower, upper, target, 10**11)
    assert result is not None and sum(map(sum, result)) == optimum
    assert (
        minimum_box_chart_counts(
            costs, floors, lower, upper, target, optimum - sum(map(sum, floors)) - 1
        )
        is None
    )


def test_remaining_allowance_can_rule_out_a_box_after_mandatory_rows(monkeypatch):
    from tools.risk_research import robust_box_charts

    def unexpected_prefix(*args, **kwargs):
        raise AssertionError(
            "The optimistic risk after the mandatory rows is too high."
        )

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", unexpected_prefix)
    assert (
        minimum_box_chart_counts(
            ((4, 3), (4, 7), (4, 6)),
            (
                (10_000_001, 11_000_001),
                (13_000_001, 13_000_001),
                (5_000_001, 4_000_001),
            ),
            (0,) * 3,
            (Fraction(1, 2),) * 3,
            Fraction(1, 10**6),
            6_000_000,
        )
        is None
    )


@pytest.mark.parametrize("commensurate", [True, False])
def test_heterogeneous_charts_use_small_score_windows(monkeypatch, commensurate):
    from tools.risk_research import robust_box_charts

    prefix = robust_box_charts._chart_risk_prefix
    widths = []

    def bounded_prefix(costs, floors, allowance):
        widths.append(allowance)
        assert allowance < 128
        return prefix(costs, floors, allowance)

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", bounded_prefix)
    costs: tuple[tuple[int, ...], ...]
    if commensurate:
        costs = ((1,), (1, 1), (1, 1, 1))
        upper, target, cap, optimum = (
            (Fraction(3, 4),) * 3,
            Fraction(10, 10_000_000_001),
            14_000_000_000,
            14_000_000_003,
        )
    else:
        costs = ((7, 9), (9, 2), (3, 7))
        upper, target, cap, optimum = (
            (Fraction(1, 2),) * 3,
            Fraction(1, 10**35),
            200 * 10**35,
            7052494063053779384899592125454976801,
        )
    floors = tuple((1,) * len(group) for group in costs)
    lower = (0,) * 3
    result = minimum_box_chart_counts(costs, floors, lower, upper, target, cap)
    assert result is not None and sum(map(sum, result)) == optimum
    risks = sorted(
        sum(Fraction(c, n) for c, n in zip(g, row, strict=True))
        for g, row in zip(costs, result, strict=True)
    )
    assert upper[0] * risks[-1] + (1 - upper[0]) * risks[-2] <= target
    if commensurate:
        assert widths
    assert (
        minimum_box_chart_counts(
            costs, floors, lower, upper, target, optimum - sum(map(sum, floors)) - 1
        )
        is None
    )


def test_worst_fixed_witness_weights_respect_large_existing_floors(monkeypatch):
    from tools.risk_research import robust_box_charts

    def unexpected_prefix(*args, **kwargs):
        raise AssertionError(
            "An admissible floor-sensitive profile certifies the optimum."
        )

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", unexpected_prefix)
    n = 10**9
    costs, floors = ((1, 1), (4, 4), (9, 9)), ((1, 1), (1, 1), (100 * n, 100 * n))
    lower, upper = (0,) * 3, (Fraction(1, 2),) * 3
    target = Fraction(1, n)
    result = minimum_box_chart_counts(costs, floors, lower, upper, target, 18 * n - 4)
    assert result == ((3 * n, 3 * n), (6 * n, 6 * n), floors[-1])
    assert (
        minimum_box_chart_counts(costs, floors, lower, upper, target, 18 * n - 5)
        is None
    )


def test_floor_sensitive_chart_marginals_certify_heterogeneous_floors(monkeypatch):
    from tools.risk_research import robust_box_charts

    def unexpected_prefix(*args, **kwargs):
        raise AssertionError("Floor-sensitive chart rates give an exact certificate.")

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", unexpected_prefix)
    n = 10**8
    costs, floors = ((1, 1),) * 3, ((3 * n, 1), (1, 1), (5 * n, 1))
    lower, upper = (0,) * 3, (Fraction(3, 4),) * 3
    target = Fraction(1, n)
    optimum = 1_475_000_000
    counts = minimum_box_chart_counts(costs, floors, lower, upper, target, 10 * n)
    assert counts == ((3 * n, 3 * n // 2), (2 * n, 2 * n), (5 * n, 5 * n // 4))
    assert sum(map(sum, counts)) == optimum
    assert (
        minimum_box_chart_counts(
            costs, floors, lower, upper, target, optimum - sum(map(sum, floors)) - 1
        )
        is None
    )


def test_forced_box_weights_preserve_every_exact_score_realization():
    from tools.risk_research.robust_box_charts import _restrict_chart_box_by_risk_ranges
    from tools.risk_research.robust_box_weights import _box_risk

    zero, half = Fraction(0), Fraction(1, 2)
    symmetric_lo, symmetric_hi = (zero,) * 3, (half,) * 3
    assert _restrict_chart_box_by_risk_ranges(
        (Fraction(5), Fraction(2), zero),
        (Fraction(6), Fraction(3), Fraction(1)),
        symmetric_lo,
        symmetric_hi,
    ) == ((half, half, zero), (half, half, zero))

    rng = Random(99157)
    checked = 0
    for _ in range(120):
        score_min = tuple(Fraction(rng.randrange(6)) for _ in range(3))
        score_max = tuple(a + rng.randrange(4) for a in score_min)
        lo = tuple(Fraction(rng.randrange(3), 8) for _ in range(3))
        hi = tuple(Fraction(rng.randrange(3, 9), 8) for _ in range(3))
        restricted_lo, restricted_hi = _restrict_chart_box_by_risk_ranges(
            score_min, score_max, lo, hi
        )
        for score in product(
            *(
                range(int(a), int(b) + 1)
                for a, b in zip(score_min, score_max, strict=True)
            )
        ):
            scores = tuple(map(Fraction, score))
            old = _box_risk(
                scores,
                lo,
                [b - a for a, b in zip(lo, hi, strict=True)],
                1 - sum(lo, Fraction(0)),
            )
            new = _box_risk(
                scores,
                restricted_lo,
                [b - a for a, b in zip(restricted_lo, restricted_hi, strict=True)],
                1 - sum(restricted_lo, Fraction(0)),
            )
            assert old == new
            checked += 1
    assert checked > 1000


def test_feasible_budget_can_prove_a_chart_never_needs_extra_weight(monkeypatch):
    from tools.risk_research import robust_box_charts

    def unexpected_prefix(*args, **kwargs):
        raise AssertionError("Risk ordering leaves two active charts.")

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", unexpected_prefix)
    n = 10**7
    costs = ((10, 7), (5, 1), (5, 8))
    floors = ((1, n // 2), (20 * n, 10 * n), (10 * n, 3 * n))
    lower, upper = (0,) * 3, (Fraction(2, 3),) * 3
    target = Fraction(1, n)
    result = minimum_box_chart_counts(costs, floors, lower, upper, target, 1000 * n)
    optimum = 893_823_112
    assert result is not None and sum(map(sum, result)) == optimum
    assert result[1] == floors[1]
    assert (
        minimum_box_chart_counts(
            costs, floors, lower, upper, target, optimum - sum(map(sum, floors)) - 1
        )
        is None
    )


def test_streamed_chart_thresholds_match_materialized_scores(monkeypatch):
    from tools.risk_research import robust_box_charts

    costs = [(Fraction(a), Fraction(b)) for a, b in ((3, 4), (5, 7), (2, 9))]
    floors = ((1, 2), (2, 2), (2, 3))
    lower, capacities = (Fraction(0),) * 3, (Fraction(1, 2),) * 3
    target, allowance = Fraction(5, 2), 18
    args = (
        costs,
        floors,
        (10, 9, 8),
        lower,
        capacities,
        Fraction(1),
        target,
        allowance,
    )
    solve = robust_box_charts._minimum_at_chart_thresholds
    expected = solve(*args)
    assert expected is not None
    monkeypatch.setattr(robust_box_charts, "_CHART_SCORE_TABLE_LIMIT", 0)
    assert solve(*args) == expected


def test_wide_chart_windows_start_threshold_search_without_eager_tables(monkeypatch):
    from tools.risk_research import robust_box_charts

    class ThresholdSearchStarted(Exception):
        pass

    def reject_tables(*args, **kwargs):
        raise AssertionError("A wide risk window must stream chart scores.")

    def inspect_threshold(
        score, widths, lower, capacities, remaining, threshold, target, allowance
    ):
        assert threshold > 0 and remaining * threshold <= target
        assert score(0, 0) > score(0, 1) > 0
        assert allowance > 10**8
        raise ThresholdSearchStarted

    monkeypatch.setattr(robust_box_charts, "_chart_risk_prefix", reject_tables)
    monkeypatch.setattr(
        robust_box_charts, "_minimum_chart_threshold_by_prefixes", inspect_threshold
    )
    monkeypatch.setattr(
        robust_box_charts, "floor_chart_weight_trials", lambda *args: iter(())
    )
    n = 10**10
    with pytest.raises(ThresholdSearchStarted):
        minimum_box_chart_counts(
            ((1, 1),) * 3,
            ((4 * n, 1), (5 * n, 1), (n, 1)),
            (Fraction(1, 5),) * 3,
            (Fraction(1, 2),) * 3,
            Fraction(1, n),
            10 * n,
        )


@pytest.mark.parametrize(
    "n, optimum", [(10**10, 155_703_858_327), (10**14, 1_557_038_583_260_388)]
)
def test_continuous_floor_weights_certify_a_large_asymmetric_chart_budget(
    monkeypatch, n, optimum
):
    from tools.risk_research import robust_box_charts

    def unexpected_thresholds(*args, **kwargs):
        raise AssertionError(
            "The rounded weight profile certifies the integer optimum."
        )

    monkeypatch.setattr(
        robust_box_charts, "_minimum_at_chart_thresholds", unexpected_thresholds
    )
    costs, floors = ((1, 1),) * 3, ((4 * n, 1), (5 * n, 1), (n, 1))
    lower, upper = (Fraction(1, 5),) * 3, (Fraction(1, 2),) * 3
    target = Fraction(1, n)
    counts = minimum_box_chart_counts(costs, floors, lower, upper, target, 10 * n)
    assert counts is not None and sum(map(sum, counts)) == optimum
    scores = sorted(sum(Fraction(1, count) for count in row) for row in counts)
    assert scores[0] / 5 + 3 * scores[1] / 10 + scores[2] / 2 <= target
    assert (
        minimum_box_chart_counts(
            costs, floors, lower, upper, target, optimum - sum(map(sum, floors)) - 1
        )
        is None
    )


def test_batched_threshold_solver_uses_rank_search_for_billions_of_rows():
    from tools.risk_research.robust_box_charts import (
        _minimum_chart_threshold_by_prefixes,
    )

    evaluated = 0

    def score(chart: int, extra: int) -> Fraction:
        nonlocal evaluated
        evaluated += 1
        assert evaluated <= 20_000
        return Fraction(1, extra + 1)

    n = 10**12
    widths = (n,) * 3
    low, caps = (Fraction(0),) * 3, (Fraction(1),) * 3
    args = (score, widths, low, caps, Fraction(1), Fraction(0), Fraction(3, n + 1))
    assert _minimum_chart_threshold_by_prefixes(*args, 3 * n) == (n, n, n)
    assert _minimum_chart_threshold_by_prefixes(*args, 3 * n - 1) is None


def test_cached_scores_use_the_batched_chart_budget_solver(monkeypatch):
    from tools.risk_research import robust_box_charts

    def unexpected_heap(*args, **kwargs):
        raise AssertionError(
            "A large allowance uses batched marginals even for a cached score table."
        )

    def unexpected_stream(*args, **kwargs):
        raise AssertionError("This score table fits in the cache.")

    monkeypatch.setattr(robust_box_charts, "_minimum_score_budget", unexpected_heap)
    monkeypatch.setattr(
        robust_box_charts, "_minimum_streamed_chart_thresholds", unexpected_stream
    )
    args = (
        ((Fraction(1),),) * 3,
        ((1,),) * 3,
        (400,) * 3,
        (Fraction(0),) * 3,
        (Fraction(1, 2),) * 3,
        Fraction(1),
        Fraction(1, 101),
    )
    solve = robust_box_charts._minimum_at_chart_thresholds
    rank = robust_box_charts._minimum_chart_threshold_by_prefixes
    matched = False

    def stop_at_certificate(*args):
        nonlocal matched
        assert not matched, "The fixed profile already certifies the feasible total."
        counts = rank(*args)
        matched = counts is not None and sum(counts) == 300
        return counts

    monkeypatch.setattr(
        robust_box_charts, "_minimum_chart_threshold_by_prefixes", stop_at_certificate
    )
    assert solve(*args, 400, minimum_total=300) == (100, 100, 100)
    assert matched
    assert solve(*args, 299, minimum_total=300) is None


def test_streamed_thresholds_reject_an_infeasible_optimistic_minimum(monkeypatch):
    from tools.risk_research import robust_box_charts

    allocate = robust_box_charts.minimum_marginal_allocation
    calls = 0

    def count_calls(*args):
        nonlocal calls
        calls += 1
        assert calls <= 2
        return allocate(*args)

    monkeypatch.setattr(robust_box_charts, "minimum_marginal_allocation", count_calls)
    n = 10**10
    assert (
        robust_box_charts._minimum_streamed_chart_thresholds(
            ((Fraction(1),),) * 2,
            ((1,),) * 2,
            (n, n),
            (Fraction(1, 4),) * 2,
            (Fraction(1, 2),) * 2,
            Fraction(1, 2),
            Fraction(3, 4 * (n + 1)),
            n,
        )
        is None
    )
    assert calls == 2


def test_sorted_chart_thresholds_stop_when_the_optimistic_risk_exceeds_target():
    from tools.risk_research import robust_box_charts

    def thresholds():
        yield Fraction(1, 10)
        yield Fraction(1, 5)
        raise AssertionError("Subsequent thresholds cannot meet the target.")

    assert (
        robust_box_charts._search_chart_thresholds(
            lambda chart, extra: Fraction(1, extra + 1),
            (9, 9),
            thresholds(),
            (Fraction(1, 4),) * 2,
            (Fraction(1, 2),) * 2,
            Fraction(1, 2),
            Fraction(11, 100),
            9,
        )
        is None
    )


@pytest.mark.parametrize(
    "target, expected",
    [
        (2, None),
        (Fraction(5, 2), (1, 1)),
        (Fraction(11, 4), (1, 2)),
        (Fraction(7, 2), (1, Fraction(7, 2))),
    ],
)
def test_optimistic_hinge_range_starts_at_the_largest_minimizer(target, expected):
    from tools.risk_research.robust_box_charts import _optimistic_threshold_range

    assert (
        _optimistic_threshold_range(
            [Fraction(1), Fraction(3)],
            [Fraction(0)] * 2,
            [Fraction(3, 4)] * 2,
            Fraction(1),
            target,
        )
        == expected
    )


def test_chart_hinge_range_skips_inactive_breakpoints():
    from tools.risk_research.robust_box_charts import (
        _optimistic_threshold_range as threshold_range,
    )

    # At the largest minimizing threshold, all capacities for smaller scores
    # are strictly inactive. The two equal scores there straddle the mass cutoff.
    smallest = (
        [Fraction(1, i) for i in range(2, 258)] + [Fraction(1)] * 2 + [Fraction(2)]
    )
    lower = [Fraction(0)] * len(smallest)
    capacities = [Fraction(1, 2)] * len(smallest)
    assert (
        threshold_range(smallest, lower, capacities, Fraction(1), Fraction(7, 5))
        is None
    )
    assert threshold_range(
        smallest, lower, capacities, Fraction(1), Fraction(7, 4)
    ) == (1, Fraction(3, 2))


def test_continuous_chart_trial_can_end_before_its_first_score(monkeypatch):
    from tools.risk_research import chart_floor_relaxation

    def unexpected_score(*args):
        raise AssertionError("The optional relaxation exhausted its allowance.")

    monkeypatch.setattr(chart_floor_relaxation, "_CHART_RELAXATION_WORK_LIMIT", 0)
    monkeypatch.setattr(
        chart_floor_relaxation, "_continuous_chart_scores", unexpected_score
    )
    groups, floors = [[Fraction(1)], [Fraction(2)]], [[1], [1]]
    lower, upper = [Fraction(0)] * 2, [Fraction(1)] * 2
    initial = [Fraction(1, 2)] * 2
    assert chart_floor_relaxation.relaxed_floor_chart_weights(
        groups, floors, lower, upper, initial, Fraction(1), 2, 10**14
    ) == tuple(initial)


def test_streamed_thresholds_keep_the_optimistic_minimizer_as_the_floor(monkeypatch):
    from tools.risk_research import robust_box_charts

    rank = robust_box_charts._minimum_chart_threshold_by_prefixes
    thresholds = []

    def check_threshold(
        score, widths, lower, capacities, remaining, threshold, target, allowance
    ):
        thresholds.append(threshold)
        return rank(
            score, widths, lower, capacities, remaining, threshold, target, allowance
        )

    monkeypatch.setattr(
        robust_box_charts, "_minimum_chart_threshold_by_prefixes", check_threshold
    )
    n = 200
    best = robust_box_charts._minimum_streamed_chart_thresholds(
        ((Fraction(n),), (Fraction(1),), (Fraction(1),)),
        ((1,),) * 3,
        (2 * n, 0, 0),
        (Fraction(0),) * 3,
        (Fraction(3, 4),) * 3,
        Fraction(1),
        Fraction(5, 4),
        2 * n,
        minimum_total=3 * n // 4 - 1,
    )
    assert best == (3 * n // 4 - 1, 0, 0)
    assert thresholds == [1]


def test_duplicate_floor_rows_keep_decimal_certificates_at_large_scale(monkeypatch):
    from decimal import ROUND_DOWN, Inexact, localcontext

    from tools.risk_research import robust_box_charts

    def unexpected_thresholds(*args, **kwargs):
        raise AssertionError(
            "The floor-aware exact profile should certify this budget."
        )

    monkeypatch.setattr(
        robust_box_charts, "_minimum_at_chart_thresholds", unexpected_thresholds
    )
    n = 10**35
    with localcontext() as ambient:
        ambient.traps[Inexact] = True
        ambient.rounding = ROUND_DOWN
        ambient.Emin, ambient.Emax = -2, 2
        counts = robust_box_charts.minimum_box_chart_counts(
            ((1, 1, 1, 1),) * 3,
            tuple((x * n, 1, x * n, 1) for x in (4, 5, 1)),
            (Fraction(1, 5),) * 3,
            (Fraction(1, 2),) * 3,
            Fraction(2, n),
            20 * n,
        )
    assert counts is not None
    assert sum(map(sum, counts)) == 3114077166520775107202316787812672734


@pytest.mark.parametrize(
    ("n", "tail", "expected"),
    [
        (10**35, 20, 1557038583260387553601158393906336427),
        (10**20, 100, 1557038583260387553902),
    ],
)
def test_wide_chart_windows_can_continue_refining_the_trial_profile(monkeypatch, n, tail, expected):
    from tools.risk_research import robust_box_charts

    def unexpected_thresholds(*args, **kwargs):
        raise AssertionError("The continued trial should certify the exact budget.")

    monkeypatch.setattr(
        robust_box_charts, "_minimum_at_chart_thresholds", unexpected_thresholds
    )
    costs = (Fraction(1), Fraction(1), *(Fraction(k, n**3) for k in range(1, tail + 1)))
    floors = tuple((x * n, 1, *([1] * tail)) for x in (4, 5, 1))
    counts = robust_box_charts.minimum_box_chart_counts(
        (costs,) * 3,
        floors,
        (Fraction(1, 5),) * 3,
        (Fraction(1, 2),) * 3,
        Fraction(1, n),
        10 * n,
    )
    assert counts is not None
    assert sum(map(sum, counts)) == expected


def test_chart_tilt_limits_exclude_the_recipient_from_the_donor_minimum():
    from tools.risk_research import robust_box_charts as chart_budgets

    weights = [Fraction(1, 2), Fraction(1, 4), Fraction(1, 4)]
    lower = [Fraction(1, 2), Fraction(1, 8), Fraction(0)]
    upper = [Fraction(1)] * 3
    assert chart_budgets._chart_tilt_masses(weights, lower, upper) == [
        Fraction(1, 2),
        0,
        0,
    ]

    size = 2000
    fixed = [Fraction(1, 2 * size)] * size
    weights = [*fixed, Fraction(1, 6), Fraction(1, 6), Fraction(1, 6)]
    lower = [*fixed, Fraction(0), Fraction(0), Fraction(0)]
    upper = [*fixed, Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)]
    assert chart_budgets._chart_tilt_masses(weights, lower, upper) == [0] * len(weights)


def test_continuous_chart_trial_resumes_at_the_saved_budget_bracket(monkeypatch):
    from math import sqrt

    from tools.risk_research import chart_floor_relaxation

    original = chart_floor_relaxation._continuous_chart_scores
    visited = []
    sorted_trials = []

    def record(groups, weights, total, zero, root, charge, *, sort_breakpoints):
        visited.append(total)
        sorted_trials.append(sort_breakpoints)
        return original(groups, weights, total, zero, root, charge, sort_breakpoints=sort_breakpoints)

    monkeypatch.setattr(chart_floor_relaxation, "_continuous_chart_scores", record)
    trials = chart_floor_relaxation._numeric_floor_chart_weights(
        [[1.0]], [[0.25]], [1.0], [1.0], [1.0], 2.0, 0.25, 0.0, 1.0, 1e-14, 4, sqrt, 4
    )
    assert next(trials) == ([1.0], True)
    assert sorted_trials and not any(sorted_trials)
    assert visited == [0.625, 0.4375]
    assert next(trials) == ([1.0], False)
    assert sorted_trials[-1]
    assert visited == [0.625, 0.4375, 0.53125, 0.484375]


def test_short_budget_gap_can_still_need_continuation_for_wide_chart_windows(
    monkeypatch,
):
    from tools.risk_research import robust_box_charts

    def unexpected_thresholds(*args, **kwargs):
        raise AssertionError("Wide chart windows should trigger continued refinement.")

    monkeypatch.setattr(
        robust_box_charts, "_minimum_at_chart_thresholds", unexpected_thresholds
    )
    n = 10**6
    costs = (Fraction(1), Fraction(1), *(Fraction(k, n**3) for k in range(1, 61)))
    floors = tuple((x * n, 1, *([1] * 60)) for x in (4, 5, 1))
    counts = robust_box_charts.minimum_box_chart_counts(
        (costs,) * 3,
        floors,
        (Fraction(1, 5),) * 3,
        (Fraction(1, 2),) * 3,
        Fraction(1, n),
        10 * n,
    )
    assert counts is not None
    assert sum(map(sum, counts)) == 15_570_566


def test_chart_refinement_uses_a_search_cutoff_separate_from_table_size(monkeypatch):
    from tools.risk_research import robust_box_charts

    def unexpected_thresholds(*args, **kwargs):
        raise AssertionError(
            "The continuation should certify the budget before table search."
        )

    monkeypatch.setattr(
        robust_box_charts, "_minimum_at_chart_thresholds", unexpected_thresholds
    )
    n = 486_426
    costs = (Fraction(1), Fraction(1), *(Fraction(i, n**4) for i in range(1, 121)))
    floors = tuple((x * n, 1, *([1] * 120)) for x in (5, 6, 2))
    counts = robust_box_charts.minimum_box_chart_counts(
        (costs,) * 3,
        floors,
        (Fraction(1, 5),) * 3,
        (Fraction(1, 2),) * 3,
        Fraction(1, n),
        15 * n,
    )
    assert counts is not None
    assert sum(map(sum, counts)) == 8_477_727


def test_continuous_chart_score_charges_one_breakpoint_sweep():
    from math import sqrt

    from tools.risk_research.chart_floor_relaxation import _continuous_chart_scores

    charged: list[int] = []
    assert _continuous_chart_scores(
        [{(1.0, 1.0): 1, (1.0, 5.0): 1, (1.0, 10.0): 1}],
        [1.0],
        17.0,
        0.0,
        sqrt,
        charged.append,
    ) == pytest.approx([0.8])
    assert charged == [3, 2, 1]


def test_chart_refinement_work_ignores_thresholds_outside_the_exact_hinge_range():
    from tools.risk_research.robust_box_charts import _chart_threshold_probe_work

    groups = [(Fraction(k),) for k in (1000, 900, 1)]
    first, last = (0, 0, 0), (200, 200, 2000)
    assert (
        _chart_threshold_probe_work(
            groups,
            ((1,),) * 3,
            first,
            last,
            (Fraction(0),) * 3,
            (Fraction(1, 2),) * 3,
            Fraction(1),
            Fraction(5),
            2000,
        )
        == 69
    )


def test_equal_threshold_streams_do_not_trigger_continuation(monkeypatch):
    from tools.risk_research import robust_box_charts

    original = robust_box_charts.floor_chart_weight_trials

    def first_trial_only(*args):
        yield next(original(*args))
        raise AssertionError("Repeated exact thresholds should be counted only once.")

    monkeypatch.setattr(
        robust_box_charts, "floor_chart_weight_trials", first_trial_only
    )
    n, copies = 16, 4
    chart = (Fraction(1), Fraction(1), *(Fraction(i, n**5) for i in range(1, 6)))
    costs = (chart,) * (3 * copies)
    floors = tuple((x * n, 1, *([1] * 5)) for x in (4, 5, 1) for _ in range(copies))
    counts = robust_box_charts.minimum_box_chart_counts(
        costs,
        floors,
        (Fraction(1, 20),) * len(costs),
        (Fraction(1, 8),) * len(costs),
        Fraction(1, n),
        640,
    )
    assert counts is not None and sum(map(sum, counts)) == 1057


def test_continuous_chart_breakpoints_match_the_decimal_floor_equation():
    from decimal import Decimal, localcontext

    from tools.risk_research.chart_floor_relaxation import _continuous_chart_scores

    with localcontext() as context:
        context.prec = 70
        floors = [Decimal(2) ** i for i in range(80)]
        groups = [{(Decimal(1), floor): 1 for floor in floors}]
        total = 3 * Decimal(5) + sum(floors[3:])
        work: list[int] = []
        (risk,) = _continuous_chart_scores(
            groups, [Decimal(1)], total, Decimal(0), Decimal.sqrt, work.append
        )
        assert risk == 3 / Decimal(5) + sum(1 / floor for floor in floors[3:])
        scans, sweep = work[:-1], work[-1]
        assert len(scans) == (len(floors) - 1).bit_length()
        assert scans[0] == len(floors)
        assert all(a > b for a, b in zip(scans, scans[1:]))
        assert sweep > scans[-1]


def test_continuous_chart_scoring_needs_no_breakpoint_sweep_if_floors_are_inactive():
    from math import sqrt

    from tools.risk_research.chart_floor_relaxation import _continuous_chart_scores

    work: list[int] = []
    groups = [{(1.0, 1.0): 1, (4.0, 1.0): 1}, {(3.0, 2.0): 1}]
    assert _continuous_chart_scores(
        groups, [1.0, 0.0], 14.0, 0.0, sqrt, work.append
    ) == [0.75, 1.5]
    assert work == [2]


def test_continuous_chart_scoring_clamps_one_binding_floor_without_sorting():
    from math import sqrt

    from tools.risk_research.chart_floor_relaxation import _continuous_chart_scores

    work: list[int] = []
    groups = [{(1.0, 1.0): 2, (1.0, 8.0): 1}]
    assert _continuous_chart_scores(groups, [1.0], 12.0, 0.0, sqrt, work.append) == [
        1.125
    ]
    assert work == [2, 1]



def test_continuous_chart_scoring_clamps_two_floors_before_sorting_a_wide_tail():
    from math import sqrt

    from tools.risk_research.chart_floor_relaxation import _continuous_chart_scores

    group = {(1.0 + i / 10**8, 1.0): 1 for i in range(20_000)}
    group[1.0, 16_000.0] = group[1.0, 2.0] = 1
    charged: list[int] = []
    result = _continuous_chart_scores([group], [1.0], 45_000.0, 0.0, sqrt, charged.append)
    base = sum(sqrt(cost) for cost, floor in group if floor == 1.0)
    assert result == pytest.approx([base**2 / 28_998 + 1 / 16_000 + 1 / 2])
    assert charged == [20_002, 20_001, 20_000]




def test_chart_threshold_probe_advances_adjacent_exact_scores_with_one_heap(monkeypatch):
    from tools.risk_research import robust_box_charts as chart_budgets

    monkeypatch.setattr(chart_budgets, "_CHART_TRIAL_THRESHOLD_WORK_LIMIT", 1200)
    costs = [[Fraction(k)] for k in (1, 2, 3)]
    calls: list[int] = []
    original = chart_budgets.minimum_marginal_allocation

    def allocate(coefficients, floors, total):
        calls.append(total)
        return original(coefficients, floors, total)

    monkeypatch.setattr(chart_budgets, "minimum_marginal_allocation", allocate)
    args = costs, [(1,)] * 3
    width = 200
    threshold = Fraction(2, width + 1)
    feasible = {cost / n for (cost,) in costs for n in range(1, width + 2) if cost / n >= threshold}
    result = chart_budgets._chart_threshold_probe_work(
        *args, [0] * 3, [width] * 3, [Fraction(0)] * 3, [Fraction(1, 2)] * 3, Fraction(1), Fraction(10), width
    )
    assert result == 3 * min(len(feasible), 401)
    assert len(calls) < 75



def test_chart_threshold_probe_respects_the_joint_row_budget_floor():
    from tools.risk_research import robust_box_charts as chart_budgets

    groups = [[Fraction(k, 1000)] for k in (1000, 1001, 1002)]
    width = 4000
    result = chart_budgets._chart_threshold_probe_work(
        groups, [(1,)] * 3, [0] * 3, [width] * 3, [Fraction(0)] * 3, [Fraction(1, 2)] * 3,
        Fraction(1), Fraction(1, 1950), width,
    )
    assert result == 462



def test_box_cell_rounding_certifies_minimal_increases_under_a_probability_box():
    from tools.risk_research.robust_box_charts import minimum_box_rounding_increases

    third = Fraction(1, 3)
    args = ([2, 2], [[1, 0], [0, 1]], [third] * 2, [2 * third] * 2, 4 * third)
    assert minimum_box_rounding_increases(*args, 2) == (0, 1)
    assert minimum_box_rounding_increases(*args, 1) is None
    with pytest.raises(ArithmeticError, match="rounding search exceeds its work limit"):
        minimum_box_rounding_increases(*args, 2, work_limit=0)


def test_box_cell_rounding_checks_full_risk_without_materializing_all_choices(monkeypatch):
    from tools.risk_research import robust_box_charts

    class EmptyRoundingSet(frozenset[int]):
        def __new__(cls, *values: object) -> "EmptyRoundingSet":
            assert not values
            return super().__new__(cls)

    monkeypatch.setattr(robust_box_charts, "frozenset", EmptyRoundingSet, raising=False)
    with pytest.raises(ArithmeticError, match="work limit"):
        robust_box_charts.minimum_box_rounding_increases(
            (3,), ((1, 1, 1),), (0,), (1,), 2, 1, work_limit=1
        )
    assert robust_box_charts.minimum_box_rounding_increases(
        (4,), ((1, 1, 1),), (0,), (1,), 0, 1, work_limit=9
    ) is None


def test_box_cell_rounding_charges_for_normalization_before_reading_gains():
    from collections.abc import Iterator

    from tools.risk_research.robust_box_charts import minimum_box_rounding_increases

    class UnvisitedGains(list[int]):
        def __iter__(self) -> Iterator[int]:
            raise AssertionError("The gain row was normalized after the work limit was exhausted.")

    class UnvisitedCharts(list[list[int]]):
        def __iter__(self) -> Iterator[list[int]]:
            raise AssertionError("The chart rows were scanned after the work limit was exhausted.")

    with pytest.raises(ArithmeticError, match="work limit"):
        minimum_box_rounding_increases((3,), UnvisitedCharts([[1, 1, 1]]), (0,), (1,), 2, 1, work_limit=0)
    with pytest.raises(ArithmeticError, match="work limit"):
        minimum_box_rounding_increases((3,), (UnvisitedGains([1, 1, 1]),), (0,), (1,), 2, 1, work_limit=1)


def test_box_cell_rounding_uses_weighted_prefix_to_certify_many_increases():
    from tools.risk_research.robust_box_charts import minimum_box_rounding_increases

    width = 80
    target = 40
    args = (width,), ((1,) * width,), (0,), (1,), target
    assert minimum_box_rounding_increases(*args, 40, work_limit=4_000) == tuple(range(40))
    assert minimum_box_rounding_increases(*args, 39, work_limit=4_000) is None


def test_box_cell_rounding_preserves_fallback_budget_when_weighted_prefix_fails():
    from tools.risk_research.robust_box_charts import minimum_box_rounding_increases

    args = (5, 4), ((3, 2), (0, 1)), (0, 0), (1, 1), 3, 1
    assert minimum_box_rounding_increases(*args, work_limit=49, prefix_work_limit=30) == (1,)
    assert minimum_box_rounding_increases(*args, work_limit=49, prefix_work_limit=0) == (1,)


def test_two_chart_rounding_relaxation_uses_an_interior_gain_crossing():
    from tools.risk_research.robust_box_charts import two_chart_rounding_relaxation

    scores, gains = (2, 1), ((2, 0), (0, 1))
    solve = two_chart_rounding_relaxation
    assert solve(scores, gains, (0, 1), 1) == (Fraction(2, 3), Fraction(1, 3))
    assert solve(scores, gains, (Fraction(1, 2), 1), 1) == (Fraction(1, 2), Fraction(1, 2))
    assert solve(scores, gains, (0, 1), 0) == (Fraction(2), Fraction(1))
    assert solve(scores, gains, (0, 1), 2) == (Fraction(0), Fraction(0))
    with pytest.raises(ArithmeticError, match="work limit"):
        solve(scores, gains, (0, 1), 1, work_limit=0)


def test_two_chart_integer_witness_resolves_interior_and_endpoint_ties():
    from tools.risk_research.robust_box_charts import two_chart_rounding_integral_witness

    solve = two_chart_rounding_integral_witness
    assert solve((5, 5), ((2, 0, 1, 2), (0, 2, 1, 2)), (0, 1), 2) == (2, 3)
    assert solve((3, 3), ((2, 0, 1), (0, 2, 1)), (0, 1), 2, tie_work_limit=7) == (0, 1)
    args = (2, 2), ((2, 0), (0, 2))
    assert solve(*args, (0, 1), 1) is None
    assert solve(*args, (Fraction(1, 2), 1), 1) == (0,)
    assert solve(*args, (0, Fraction(1, 2)), 1) == (1,)
    assert solve(*args, (Fraction(1, 2), Fraction(1, 2)), 1) == (0,)
    assert solve(*args, (0, 1), 0) == ()
    assert solve(*args, (0, 1), 2) == (0, 1)
    with pytest.raises(ArithmeticError, match="ties exceed"):
        solve(*args, (0, 1), 1, tie_work_limit=0)


def test_two_chart_integer_witness_searches_for_a_shorter_omission():
    from tools.risk_research.robust_box_charts import two_chart_rounding_integral_witness

    first = [2**i for i in range(18)]
    second = [2**18 - value for value in first]
    witness = two_chart_rounding_integral_witness((524_285, 4_456_451), (first, second), (0, 1), 17)
    assert witness == (0, *range(2, 18))


def test_two_chart_endpoint_search_finds_an_integer_minimum_above_its_relaxation():
    from tools.risk_research.robust_box_charts import minimum_two_chart_rounding_risk

    solve = minimum_two_chart_rounding_risk
    scores, gains = (2, 1), ((2, 0), (0, 1))
    assert solve(scores, gains, (0, 1), 1) == (Fraction(1), (0,))
    assert solve(scores, gains, (0, 1), 0) == (Fraction(2), ())
    assert solve(scores, gains, (0, 1), 2) == (Fraction(0), (0, 1))
    assert solve(scores, gains, (Fraction(1, 4), Fraction(3, 4)), 1) == (Fraction(3, 4), (0,))
    with pytest.raises(ArithmeticError, match="endpoint search exceeds"):
        solve(scores, gains, (0, 1), 1, work_limit=11)


def test_two_chart_endpoint_search_enumerates_fewer_omissions():
    from tools.risk_research.robust_box_charts import minimum_two_chart_rounding_risk

    first = [2**i for i in range(18)]
    second = [2**18 - value for value in first]
    risk, chosen = minimum_two_chart_rounding_risk((524_285, 4_456_451), (first, second), (0, 1), 17, work_limit=500)
    assert risk == 262_144
    assert chosen == (0, *range(2, 18))


def test_two_chart_endpoint_search_compresses_identical_gain_pairs():
    from tools.risk_research.robust_box_charts import minimum_two_chart_rounding_risk

    gains = ((1,) * 200, (1,) * 200)
    risk, chosen = minimum_two_chart_rounding_risk((200, 200), gains, (0, 1), 100, work_limit=10_000)
    assert risk == 100
    assert len(set(chosen)) == 100


def test_two_chart_endpoint_search_recovers_the_last_row_in_a_wide_cell():
    from tools.risk_research.robust_box_charts import minimum_two_chart_rounding_risk

    size = 2_000
    gains = (0,) * (size - 1) + (1,)
    risk, chosen = minimum_two_chart_rounding_risk((1, 1), (gains, gains), (0, 1), 1)
    assert (risk, chosen) == (Fraction(0), (size - 1,))


def test_two_chart_endpoint_search_charges_before_sorting_equal_hashes():
    from sys import hash_info

    from tools.risk_research.robust_box_charts import minimum_two_chart_rounding_risk

    gains = tuple(hash_info.modulus * i for i in range(100))
    baseline = sum(gains)
    with pytest.raises(ArithmeticError, match="endpoint search exceeds"):
        minimum_two_chart_rounding_risk((baseline, baseline), (gains, gains), (0, 1), 2, work_limit=500)


def test_two_chart_budget_curve_returns_every_exact_target_crossing():
    from tools.risk_research.robust_box_charts import two_chart_rounding_risk_curve

    curve = two_chart_rounding_risk_curve
    gains = ((4, 1, 2), (1, 4, 2))
    assert curve((7, 7), gains, (0, 1), 0) == (Fraction(7),)
    assert curve((7, 7), gains, (0, 1), 1) == (Fraction(7), Fraction(5))
    assert curve((7, 7), gains, (0, 1), 3) == (Fraction(7), Fraction(5), Fraction(2), Fraction(0))
    with pytest.raises(ArithmeticError, match="endpoint search exceeds"):
        curve((7, 7), gains, (0, 1), 3, work_limit=20)

def test_three_chart_vertex_search_uses_the_probability_box_geometry():
    from tools.risk_research.robust_box_charts import minimum_three_chart_rounding_risk

    solve = minimum_three_chart_rounding_risk
    scores = (8, 8, 8)
    gains = ((6, 0, 0, 2), (0, 6, 0, 2), (0, 0, 6, 2))
    lower, upper = (Fraction(1, 6),) * 3, (Fraction(1, 2),) * 3
    assert solve(scores, gains, lower, upper, 0) == (8, ())
    assert solve(scores, gains, lower, upper, 1) == (6, (3,))
    assert solve(scores, gains, lower, upper, 2)[0] == 5
    assert solve(scores, gains, lower, upper, 3) == (2, (0, 1, 2))
    assert solve(scores, gains, lower, upper, 4) == (0, (0, 1, 2, 3))
    with pytest.raises(ArithmeticError, match="vertex search exceeds"):
        solve(scores, gains, lower, upper, 2, work_limit=125)


def test_three_chart_vertex_search_accepts_a_degenerate_box_and_shorter_omission():
    from tools.risk_research.robust_box_charts import minimum_three_chart_rounding_risk

    scores = (10, 10, 8)
    gains = ((0, 1, 2, 3, 4), (0, 1, 2, 3, 4), (4, 3, 0, 0, 1))
    weight = (0, 0, 1)
    assert minimum_three_chart_rounding_risk(scores, gains, weight, weight, 3) == (0, (0, 1, 4))
    with pytest.raises(ValueError, match="probability vector"):
        minimum_three_chart_rounding_risk(scores, gains, (0, 0, 0), (0, 0, 0), 2)


def test_three_chart_relaxation_finds_an_interior_gain_tie():
    from tools.risk_research.robust_box_charts import three_chart_rounding_relaxation

    solve = three_chart_rounding_relaxation
    scores = (1, 1, 1)
    gains = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    assert solve(scores, gains, (0, 0, 0), (1, 1, 1), 1) == (Fraction(2, 3), (Fraction(1, 3),) * 3)
    assert solve(scores, gains, (0, 0, 0), (1, 1, 1), 2) == (Fraction(1, 3), (Fraction(1, 3),) * 3)
    assert solve(scores, gains, (0, 0, 0), (1, 1, 1), 3)[0] == 0
    with pytest.raises(ArithmeticError, match="relaxation exceeds"):
        solve(scores, gains, (0, 0, 0), (1, 1, 1), 1, work_limit=50)


def test_three_chart_relaxation_checks_crossings_on_a_degenerate_box():
    from tools.risk_research.robust_box_charts import three_chart_rounding_relaxation

    solve = three_chart_rounding_relaxation
    scores = (1, 1, 0)
    gains = ((1, 0), (0, 1), (0, 0))
    assert solve(scores, gains, (0, 0, 0), (1, 1, 0), 1) == (
        Fraction(1, 2),
        (Fraction(1, 2), Fraction(1, 2), Fraction(0)),
    )
    assert solve(scores, gains, (0, 0, 1), (1, 1, 1), 1) == (0, (0, 0, 1))


def test_three_chart_relaxation_uses_affine_objectives_at_extreme_allowances():
    from tools.risk_research.robust_box_charts import three_chart_rounding_relaxation

    width = 500
    scores = (width, width, width)
    gains = ((1,) * width,) * 3
    assert three_chart_rounding_relaxation(scores, gains, (0, 0, 0), (1, 1, 1), 0)[0] == width
    assert three_chart_rounding_relaxation(scores, gains, (0, 0, 0), (1, 1, 1), width)[0] == 0


def test_three_chart_relaxation_ignores_gains_that_never_tie_in_the_box():
    from tools.risk_research.robust_box_charts import three_chart_rounding_relaxation

    gains = tuple(range(1, 14)), tuple(i**2 for i in range(1, 14)), tuple(i**3 for i in range(1, 14))
    scores = sum(gains[0]), sum(gains[1]), sum(gains[2])
    assert three_chart_rounding_relaxation(scores, gains, (0, 0, 0), (1, 1, 1), 1) == (
        Fraction(6_084),
        (Fraction(0), Fraction(0), Fraction(1)),
    )


def test_three_chart_relaxation_groups_repeated_cutoff_candidates():
    from tools.risk_research.robust_box_charts import three_chart_rounding_relaxation

    levels = tuple(range(1, 8))
    zero = (0,) * len(levels)
    gains = (levels + zero + zero, zero + levels + zero, zero + zero + levels)
    # Symmetry and concavity give a uniform maximizing probability.
    risk, weights = three_chart_rounding_relaxation((28, 28, 28), gains, (0, 0, 0), (1, 1, 1), 5)
    assert risk == 17
    assert weights == (Fraction(1, 3),) * 3


def test_three_chart_relaxation_keeps_one_line_for_coincident_gain_ties():
    from tools.risk_research.robust_box_charts import three_chart_rounding_relaxation

    gains = tuple(range(70)), tuple(reversed(range(70))), tuple(reversed(range(70)))
    scores = (2415, 2415, 2415)
    risk, probabilities = three_chart_rounding_relaxation(scores, gains, (0, 0, 0), (1, 1, 1), 1)
    assert risk == Fraction(4761, 2)
    assert probabilities[0] == Fraction(1, 2)


def test_three_chart_integer_witness_checks_only_the_tied_cutoff():
    from tools.risk_research.robust_box_charts import three_chart_rounding_integral_witness

    solve = three_chart_rounding_integral_witness
    scores, lower, upper = (4, 4, 4), (0, 0, 0), (1, 1, 1)
    pure = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    assert solve(scores, pure, lower, upper, 1) is None
    gains = (2, *pure[0], Fraction(1, 3)), (2, *pure[1], Fraction(1, 3)), (2, *pure[2], Fraction(1, 3))
    assert solve(scores, gains, lower, upper, 2) == (0, 4)
    assert solve(scores, gains, lower, upper, 0) == ()
    assert solve(scores, gains, lower, upper, 5) == tuple(range(5))
    with pytest.raises(ArithmeticError, match="ties exceed"):
        solve(scores, gains, lower, upper, 2, tie_work_limit=0)


def test_three_chart_relaxation_avoids_intersections_of_unrelated_ties():
    from tools.risk_research.robust_box_charts import three_chart_rounding_relaxation

    columns = []
    for group in range(8):
        for i in range(9):
            base = 1000 * group + 400 - i - i**2 + Fraction(i**3, 1_000_000)
            columns.append((base + 3 * i, base + 3 * i**2, base))
    first, second, third = zip(*columns)
    scores = (sum(first), sum(second), sum(third))
    result = three_chart_rounding_relaxation(scores, (first, second, third), (0, 0, 0), (1, 1, 1), 1)
    assert result == (Fraction(4_316_500_154, 15_625), (0, 1, 0))


def test_three_chart_relaxation_deduplicates_concurrent_gain_intersections():
    from tools.risk_research.robust_box_charts import three_chart_rounding_relaxation

    first, second, third = zip(*((10 + i, 10 + j, 50 - i - j) for i in range(4) for j in range(14)))
    scores = (sum(first), sum(second), sum(third))
    assert three_chart_rounding_relaxation(scores, (first, second, third), (0, 0, 0), (1, 1, 1), 1) == (
        2302, (0, 0, 1)
    )


def test_multichart_fractional_cutoff_finds_four_gains_equal_in_the_interior():
    from tools.risk_research.robust_box_charts import box_rounding_relaxation

    scores = (1, 1, 1, 1)
    gains = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
    assert box_rounding_relaxation(scores, gains, (0,) * 4, (1,) * 4, 1) == (
        Fraction(3, 4),
        (Fraction(1, 4),) * 4,
    )
    assert box_rounding_relaxation(scores, gains, (0,) * 4, (1,) * 4, 0)[0] == 1
    assert box_rounding_relaxation(scores, gains, (0,) * 4, (1,) * 4, 4)[0] == 0
    with pytest.raises(ArithmeticError, match="rounding relaxation exceeds"):
        box_rounding_relaxation(scores, gains, (0,) * 4, (1,) * 4, 1, work_limit=49)


def test_multichart_fractional_cutoff_handles_fixed_probabilities():
    from tools.risk_research.robust_box_charts import box_rounding_relaxation

    scores = (1, 1, 0, 0)
    gains = ((1, 0), (0, 1), (0, 0), (0, 0))
    lower = (0, 0, Fraction(1, 4), Fraction(1, 4))
    upper = (1, 1, Fraction(1, 4), Fraction(1, 4))
    assert box_rounding_relaxation(scores, gains, lower, upper, 1) == (
        Fraction(1, 4),
        (Fraction(1, 4),) * 4,
    )


def test_multichart_fractional_cutoff_groups_gains_equal_on_the_feasible_box():
    from tools.risk_research.robust_box_charts import box_rounding_relaxation

    width = 32
    ascending = tuple(range(width))
    descending = tuple(3 * (width - 1 - i) for i in ascending)
    gains = (ascending, ascending, ascending, descending)
    scores = tuple(map(sum, gains))
    fixed = Fraction(1, 4)
    risk, weights = box_rounding_relaxation(scores, gains, (0, 0, 0, fixed), (1, 1, 1, fixed), 1)
    assert risk == Fraction(2_883, 4)
    assert weights[3] == fixed


def test_three_chart_rounding_discards_vertices_dominated_at_the_fixed_count():
    from tools.risk_research.robust_box_charts import minimum_three_chart_rounding_risk

    first = tuple(range(1, 51))
    gains = first, first[::-1], (0,) * len(first)
    scores = (2 * sum(first), sum(first), 1)
    risk, rows = minimum_three_chart_rounding_risk(scores, gains, (0, 0, 0), (1, 1, 1), 25, work_limit=2_500, prune_vertices=True)
    assert risk == scores[0] - sum(first[25:])
    assert rows == tuple(range(25, 50))
    with pytest.raises(ArithmeticError, match="vertex search exceeds"):
        minimum_three_chart_rounding_risk(scores, gains, (0, 0, 0), (1, 1, 1), 25, work_limit=1_226, prune_vertices=True)


def test_three_chart_rounding_preserves_the_default_frontier_work_allowance():
    from tools.risk_research.robust_box_charts import minimum_three_chart_rounding_risk

    width = 59
    gains = (
        tuple(int(i % 3 == 0) for i in range(width)),
        tuple(int(i % 3 == 1) for i in range(width)),
        tuple(int(i % 3 == 2) for i in range(width)),
    )
    result = minimum_three_chart_rounding_risk((20, 20, 19), gains, (0, 0, 0), (1, 1, 1), 4)
    assert result[0] == 19


def test_three_chart_vertex_dominance_handles_complementary_row_selections():
    from tools.risk_research.robust_box_charts import minimum_three_chart_rounding_risk

    first = tuple(range(1, 9))
    gains = first, first[::-1], (0,) * len(first)
    # With five selected rows it is cheaper to iterate the three
    # omissions. The first chart dominates every five-row selection.
    risk, rows = minimum_three_chart_rounding_risk(
        (72, 36, 1), gains, (0, 0, 0), (1, 1, 1), 5, prune_vertices=True
    )
    assert risk == 72 - sum(first[3:])
    assert rows == (3, 4, 5, 6, 7)


def test_three_chart_budget_curve_retains_zero_rows_before_vertex_pruning():
    from tools.risk_research.robust_box_charts import three_chart_rounding_risk_curve

    curve = three_chart_rounding_risk_curve
    scores = (8, 8, 8)
    gains = ((6, 0, 0, 2), (0, 6, 0, 2), (0, 0, 6, 2))
    lower, upper = (Fraction(1, 6),) * 3, (Fraction(1, 2),) * 3
    assert curve(scores, gains, lower, upper, 4) == (8, 6, 5, 2, 0)
    assert curve(scores, gains, lower, upper, 1) == (8, 6)
    assert curve((9, 4, 0), ((8, 1), (0, 0), (0, 0)), (0, 0, 0), (1, 1, 1), 2, prune_vertices=True) == (9, 4, 4)
    assert curve(scores, gains, (1, 0, 0), (1, 0, 0), 4) == (8, 2, 0, 0, 0)


def test_three_chart_budget_curve_uses_no_row_masks_for_wide_cells():
    from tools.risk_research.robust_box_charts import three_chart_rounding_risk_curve

    gains = (1, 0) * 250, (0, 1) * 250, (0,) * 500
    assert three_chart_rounding_risk_curve((250, 250, 0), gains, (0, 0, 0), (1, 1, 1), 2) == (250, 250, 249)


def test_two_vertex_rounding_scans_a_wide_frontier_within_budget():
    from tools.risk_research.robust_box_charts import minimum_three_chart_rounding_risk, three_chart_rounding_risk_curve

    size, count, limit = 36, 3, 35_000
    first = tuple(range(1, size + 1))
    second = first[::-1]
    baseline = sum(first)
    scores, gains = (baseline, baseline, 0), (first, second, (0,) * size)
    lo, hi = (0, 0, 0), (1, 1, 0)

    # For p processed rows, distinct sums at count k form a full
    # antichain of size k(p-k)+1. Count only the old comparisons
    # made while retaining the vectors, ignoring duplicate candidates.
    retained_sizes = (count * (p - count) + 1 for p in range(count, size + 1))
    assert sum(length * (length - 1) for length in retained_sizes) > limit

    for omitted in (False, True):
        def rank(rows):
            a = sum(first[i] for i in rows)
            b = sum(second[i] for i in rows)
            risk = max(a, b) if omitted else baseline - min(a, b)
            # The second chart is the first sorted probability vertex.
            # Equal gains keep the smallest mask in the stable merge.
            return risk, b if omitted else -b, sum(1 << i for i in rows)

        subset = min(combinations(range(size), count), key=rank)
        chosen = tuple(i for i in range(size) if (i in subset) != omitted)
        allowance = size - count if omitted else count
        assert minimum_three_chart_rounding_risk(scores, gains, lo, hi, allowance, work_limit=limit) == (
            rank(subset)[0], chosen
        )
    expected_curve = tuple(baseline - k * (size + 1) // 2 for k in range(count + 1))
    assert three_chart_rounding_risk_curve(scores, gains, lo, hi, count, work_limit=limit) == expected_curve
    assert three_chart_rounding_risk_curve(
        scores, gains, lo, (1, 1, 1), count, work_limit=limit, prune_vertices=True
    ) == expected_curve


def test_three_vertex_rounding_scans_a_wide_frontier_within_budget():
    from tools.risk_research.robust_box_charts import minimum_three_chart_rounding_risk, three_chart_rounding_risk_curve

    size, count, limit = 20, 3, 60_000
    first = tuple(range(1, size + 1))
    gains = first, first[::-1], tuple(8 + i % 5 for i in range(size))
    baseline = sum(first)
    scores = baseline, baseline, baseline + 3
    lo, hi = (0, 0, 0), (1, 1, 1)

    def rank(rows, omitted=False):
        totals = tuple(sum(gain[i] for i in rows) for gain in gains)
        if omitted:
            risks = [score - sum(gain) + total for score, gain, total in zip(scores, gains, totals, strict=True)]
        else:
            risks = [score - total for score, total in zip(scores, totals, strict=True)]
        # Vertices are ordered third, second, first. Equal projected gains
        # keep the smallest subset mask of the selected or omitted rows.
        gains_in_order = tuple(total if omitted else -total for total in reversed(totals))
        return max(risks), gains_in_order, sum(1 << i for i in rows)

    for omitted in (False, True):
        subset = min(combinations(range(size), count), key=lambda rows: rank(rows, omitted))
        chosen = tuple(i for i in range(size) if (i in subset) != omitted)
        allowance = size - count if omitted else count
        assert minimum_three_chart_rounding_risk(scores, gains, lo, hi, allowance, work_limit=limit) == (
            rank(subset, omitted)[0], chosen
        )

    expected = tuple(min(rank(rows)[0] for rows in combinations(range(size), k)) for k in range(count + 1))
    assert expected == (213, 201, 190, 180)
    assert expected[-1] > baseline - count * (size + 1) // 2  # The third vertex matters.
    assert three_chart_rounding_risk_curve(scores, gains, lo, hi, count, work_limit=limit) == expected


def test_three_vertex_rounding_has_the_same_curve_at_adjacent_work_limits():
    from tools.risk_research.robust_box_charts import three_chart_rounding_risk_curve

    dominant = (1000,) * 30
    gains = (
        tuple(range(1, 64)) + dominant,
        tuple(range(63, 0, -1)) + dominant,
        (1,) * 63 + dominant,
    )
    scores = sum(gains[0]), sum(gains[1]), sum(gains[2])
    for limit in (270_723, 270_724):
        assert three_chart_rounding_risk_curve(scores, gains, (0, 0, 0), (1, 1, 1), 2, work_limit=limit) == (
            32_016, 31_016, 30_016
        )


@pytest.mark.parametrize(("padding", "limit"), ((0, 14_412), (1060, 65_536)))
def test_three_vertex_rounding_preserves_the_direct_work_allowance_on_an_easy_suffix(padding, limit):
    from tools.risk_research.robust_box_charts import three_chart_rounding_risk_curve

    prefix = (0,) * padding
    first = tuple(1 << i for i in range(11))
    gains = (
        prefix + first + (10_000,),
        prefix + tuple(1025 - x for x in first) + (10_000,),
        prefix + (1,) * 11 + (10_000,),
    )
    scores = sum(gains[0]), sum(gains[1]), sum(gains[2])
    assert three_chart_rounding_risk_curve(scores, gains, (0, 0, 0), (1, 1, 1), 2, work_limit=limit) == (
        19_228, 9_228, 8_204
    )


def test_three_vertex_scan_indexes_a_long_antichain_within_the_direct_comparison_bound():
    from tools.risk_research.robust_box_charts import _three_vertex_rounding_front

    size = 512
    candidates = [((Fraction(size - i), Fraction(i), Fraction(1)), i) for i in range(size)]
    charges: list[int] = []
    assert _three_vertex_rounding_front(iter(candidates), size, charges.append) == candidates
    # A direct scan must compare every pair, including when it skips the first coordinate.
    assert sum(charges) < size * (size - 1) // 2


def test_three_vertex_index_matches_direct_stable_dominance_on_signed_ties():
    from tools.risk_research.robust_box_charts import _three_vertex_rounding_front

    rng = Random(95672)
    for size in (64, 97, 221):
        for _ in range(12):
            vectors = [
                tuple(Fraction(rng.randrange(-8, 8), rng.randrange(1, 5)) for _ in range(3))
                for _ in range(size // 2)
            ]
            vectors.extend(vectors[rng.randrange(size // 2)] for _ in range(size - len(vectors)))
            candidates = sorted(zip(vectors, range(size), strict=True), key=lambda item: item[0], reverse=True)
            expected: list[tuple[tuple[Fraction, ...], int]] = []
            old_work = 0
            for vector, mask in candidates:
                for previous, _ in expected:
                    old_work += 3
                    if all(a >= b for a, b in zip(previous, vector, strict=True)):
                        break
                else:
                    expected.append((vector, mask))
            charges: list[int] = []
            assert _three_vertex_rounding_front(iter(candidates), size, charges.append) == expected
            assert sum(charges) <= old_work


def test_two_vertex_rounding_curve_and_complements_match_subset_enumeration():
    from tools.risk_research.robust_box_charts import minimum_three_chart_rounding_risk, three_chart_rounding_risk_curve

    rng = Random(85463)
    lo, hi = (Fraction(1, 8), 0, Fraction(1, 4)), (Fraction(5, 8), Fraction(3, 4), Fraction(1, 4))
    probabilities = (
        (Fraction(1, 8), Fraction(5, 8), Fraction(1, 4)),
        (Fraction(5, 8), Fraction(1, 8), Fraction(1, 4)),
    )
    for _ in range(24):
        size = rng.randrange(3, 8)
        vectors = [tuple(Fraction(rng.randrange(6), rng.randrange(1, 4)) for _ in range(size)) for _ in range(3)]
        gains = vectors[0], vectors[1], vectors[2]
        scores = tuple(sum(row) + rng.randrange(2) for row in gains)
        baseline = scores[0], scores[1], scores[2]

        def risk(rows):
            values = [score - sum(row[i] for i in rows) for score, row in zip(baseline, gains, strict=True)]
            return max(sum(w * r for w, r in zip(probability, values, strict=True)) for probability in probabilities)

        expected = tuple(min(map(risk, combinations(range(size), count))) for count in range(size + 1))
        assert three_chart_rounding_risk_curve(baseline, gains, lo, hi, size) == expected
        for count, optimum in enumerate(expected):
            found, rows = minimum_three_chart_rounding_risk(baseline, gains, lo, hi, count)
            assert found == optimum == risk(rows)
            assert len(rows) == len(set(rows)) == count
