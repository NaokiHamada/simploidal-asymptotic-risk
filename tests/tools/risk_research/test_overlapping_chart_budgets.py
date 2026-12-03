"""Check fixed and unrestricted probability weights on overlapping charts."""

from fractions import Fraction
from itertools import product
from random import Random
from weakref import ref

import pytest

from tools.risk_research.overlapping_chart_budgets import (
    minimum_chart_box_profile_counts,
    minimum_shared_chart_box_counts,
)


def test_overlapping_chart_weights_reduce_to_one_or_several_targets():
    n = 10**35
    half = Fraction(1, 2)
    costs = ((1, half, 0), (1, 0, half))
    target = Fraction(1, n)
    solve = minimum_shared_chart_box_counts
    assert solve(costs, (1, 1, 1), (0, 0), (1, 1), target, 4 * n - 3, shared=0) == (
        2 * n,
        n,
        n,
    )
    assert solve(costs, (1, 1, 1), (0, 0), (1, 1), target, 4 * n - 4, shared=0) is None
    fixed = solve(costs, (1, 1, 1), (1, 0), (1, 0), target, 4 * n - 3, shared=0)
    assert fixed is not None and sum(fixed) < 4 * n
    assert Fraction(1, fixed[0]) + half / fixed[1] <= target
    assert fixed[2] == 1


def test_inactive_chart_and_other_probability_boxes():
    costs = ((1, 1, 0), (1, 0, 1), (0, 20, 20))
    solve = minimum_shared_chart_box_counts
    assert solve(costs, (1, 1, 1), (0, 0, 0), (1, 1, 0), 1, 3, shared=0) == (2, 2, 2)
    with pytest.raises(ValueError, match="two active charts"):
        solve(
            costs,
            (1, 1, 1),
            (0, 0, 0),
            (Fraction(3, 4), Fraction(3, 4), Fraction(1, 4)),
            1,
            3,
            shared=0,
        )


def test_two_overlapping_charts_use_the_weight_interval_endpoints():
    from itertools import product

    floors = (1, 1, 1)
    costs = ((1, 1, 0), (2, 1, 1))
    target = Fraction(1)
    cap = 12
    endpoints = (Fraction(1, 4), Fraction(2, 3))

    def risk(rows):
        a, b = (
            sum(Fraction(cost, count) for cost, count in zip(chart, rows, strict=True))
            for chart in costs
        )
        return max(w * a + (1 - w) * b for w in endpoints)

    feasible = [
        sum(rows)
        for rows in product(range(1, cap + 2), repeat=3)
        if sum(rows) <= sum(floors) + cap and risk(rows) <= target
    ]
    counts = minimum_shared_chart_box_counts(
        costs,
        floors,
        (0, Fraction(1, 3)),
        (Fraction(3, 4), Fraction(3, 4)),
        target,
        cap,
        shared=0,
    )
    assert counts is not None and sum(counts) == min(feasible)
    assert risk(counts) <= target


@pytest.mark.parametrize("lower, upper", [(0, 1), (Fraction(1, 4), Fraction(3, 4))])
def test_two_faces_overlap_for_both_endpoint_profiles_at_large_scale(lower, upper):
    n = 10**35
    args = (
        ((2, 1, 0), (1, 2, 0)),
        (1, 1, 7),
        (lower, lower),
        (upper, upper),
        Fraction(1, n),
    )
    solve = minimum_shared_chart_box_counts
    assert solve(*args, 6 * n - 2, shared=0) == (3 * n, 3 * n, 7)
    assert solve(*args, 6 * n - 3, shared=0) is None


def test_overlap_zero_target_depends_only_on_possibly_positive_weights():
    solve = minimum_shared_chart_box_counts
    costs = ((0, 0), (1, 0))
    assert solve(costs, (2, 3), (1, 0), (1, 1), 0, 100, shared=0) == (2, 3)
    assert solve(costs, (2, 3), (0, 0), (1, 1), 0, 100, shared=0) is None


@pytest.mark.parametrize("rows", [((1, 1, 1), (5, 5, 5)), ((5, 5, 5), (1, 1, 1))])
def test_dominated_endpoint_uses_the_single_profile_budget(rows):
    n = 10**35
    low, high = (Fraction(1, 4),) * 2, (Fraction(3, 4),) * 2
    args = (rows, (1, 1, 1), low, high, Fraction(1, n))
    solve = minimum_shared_chart_box_counts
    assert solve(*args, 36 * n - 3, shared=0) == (12 * n, 12 * n, 12 * n)
    assert solve(*args, 36 * n - 4, shared=0) is None


@pytest.mark.parametrize("n", [3, 10**35])
def test_crossing_endpoints_use_both_constraints_and_mean_certificate(n):
    solve = minimum_shared_chart_box_counts
    costs = ((2, 0, 1), (0, 2, 1))
    lower, upper = (Fraction(1, 4),) * 2, (Fraction(3, 4),) * 2
    args = (costs, (1, 1, 1), lower, upper, Fraction(1, n))
    assert solve(*args, 9 * n - 3, shared=0) == (3 * n, 3 * n, 3 * n)
    assert solve(*args, 9 * n - 4, shared=0) is None


def test_one_nondominated_endpoint_can_certify_a_large_three_face_budget():
    n = 10**35
    solve = minimum_shared_chart_box_counts
    costs = ((12, 12, 1), (0, 0, 13))
    lower, upper = (Fraction(1, 4),) * 2, (Fraction(3, 4),) * 2
    args = (costs, (1, 1, 1), lower, upper, Fraction(1, n))
    assert solve(*args, 64 * n - 3, shared=0) == (24 * n, 24 * n, 16 * n)
    assert solve(*args, 64 * n - 4, shared=0) is None


def test_noncentral_endpoint_mixture_certifies_a_large_budget(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    exact = overlapping_chart_budgets.minimum_bounded_robust_counts

    def only_fixed_profile(profiles, *args):
        assert len(profiles) == 1
        return exact(profiles, *args)

    monkeypatch.setattr(
        overlapping_chart_budgets, "minimum_bounded_robust_counts", only_fixed_profile
    )
    n = 10**30
    costs = (
        (Fraction(3, 4), Fraction(3, 8), Fraction(5, 2)),
        (Fraction(3, 20), Fraction(51, 40), Fraction(5, 2)),
    )
    lower, upper = (Fraction(1, 4),) * 2, (Fraction(3, 4),) * 2
    args = (costs, (1, 1, 1), lower, upper, Fraction(1, n))
    assert minimum_shared_chart_box_counts(*args, 10 * n - 3, shared=0) == (
        2 * n,
        3 * n,
        5 * n,
    )
    assert minimum_shared_chart_box_counts(*args, 10 * n - 4, shared=0) is None


def test_binding_floors_keep_endpoint_mixture_fast_under_a_loose_cap(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    exact = overlapping_chart_budgets.minimum_bounded_robust_counts

    def only_fixed_profile(profiles, *args):
        assert len(profiles) == 1
        return exact(profiles, *args)

    monkeypatch.setattr(
        overlapping_chart_budgets, "minimum_bounded_robust_counts", only_fixed_profile
    )
    n = 10**30
    args = (((10, 20, 12), (4, 26, 21)), (1, 1, 3 * n), (0, 0), (1, 1), Fraction(24, n))
    assert minimum_shared_chart_box_counts(*args, 6 * n, shared=0) == (n, 2 * n, 3 * n)
    assert minimum_shared_chart_box_counts(*args, 3 * n - 3, shared=0) is None


def test_tied_mean_optimum_can_certify_a_large_three_face_budget(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    exact = overlapping_chart_budgets.minimum_bounded_robust_counts

    def only_fixed_profile(profiles, *args):
        assert len(profiles) == 1
        return exact(profiles, *args)

    monkeypatch.setattr(
        overlapping_chart_budgets, "minimum_bounded_robust_counts", only_fixed_profile
    )
    n = 10**30
    costs = ((2, 0, 1), (0, 2, 1))
    lower, upper = (Fraction(1, 4),) * 2, (Fraction(3, 4),) * 2
    target = Fraction(2, n) + Fraction(1, n + 1)
    args = (costs, (1, 1, 1), lower, upper, target)
    assert minimum_shared_chart_box_counts(*args, 3 * n - 2, shared=0) == (n, n, n + 1)
    assert minimum_shared_chart_box_counts(*args, 3 * n - 3, shared=0) is None


def test_tied_mean_optima_can_need_several_row_exchanges(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    exact = overlapping_chart_budgets.minimum_bounded_robust_counts

    def only_fixed_profile(profiles, *args):
        assert len(profiles) == 1
        return exact(profiles, *args)

    monkeypatch.setattr(
        overlapping_chart_budgets, "minimum_bounded_robust_counts", only_fixed_profile
    )
    n = 10**30
    row = (Fraction(3, 2),) * 4 + (Fraction(1, 2),) * 4
    target = Fraction(4, n) + Fraction(4, n + 1)
    args = ((row, row[::-1]), (1,) * 8, (0, 0), (1, 1), target)
    counts = minimum_shared_chart_box_counts(*args, 8 * n - 4, shared=0)
    assert counts is not None
    assert sorted(counts[:4]) == sorted(counts[4:]) == [n, n, n + 1, n + 1]
    assert minimum_shared_chart_box_counts(*args, 8 * n - 5, shared=0) is None


def test_integer_endpoint_gap_checks_the_next_budget():
    n = 10**30
    target = Fraction(4, 2 * n) + Fraction(4, 2 * n + 1) + Fraction(1, n)
    args = (((5, 3, 1), (3, 5, 1)), (1, 1, 1), (0, 0), (1, 1), target)
    assert minimum_shared_chart_box_counts(*args, 5 * n - 2, shared=0) is None
    assert minimum_shared_chart_box_counts(*args, 6 * n, shared=0) == (
        2 * n + 1,
        2 * n + 1,
        n,
    )


def test_a_near_tied_endpoint_design_can_certify_its_large_mixture_budget(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    exact = overlapping_chart_budgets.minimum_bounded_robust_counts

    def only_fixed_profiles(profiles, *args):
        assert len(profiles) == 1
        return exact(profiles, *args)

    monkeypatch.setattr(
        overlapping_chart_budgets, "minimum_bounded_robust_counts", only_fixed_profiles
    )
    n = 10**30
    target = Fraction(5, n) - Fraction(9, 10 * n * n)
    args = (((5, 3, 1), (3, 5, 1)), (1, 1, 1), (0, 0), (1, 1), target)
    assert minimum_shared_chart_box_counts(*args, 5 * n - 2, shared=0) == (
        2 * n,
        2 * n,
        n + 1,
    )
    assert minimum_shared_chart_box_counts(*args, 5 * n - 3, shared=0) is None


def test_a_large_endpoint_budget_can_require_a_multiple_row_transfer(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    exact = overlapping_chart_budgets.minimum_bounded_robust_counts

    def only_fixed_profiles(profiles, *args):
        assert len(profiles) == 1
        return exact(profiles, *args)

    monkeypatch.setattr(
        overlapping_chart_budgets, "minimum_bounded_robust_counts", only_fixed_profiles
    )
    n = 10**30
    profiles = tuple(
        tuple(Fraction(a, 8) for a in row) for row in ((10, 11, 3), (6, 5, 13))
    )
    target = Fraction(3, n) - Fraction(99, 100 * n * n)
    args = (profiles, (1, 1, 1), (0, 0), (1, 1), target)
    counts = minimum_shared_chart_box_counts(*args, 3 * n - 2, shared=0)
    assert counts is not None and sum(counts) == 3 * n + 1
    assert (
        max(sum(c / a for c, a in zip(row, counts, strict=True)) for row in profiles)
        <= target
    )
    assert minimum_shared_chart_box_counts(*args, 3 * n - 3, shared=0) is None


def test_endpoint_tangent_windows_exclude_a_large_infeasible_cap(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    exact = overlapping_chart_budgets.minimum_bounded_robust_counts

    def only_fixed_profiles(profiles, *args):
        assert len(profiles) == 1
        return exact(profiles, *args)

    monkeypatch.setattr(
        overlapping_chart_budgets, "minimum_bounded_robust_counts", only_fixed_profiles
    )
    n = 10**30
    profiles = (
        (Fraction(3, 2), Fraction(3, 2), Fraction(0)),
        (Fraction(1, 2), Fraction(1, 2), Fraction(2)),
    )
    target = Fraction(3, n) - Fraction(3, 4 * n * n)
    args = (profiles, (1, 1, 1), (0, 0), (1, 1), target)
    assert minimum_shared_chart_box_counts(*args, 3 * n - 2, shared=0) is None
    counts = minimum_shared_chart_box_counts(*args, 3 * n - 1, shared=0)
    assert counts is not None and sum(counts) == 3 * n + 2
    assert all(
        sum(c / a for c, a in zip(row, counts, strict=True)) <= target
        for row in profiles
    )


def test_tied_endpoint_gain_parity_excludes_a_mixture_optimum(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    exact = overlapping_chart_budgets.minimum_bounded_robust_counts

    def only_fixed_profiles(profiles, *args):
        assert len(profiles) == 1
        return exact(profiles, *args)

    monkeypatch.setattr(
        overlapping_chart_budgets, "minimum_bounded_robust_counts", only_fixed_profiles
    )
    deviations = tuple(range(-25, 26, 2))
    rows = tuple(tuple(104 + sign * a for a in deviations) for sign in (1, -1))
    assert (
        minimum_shared_chart_box_counts(
            rows, (1,) * 26, (0, 0), (1, 1), 2028, 13, shared=0
        )
        is None
    )


def test_tied_endpoint_branch_residues_exclude_outliers():
    from tools.risk_research.endpoint_marginals import _select_tied_gains

    mixed, size = 1024, 15
    deviations = (*range(-(2 * size - 3), 2 * size - 2, 2), -1000, 1000)
    gains = [
        (Fraction(mixed + value), Fraction(mixed - value), i)
        for i, value in enumerate(deviations)
    ]
    needed = Fraction(mixed * size)
    assert _select_tied_gains(gains, size, needed, needed) is None


def test_grouped_endpoint_slices_certify_the_triangle_and_edge_budget(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    exact_slice = overlapping_chart_budgets._mixture_slice_counts
    examined = []

    def narrowed_slice(fixed, profiles, floors, optimum, target):
        extra = sum(optimum) - sum(floors)
        assert extra < 100
        examined.append(extra)
        return exact_slice(fixed, profiles, floors, optimum, target)

    monkeypatch.setattr(
        overlapping_chart_budgets, "_mixture_slice_counts", narrowed_slice
    )

    first = (
        Fraction(1, 240),
        Fraction(7, 60),
        Fraction(7, 60),
        Fraction(1, 30),
        Fraction(1, 30),
        Fraction(14, 15),
    )
    second = (
        Fraction(3, 80),
        Fraction(1, 20),
        Fraction(1, 20),
        Fraction(3, 10),
        Fraction(3, 10),
        Fraction(2, 5),
    )
    rows, floors, target = (first, second), (1,) * 6, Fraction(1, 1000)
    args = (rows, floors, (0, 0), (1, 1), target)
    result = minimum_shared_chart_box_counts(*args, 10_000, shared=0)
    assert result is not None and sum(result) == 5685
    assert (
        max(sum(a / n for a, n in zip(row, result, strict=True)) for row in rows)
        <= target
    )
    assert minimum_shared_chart_box_counts(*args, 5684 - sum(floors), shared=0) is None
    assert examined


def test_balanced_endpoint_groups_certify_a_large_one_row_gap():
    n = 10**30
    first = (Fraction(3, 2), Fraction(3, 2), Fraction(1, 2), Fraction(1, 2))
    rows, floors = (first, first[::-1]), (1,) * 4
    target = Fraction(4, n) - Fraction(3, 4 * n * n)
    args = (rows, floors, (0, 0), (1, 1), target)
    assert minimum_shared_chart_box_counts(*args, 4 * n - 3, shared=0) is None
    counts = minimum_shared_chart_box_counts(*args, 4 * n - 2, shared=0)
    assert counts is not None and sum(counts) == 4 * n + 2
    assert all(
        sum(c / a for c, a in zip(row, counts, strict=True)) <= target for row in rows
    )


def test_three_endpoint_groups_can_require_changes_on_all_faces():
    n = 10**30
    rows = (
        (Fraction(9, 14), Fraction(5, 14), Fraction(2)),
        (Fraction(19, 14), Fraction(23, 14), Fraction(0)),
    )
    target = Fraction(3, n) - Fraction(99, 100 * n * n)
    args = (rows, (1, 1, 1), (0, 0), (1, 1), target)
    counts = minimum_shared_chart_box_counts(*args, 3 * n - 2, shared=0)
    assert counts is not None and sum(counts) == 3 * n + 1
    assert all(
        sum(c / a for c, a in zip(row, counts, strict=True)) <= target for row in rows
    )
    assert minimum_shared_chart_box_counts(*args, 3 * n - 3, shared=0) is None


def test_duplicate_unrestricted_chart_profiles_keep_the_two_endpoint_solver():
    n = 10**30
    first = (Fraction(3, 2), Fraction(1, 2), Fraction(1))
    second = (Fraction(1, 2), Fraction(3, 2), Fraction(1))
    target = Fraction(2, n) + Fraction(1, n + 1)
    args = ((first, second, first), (1, 1, 1), (0, 0, 0), (1, 1, 1), target)
    assert minimum_shared_chart_box_counts(*args, 3 * n - 2, shared=0) == (n, n, n + 1)
    assert minimum_shared_chart_box_counts(*args, 3 * n - 3, shared=0) is None


@pytest.mark.parametrize("perturbations", [0, 1, 2])
def test_endpoint_tangent_lattice_rejects_a_large_cap_before_slice_search(
    monkeypatch, perturbations
):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected_slice(*args):
        raise AssertionError("The tangent lattice excludes the entire budget.")

    monkeypatch.setattr(
        overlapping_chart_budgets, "_mixture_slice_counts", unexpected_slice
    )
    n = 10**30
    deviations = (-5, 1, 4)
    rows = tuple(
        tuple(1 + Fraction(sign * a, 6) for a in deviations) for sign in (-1, 1)
    )
    rows = tuple(
        (row[0] + Fraction(int(i < perturbations), n**4), *row[1:])
        for i, row in enumerate(rows)
    )
    target = Fraction(3, n) - Fraction(11, 12 * n * n)
    args = (rows, (1, 1, 1), (0, 0), (1, 1), target)
    assert minimum_shared_chart_box_counts(*args, 3 * n - 2, shared=0) is None


def test_fixed_chart_caps_the_single_profile_search_at_a_feasible_total(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    solve = overlapping_chart_budgets.minimum_bounded_robust_counts
    caps = []

    def record(profiles, floors, targets, extra_rows):
        caps.append(extra_rows)
        return solve(profiles, floors, targets, extra_rows)

    monkeypatch.setattr(
        overlapping_chart_budgets, "minimum_bounded_robust_counts", record
    )
    size = 200
    counts = minimum_shared_chart_box_counts(
        ((1,) * size,), (1,) * size, (1,), (1,), 1, 10**35, shared=0
    )
    assert counts == (size,) * size
    assert caps == [size * (size - 1)]


def test_two_face_overlap_rejects_a_tiny_target_under_a_zero_row_allowance(monkeypatch):
    from tools.risk_research import robust_two_face_target

    def unexpected_budget(*args):
        raise AssertionError("The compulsory counts already exceed the cap.")

    monkeypatch.setattr(
        robust_two_face_target, "_feasible_first_counts", unexpected_budget
    )
    rows, floors = ((2, 1), (1, 2)), (1, 1)
    bound = (Fraction(1, 4),) * 2
    assert (
        minimum_shared_chart_box_counts(
            rows,
            floors,
            bound,
            (Fraction(3, 4),) * 2,
            Fraction(1, 10**3000),
            0,
            shared=0,
        )
        is None
    )


def test_equivalent_endpoint_transfers_share_one_probe_per_ordered_pair(monkeypatch):
    from tools.risk_research import endpoint_marginals

    original = endpoint_marginals._best_endpoint_transfer
    probes = []

    def record(*args):
        probes.append(args)
        return original(*args)

    monkeypatch.setattr(endpoint_marginals, "_best_endpoint_transfer", record)
    first = [Fraction(1)] * 128 + [Fraction(2)] * 128
    floors, counts = [1] * 256, [2] * 256
    solve = endpoint_marginals._endpoint_transfer_counts
    assert solve(first, first[::-1], floors, counts, Fraction(1)) is None
    assert len(probes) == 2
    monkeypatch.setattr(endpoint_marginals, "_ENDPOINT_TRANSFER_WORK_LIMIT", 0)
    assert solve(first, first[::-1], floors, counts, Fraction(1)) is None
    assert len(probes) == 2


def test_overlapping_weights_use_only_violated_profiles(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    oracle = overlapping_chart_budgets._minimum_separated_profile_counts
    constraint_counts = []

    def record_profiles(profiles, floors, target, allowance):
        assert len(set(profiles)) == len(profiles)
        constraint_counts.append(len(profiles))
        return oracle(profiles, floors, target, allowance)

    monkeypatch.setattr(
        overlapping_chart_budgets, "_minimum_separated_profile_counts", record_profiles
    )
    rows = ((3, 0, 1), (0, 3, 1), (1, 1, 3))
    assert minimum_chart_box_profile_counts(
        rows, (1,) * 3, (0,) * 3, (Fraction(1, 2),) * 3, 2, 9
    ) == (2, 2, 3)
    assert constraint_counts == [1, 2]


def test_overlapping_weight_separation_matches_integer_enumeration():
    rng = Random(4812)
    for _ in range(90):
        charts = rng.choice((3, 4))
        rows = tuple(tuple(rng.randrange(4) for _ in range(3)) for _ in range(charts))
        floors = tuple(rng.randrange(1, 4) for _ in range(3))
        lower = (0,) * charts
        upper = tuple(rng.choice((1, 2, 3)) for _ in range(charts))
        if sum(upper) < 4:
            continue
        allowance = rng.randrange(8)
        target = Fraction(rng.randrange(1, 12), rng.randrange(1, 5))
        weights = [
            w for w in product(*(range(cap + 1) for cap in upper)) if sum(w) == 4
        ]

        def risk(q, rows=rows, weights=weights):
            scores = [
                sum(Fraction(cost, count) for cost, count in zip(row, q, strict=True))
                for row in rows
            ]
            return max(
                sum(Fraction(w, 4) * s for w, s in zip(weight, scores, strict=True))
                for weight in weights
            )

        feasible = []
        for extra in product(range(allowance + 1), repeat=3):
            if sum(extra) <= allowance:
                counts = tuple(
                    floor + delta for floor, delta in zip(floors, extra, strict=True)
                )
                if risk(counts) <= target:
                    feasible.append(sum(counts))
        found = minimum_chart_box_profile_counts(
            rows,
            floors,
            lower,
            tuple(Fraction(cap, 4) for cap in upper),
            target,
            allowance,
        )
        assert (sum(found) if found is not None else None) == min(
            feasible, default=None
        )
        if found is not None:
            assert risk(found) <= target


def test_separated_two_face_profiles_use_the_exact_row_inverse_at_large_scale():
    n = 10**30
    rows, floors = ((3, 1), (2, 2), (1, 3)), (1, 1)
    lo, hi = (0,) * 3, (Fraction(1, 2),) * 3
    args = (rows, floors, lo, hi, Fraction(1, n))
    assert minimum_chart_box_profile_counts(*args, 8 * n - 2) == (4 * n, 4 * n)
    assert minimum_chart_box_profile_counts(*args, 8 * n - 3) is None


def test_separated_two_face_inverse_enforces_three_independent_constraints(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    inverse = overlapping_chart_budgets._minimum_restricted_two_face_counts
    profile_counts = []

    def record(profiles, *args):
        profile_counts.append(len(profiles))
        return inverse(profiles, *args)

    monkeypatch.setattr(
        overlapping_chart_budgets, "_minimum_restricted_two_face_counts", record
    )
    rows = ((20, 2), (7, 14), (19, 4))
    floors = (3, 6)
    args = rows, floors, (0,) * 3, (1,) * 3, Fraction(1, 100)
    counts = minimum_chart_box_profile_counts(*args, 4364 - sum(floors))
    assert counts == (2380, 1984)
    assert 3 in profile_counts
    assert minimum_chart_box_profile_counts(*args, 4363 - sum(floors)) is None


def test_zero_target_allows_only_zero_risk_on_charts_with_possible_mass():
    rows, floors = ((3, 1), (0, 0), (0, 0)), (2, 3)
    lower = (0, 0, 0)
    assert (
        minimum_chart_box_profile_counts(rows, floors, lower, (0, 1, 1), 0, 0) == floors
    )
    assert (
        minimum_chart_box_profile_counts(rows, floors, lower, (1, 1, 1), 0, 100) is None
    )


def test_separated_profiles_use_the_capped_single_shared_face_solver(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    generic = overlapping_chart_budgets.minimum_bounded_robust_counts

    def unexpected_generic_solver(profiles, *args):
        assert len(profiles) < 3, "The three profiles share only one fitted face."
        return generic(profiles, *args)

    monkeypatch.setattr(
        overlapping_chart_budgets,
        "minimum_bounded_robust_counts",
        unexpected_generic_solver,
    )
    rows = ((1, 1, 0, 0), (1, 0, 1, 0), (2, 0, 0, 1))
    args = rows, (1,) * 4, (0,) * 3, (1,) * 3, Fraction(1, 32)
    from math import ceil

    expected = min(
        x
        + 2 * ceil(1 / (args[-1] - Fraction(1, x)))
        + ceil(1 / (args[-1] - Fraction(2, x)))
        for x in range(65, 401)
    )
    counts = minimum_chart_box_profile_counts(*args, 400)
    assert counts is not None
    assert sum(counts) == expected
    assert all(
        sum(Fraction(cost, count) for cost, count in zip(row, counts, strict=True))
        <= args[-1]
        for row in rows
    )
    assert minimum_chart_box_profile_counts(*args, expected - 5) is None


def test_symmetric_shared_chart_counts_certify_a_large_cap():
    size = 6
    rows = tuple((size, *(int(j == i) for j in range(size))) for i in range(size))
    n = 10**10
    args = (
        rows,
        (1,) * (size + 1),
        (Fraction(1, 12),) * size,
        (Fraction(1, 3),) * size,
        Fraction(2, n),
    )
    extra = 2 * size * n - size - 1
    assert minimum_chart_box_profile_counts(*args, extra) == (size * n, *([n] * size))
    assert minimum_chart_box_profile_counts(*args, extra - 1) is None


def test_unary_cut_leaves_a_large_two_endpoint_problem(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    generic = overlapping_chart_budgets.minimum_bounded_robust_counts

    def only_fixed_profiles(profiles, *args):
        assert len(profiles) == 1, (
            "After applying the unary floor, only two endpoint constraints bind."
        )
        return generic(profiles, *args)

    monkeypatch.setattr(
        overlapping_chart_budgets, "minimum_bounded_robust_counts", only_fixed_profiles
    )
    n = 10**10
    rows = ((0, 0, 0, 10), (3, 1, 2, 0), (1, 3, 2, 0))
    args = rows, (1,) * 4, (0,) * 3, (1,) * 3, Fraction(1, n)
    assert minimum_chart_box_profile_counts(*args, 28 * n - 4) == (
        6 * n,
        6 * n,
        6 * n,
        10 * n,
    )
    assert minimum_chart_box_profile_counts(*args, 28 * n - 5) is None


def test_symmetric_chart_boxes_balance_subtotals_of_multiple_faces(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected_separation(*args):
        raise AssertionError("Identical private blocks admit the symmetric inverse.")

    monkeypatch.setattr(
        overlapping_chart_budgets,
        "_minimum_separated_chart_counts",
        unexpected_separation,
    )
    size = 4
    rows = tuple(
        (4, 16, *(cost for j in range(size) for cost in ((1, 4) if j == i else (0, 0))))
        for i in range(size)
    )
    floors = (1, 2) + (2, 1) * size
    n = 10**8
    args = (
        rows,
        floors,
        (Fraction(1, 8),) * size,
        (Fraction(1, 2),) * size,
        Fraction(6, n),
    )
    extra = 24 * n - sum(floors)
    assert (
        minimum_chart_box_profile_counts(*args, extra)
        == (4 * n, 8 * n) + (n, 2 * n) * size
    )
    assert minimum_chart_box_profile_counts(*args, extra - 1) is None


@pytest.mark.parametrize("interval", [(Fraction(1, 4), 1), (0, Fraction(1, 4))])
def test_symmetric_chart_blocks_with_fixed_weights_use_one_profile(
    monkeypatch, interval
):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected_residue_search(*args):
        raise AssertionError(
            "A singleton weight box has just one combined risk profile."
        )

    monkeypatch.setattr(
        overlapping_chart_budgets,
        "_minimum_symmetric_shared_chart_counts",
        unexpected_residue_search,
    )
    size = 4
    rows = tuple(
        (4, 16, *(cost for j in range(size) for cost in ((1, 4) if j == i else (0, 0))))
        for i in range(size)
    )
    lo, hi = interval
    n = 10**8
    floors = (1,) * 10
    assert minimum_chart_box_profile_counts(
        rows, floors, (lo,) * size, (hi,) * size, Fraction(6, n), 24 * n - 10
    ) == (4 * n, 8 * n, *((n, 2 * n) * size))


def test_symmetric_chart_blocks_accept_the_fitting_floors_immediately(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected_allocation(*args):
        raise AssertionError("The fitting floors already meet the risk target.")

    monkeypatch.setattr(
        overlapping_chart_budgets, "minimum_marginal_allocation", unexpected_allocation
    )
    size = 32
    n = 10**8
    rows = tuple(
        (1, n, *(cost for j in range(size) for cost in ((1, n) if j == i else (0, 0))))
        for i in range(size)
    )
    floors = (1, n) * (size + 1)
    assert (
        minimum_chart_box_profile_counts(
            rows, floors, (0,) * size, (Fraction(1, 2),) * size, 4, 10**18
        )
        == floors
    )


def test_symmetric_chart_blocks_bracket_one_extra_row_below_a_loose_cap(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    original = overlapping_chart_budgets.minimum_marginal_allocation

    def small_subtotal(costs, floors, total):
        assert total <= sum(floors) + 2
        return original(costs, floors, total)

    monkeypatch.setattr(
        overlapping_chart_budgets, "minimum_marginal_allocation", small_subtotal
    )
    size, n = 32, 10**12
    private = Fraction(1, n**2)
    rows = tuple(
        (
            n,
            n,
            *(
                cost
                for j in range(size)
                for cost in ((private, private) if j == i else (0, 0))
            ),
        )
        for i in range(size)
    )
    floors = (n, n) + (1,) * (2 * size)
    target = 1 + Fraction(n, n + 1) + 2 * private
    counts = minimum_chart_box_profile_counts(
        rows, floors, (0,) * size, (Fraction(1, 2),) * size, target, 10**18
    )
    assert counts is not None and sum(counts) == sum(floors) + 1
    assert all(
        sum(cost / count for cost, count in zip(row, counts, strict=True)) <= target
        for row in rows
    )


def test_uniform_chart_budget_rejects_a_large_infeasible_symmetric_cap(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    original = overlapping_chart_budgets._first_true

    def short_residue(left, right, condition):
        assert right <= 1, "The uniform lower bound should exclude all large subtotals."
        return original(left, right, condition)

    monkeypatch.setattr(overlapping_chart_budgets, "_first_true", short_residue)
    size, n = 32, 10**18
    rows = tuple((size, *(int(i == j) for j in range(size))) for i in range(size))
    floors = (1,) * (size + 1)
    cap = 2 * size * n - 1
    assert (
        minimum_chart_box_profile_counts(
            rows,
            floors,
            (0,) * size,
            (Fraction(1, 2),) * size,
            Fraction(2, n),
            cap - sum(floors),
        )
        is None
    )


def test_symmetric_uniform_budget_ignores_unused_fitting_faces(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    inverse = overlapping_chart_budgets._minimum_one_chart_profile

    def require_active_support(costs, floors, *args):
        assert len(costs) == len(floors) == 4
        return inverse(costs, floors, *args)

    monkeypatch.setattr(
        overlapping_chart_budgets, "_minimum_one_chart_profile", require_active_support
    )
    size, n, padding = 3, 10**8, 5000
    rows = tuple(
        (size, *(int(i == j) for j in range(size)), *([0] * padding))
        for i in range(size)
    )
    floors = (1,) * (size + 1 + padding)
    counts = minimum_chart_box_profile_counts(
        rows,
        floors,
        (0,) * size,
        (Fraction(1, 2),) * size,
        Fraction(2, n),
        2 * size * n - size - 1,
    )
    assert counts == (size * n, *([n] * size), *([1] * padding))


def test_proportional_endpoint_profiles_share_a_weighted_subtotal(monkeypatch):
    from tools.risk_research import endpoint_marginals, overlapping_chart_budgets

    original = endpoint_marginals.minimum_marginal_allocation
    weighted_groups = []

    def record(costs, floors, total):
        weighted_groups.append(tuple(costs))
        return original(costs, floors, total)

    monkeypatch.setattr(
        overlapping_chart_budgets, "_endpoint_transfer_counts", lambda *args: None
    )
    monkeypatch.setattr(endpoint_marginals, "minimum_marginal_allocation", record)
    n = 10**30
    first = (Fraction(3, 2), Fraction(6), Fraction(1, 2), Fraction(2))
    second = (Fraction(1, 2), Fraction(2), Fraction(3, 2), Fraction(6))
    rows, floors = (first, second), (1,) * 4
    target = Fraction(6, n) - Fraction(3, 4 * n * n)
    args = (rows, floors, (0, 0), (1, 1), target)
    assert minimum_shared_chart_box_counts(*args, 6 * n - 3, shared=0) is None
    counts = minimum_shared_chart_box_counts(*args, 6 * n - 2, shared=0)
    assert counts is not None and sum(counts) == 6 * n + 2
    assert (Fraction(2), Fraction(8)) in weighted_groups
    assert all(
        sum(c / a for c, a in zip(row, counts, strict=True)) <= target for row in rows
    )


def test_overlapping_chart_separation_splits_disconnected_active_profiles(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected_joint_search(*args):
        raise AssertionError("Disjoint active profiles use separate inverses.")

    monkeypatch.setattr(
        overlapping_chart_budgets, "_minimum_endpoint_counts", unexpected_joint_search
    )
    rows = ((1, 2, 0, 0), (0, 0, 2, 1), (1, 0, 0, 0))
    args = rows, (1,) * 4, (0,) * 3, (1, 1, Fraction(1, 2)), Fraction(1, 10)
    counts = minimum_chart_box_profile_counts(*args, 114)
    assert counts is not None and sum(counts) == 118
    assert minimum_chart_box_profile_counts(*args, 113) is None


def test_overlapping_chart_separation_combines_duplicate_weight_intervals(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    separate = overlapping_chart_budgets._separating_chart_weights

    def grouped(risks, lower, upper):
        assert len(risks) == 2
        assert lower == (Fraction(1, 8),) * 2
        assert upper == (Fraction(3, 4),) * 2
        return separate(risks, lower, upper)

    monkeypatch.setattr(overlapping_chart_budgets, "_separating_chart_weights", grouped)
    rows = ((1, 3), (1, 3), (3, 1), (3, 1))
    lower = (Fraction(1, 8), 0, 0, Fraction(1, 8))
    upper = (Fraction(1, 4), Fraction(1, 2), Fraction(1, 2), Fraction(1, 4))
    n = 10**12
    args = rows, (1, 1), lower, upper, Fraction(1, n)
    assert minimum_chart_box_profile_counts(*args, 8 * n - 2) == (4 * n, 4 * n)
    assert minimum_chart_box_profile_counts(*args, 8 * n - 3) is None



def test_overlapping_chart_caps_tighten_simultaneously_under_dominance(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets
    from tools.risk_research.overlapping_chart_budgets import _dominance_restricted_chart_upper

    active_sizes: list[int] = []
    original = overlapping_chart_budgets._minimum_one_chart_profile

    def single_profile(profile, floors, target, allowance):
        active_sizes.append(len(profile))
        return original(profile, floors, target, allowance)

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_one_chart_profile", single_profile)

    rows = ((8, 5), (4, 7), (4, 5), (4, 4))
    sparse = [tuple((i, Fraction(c)) for i, c in enumerate(row)) for row in rows]
    lower = (Fraction(0), Fraction(0), Fraction(1, 8), Fraction(0))
    upper = (Fraction(3, 8), Fraction(1, 4), Fraction(1, 2), Fraction(1, 2))
    assert _dominance_restricted_chart_upper(sparse, lower, upper) == (
        Fraction(3, 8),
        Fraction(1, 4),
        Fraction(3, 8),
        Fraction(0),
    )
    assert _dominance_restricted_chart_upper(sparse, lower, upper, work_limit=0) == upper

    n = 10**25
    gap = (0,) * 998
    args = tuple(row + gap for row in rows), (1, 1) + (7,) * len(gap), lower, upper, Fraction(11, n)
    assert minimum_chart_box_profile_counts(*args, 2 * n - 2) == (n, n) + (7,) * len(gap)
    assert minimum_chart_box_profile_counts(*args, 2 * n - 3) is None
    assert active_sizes == [2, 2]


def test_dominance_restriction_preserves_exact_worst_chart_risk():
    from tools.risk_research.overlapping_chart_budgets import _dominance_restricted_chart_upper

    rng = Random(438)
    grid = [weights for weights in product(range(5), repeat=4) if sum(weights) == 4]
    for _ in range(200):
        anchor = rng.choice(grid)
        lower = [Fraction(rng.randint(0, w), 4) for w in anchor]
        upper = [Fraction(rng.randint(w, 4), 4) for w in anchor]
        rows = [[Fraction(rng.randrange(5)) for _ in range(3)] for _ in range(4)]
        sparse = [tuple((i, c) for i, c in enumerate(row) if c) for row in rows]
        reduced = _dominance_restricted_chart_upper(sparse, lower, upper)
        assert all(lo <= cap <= hi for lo, cap, hi in zip(lower, reduced, upper, strict=True))

        def weights_in_box(bounds):
            return [
                tuple(Fraction(w, 4) for w in candidate)
                for candidate in grid
                if all(lo <= Fraction(w, 4) <= hi for lo, w, hi in zip(lower, candidate, bounds, strict=True))
            ]

        original, tightened = weights_in_box(upper), weights_in_box(reduced)
        for counts in product((1, 3), repeat=3):
            scores = [sum(c / n for c, n in zip(row, counts, strict=True)) for row in rows]

            def weighted_risk(weights):
                return sum(w * risk for w, risk in zip(weights, scores, strict=True))

            assert max(map(weighted_risk, original)) == max(map(weighted_risk, tightened))



def test_overlapping_chart_dominance_skips_designs_feasible_at_the_floors(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args, **kwargs):
        raise AssertionError("The fitting floors already meet the worst-case target.")

    monkeypatch.setattr(overlapping_chart_budgets, "_dominance_restricted_chart_upper", unexpected)
    rows = [tuple(Fraction(chart + face + 1) for face in range(40)) for chart in range(15)]
    caps = [Fraction(j + 10, 100) for j in range(15)]
    floors = (1,) * 40
    assert minimum_chart_box_profile_counts(rows, floors, [0] * 15, caps, 3000, 0) == floors



def test_two_proportional_chart_families_keep_the_interior_split_breakpoints():
    from tools.risk_research.overlapping_chart_budgets import _two_chart_family_frontier

    rows = tuple(tuple(map(Fraction, row)) for row in ((1, 0), (3, 0), (0, 1), (0, 3)))
    lower = (Fraction(0),) * 4
    upper = (Fraction(1), Fraction(1, 4)) * 2
    assert _two_chart_family_frontier(rows, lower, upper) == (
        (0, Fraction(3, 2)),
        (Fraction(3, 4), Fraction(5, 4)),
        (Fraction(5, 4), Fraction(3, 4)),
        (Fraction(3, 2), 0),
    )
    n = 10**24
    args = rows, (1, 1), lower, upper, Fraction(2, n)
    assert minimum_chart_box_profile_counts(*args, 2 * n - 2) == (n, n)
    assert minimum_chart_box_profile_counts(*args, 2 * n - 3) is None


def test_two_chart_family_frontier_matches_probability_grid_vertices_with_mandatory_weights():
    from tools.risk_research.overlapping_chart_budgets import _two_chart_family_frontier

    rng = Random(906)
    grid = [weights for weights in product(range(5), repeat=5) if sum(weights) == 4]
    for _ in range(100):
        anchor = rng.choice(grid)
        lo = [Fraction(rng.randint(0, w), 4) for w in anchor]
        hi = [Fraction(rng.randint(w, 4), 4) for w in anchor]
        scales = rng.sample(range(1, 10), 4)
        rows = [tuple(map(Fraction, row)) for row in ((1, 2), (1, 2), (2, 1), (2, 1), (0, 0))]
        for i, scale in enumerate(scales):
            rows[i] = tuple(scale * cost for cost in rows[i])
        frontier = _two_chart_family_frontier(rows, lo, hi)
        assert frontier is not None and len(frontier) <= len(rows) + 2
        points = [
            tuple(Fraction(w, 4) for w in candidate)
            for candidate in grid
            if all(a <= Fraction(w, 4) <= b for a, w, b in zip(lo, candidate, hi, strict=True))
        ]
        for x, y in product((1, 2, 5), repeat=2):
            scores = [a / x + b / y for a, b in rows]
            expected = max(sum(w * risk for w, risk in zip(weights, scores, strict=True)) for weights in points)
            assert max(a / x + b / y for a, b in frontier) == expected



def test_overlapping_family_frontier_keeps_cuts_incremental_if_the_mean_fails(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    original = overlapping_chart_budgets.minimum_bounded_robust_counts

    def bounded(profiles, *args, **kwargs):
        assert len(profiles) < 3
        return original(profiles, *args, **kwargs)

    monkeypatch.setattr(overlapping_chart_budgets, "minimum_bounded_robust_counts", bounded)
    exact = overlapping_chart_budgets._minimum_separated_profile_counts
    cuts = []

    def count_first_cut(profiles, *args):
        cuts.append(tuple(profiles))
        return exact(profiles, *args)

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", count_first_cut)
    n = 10**24
    rows = ((55, Fraction(11, 20), Fraction(11, 20)), (45, Fraction(9, 20), Fraction(9, 20)), (36, 4, 4))
    lower, upper = (0, 0, 0), (Fraction(1, 2), 1, 1)
    args = rows, (1, 1, 1), lower, upper, Fraction(10, n)
    assert minimum_chart_box_profile_counts(*args, 10 * n - 3) == (6 * n, 2 * n, 2 * n)
    assert cuts.count(cuts[0]) == 1
    assert minimum_chart_box_profile_counts(*args, 10 * n - 4) is None



def test_proportional_family_floor_ties_keep_the_original_separating_cut(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    original = overlapping_chart_budgets._minimum_separated_profile_counts
    seen = []

    def trace(profiles, *args):
        seen.append(profiles)
        return original(profiles, *args)

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", trace)
    n = 10**24
    a, b = (2, 0, 12), (0, 8, 6)
    scaled = tuple(Fraction(999, 1000) * c for c in a)
    args = (a, b, scaled), (1, 1, 1), (0, 0, 0), (Fraction(1, 2), Fraction(3, 4), 1), Fraction(6, n)
    assert minimum_chart_box_profile_counts(*args, 6 * n - 3) == (n, 2 * n, 3 * n)
    assert seen == [((Fraction(1), Fraction(4), Fraction(9)),)]



def test_dominant_chart_box_resolves_before_constructing_family_breakpoints(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args, **kwargs):
        raise AssertionError("Dominance leaves only one worst-case profile.")

    monkeypatch.setattr(overlapping_chart_budgets, "_two_chart_family_frontier", unexpected)
    rows = ((4, 4), (3, 3), (1, 2))
    assert minimum_chart_box_profile_counts(rows, (1, 1), (0, 0, 0), (1, 1, Fraction(1, 3)), 4, 1) is None


def test_repeated_disjoint_proportional_families_balance_the_exact_row_budget():
    scale = 10**24
    rows = []
    for i in range(3):
        for coefficient in (Fraction(1, 3), Fraction(3, 10)):
            row = [Fraction(0)] * 6
            row[2 * i : 2 * i + 2] = [coefficient, coefficient]
            rows.append(row)
    lower = (0,) * 6
    upper = (Fraction(1, 5), Fraction(1)) * 3
    target = Fraction(16, 25 * scale)
    args = rows, (1,) * 6, lower, upper, target
    assert minimum_chart_box_profile_counts(*args, 6 * scale - 6) == (scale,) * 6
    assert minimum_chart_box_profile_counts(*args, 6 * scale - 7) is None


def test_balanced_family_allocation_agrees_with_exhaustive_counts():
    rng = Random(5274)
    for _ in range(20):
        coefficients = (rng.randint(1, 5), rng.randint(1, 5))
        local_floors = (rng.randint(1, 3), rng.randint(1, 3))
        orders = ((0, 1), (1, 0), (0, 1))
        floors = tuple(local_floors[i] for order in orders for i in order)
        rows = []
        scales = (1, rng.randint(2, 4))
        for family, order in enumerate(orders):
            for scale in scales:
                row = [0] * 6
                row[2 * family : 2 * family + 2] = [scale * coefficients[i] for i in order]
                rows.append(row)
        lower = (Fraction(1, 24), Fraction(1, 12)) * 3
        upper = (Fraction(1, 3), Fraction(1, 2)) * 3

        def risk(counts):
            scores = [sum(Fraction(c, n) for c, n in zip(row, counts, strict=True)) for row in rows]
            weights = list(lower)
            left = 1 - sum(lower)
            for j in sorted(range(len(rows)), key=scores.__getitem__, reverse=True):
                added = min(left, upper[j] - lower[j])
                weights[j] += added
                left -= added
            return sum(w * value for w, value in zip(weights, scores, strict=True))

        allowance = 4
        target = risk([floor + int(i % 2 == 0) for i, floor in enumerate(floors)])
        exact = min(
            sum(rows_used)
            for extra in product(range(allowance + 1), repeat=6)
            if sum(extra) <= allowance
            if risk(rows_used := tuple(floor + add for floor, add in zip(floors, extra, strict=True))) <= target
        )
        actual = minimum_chart_box_profile_counts(rows, floors, lower, upper, target, allowance)
        assert actual is not None and sum(actual) == exact and risk(actual) <= target



def test_repeated_chart_families_bracket_near_the_optimum_under_a_loose_cap(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    original = overlapping_chart_budgets.minimum_marginal_allocation

    def allocate(coefficients, floors, total):
        assert total <= 3
        return original(coefficients, floors, total)

    monkeypatch.setattr(overlapping_chart_budgets, "minimum_marginal_allocation", allocate)
    rows = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    args = rows, (1, 1, 1), (0, 0, 0), (Fraction(3, 4),) * 3, Fraction(1, 2)
    assert minimum_chart_box_profile_counts(*args, 10**300) == (2, 2, 2)



def test_unrestricted_unary_chart_families_use_direct_count_bounds(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args):
        raise AssertionError("Unary constraints with unrestricted weights invert directly.")

    monkeypatch.setattr(overlapping_chart_budgets, "minimum_symmetric_chart_family_counts", unexpected)
    n = 10**100
    args = ((1, 0, 0), (0, 1, 0), (0, 0, 1)), (1, 1, 1), (0, 0, 0), (1, 1, 1), Fraction(1, n)
    assert minimum_chart_box_profile_counts(*args, 3 * n - 3) == (n,) * 3
    assert minimum_chart_box_profile_counts(*args, 3 * n - 4) is None



def test_repeated_chart_family_detection_ignores_unused_fitting_faces(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args, **kwargs):
        raise AssertionError("Sparse symmetry applies without dense dominance probing.")

    monkeypatch.setattr(overlapping_chart_budgets, "_dominance_restricted_chart_upper", unexpected)
    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", unexpected)
    n, unused = 10**24, 11000
    rows = []
    for i in range(3):
        for coefficient in (Fraction(1, 3), Fraction(3, 10)):
            row = [Fraction(0)] * (6 + unused)
            row[2 * i : 2 * i + 2] = [coefficient, coefficient]
            rows.append(row)
    args = rows, (1,) * (6 + unused), (0,) * 6, (Fraction(1, 5), 1) * 3, Fraction(16, 25 * n)
    assert minimum_chart_box_profile_counts(*args, 6 * n - 6) == (n,) * 6 + (1,) * unused



def test_repeated_chart_families_reject_impossible_caps_before_the_local_inverse(monkeypatch):
    from tools.risk_research import symmetric_chart_families

    def unexpected(*args):
        raise AssertionError("The normalized common profile already proves the cap is infeasible.")

    monkeypatch.setattr(symmetric_chart_families, "_minimum_target_risk_budget", unexpected)
    rows = ((1, 1, 0, 0, 0, 0), (0, 0, 1, 1, 0, 0), (0, 0, 0, 0, 1, 1))
    cap = 10**300
    args = rows, (1,) * 6, (0,) * 3, (Fraction(3, 4),) * 3, Fraction(1, cap**2)
    assert minimum_chart_box_profile_counts(*args, cap) is None


def test_partial_dominance_trimming_preserves_the_original_family_symmetry(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def partial(*args):
        return (Fraction(0),) + (Fraction(1),) * 5

    def unexpected(*args):
        raise AssertionError("The untrimmed chart box admits an exact balanced inverse.")

    monkeypatch.setattr(overlapping_chart_budgets, "_dominance_restricted_chart_upper", partial)
    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", unexpected)
    rows = []
    for i in range(3):
        for cost in (1, 2):
            row = [0] * 6
            row[2 * i : 2 * i + 2] = [cost, cost]
            rows.append(row)
    n = 10**20
    args = rows, (1,) * 6, (0,) * 6, (1,) * 6, Fraction(4, n)
    assert minimum_chart_box_profile_counts(*args, 6 * n - 6) == (n,) * 6



def test_repeated_chart_families_respect_a_tight_cap_above_huge_floors(monkeypatch):
    from tools.risk_research import symmetric_chart_families

    def unexpected(*args, **kwargs):
        raise AssertionError("Even raising every face by one row cannot pass the target.")

    monkeypatch.setattr(symmetric_chart_families, "_minimum_target_risk_budget", unexpected)
    floor = 2**8192
    rows = ((1, 2, 3, 0, 0, 0, 0, 0, 0), (0, 0, 0, 1, 2, 3, 0, 0, 0), (0, 0, 0, 0, 0, 0, 1, 2, 3))
    args = rows, (floor,) * 9, (0,) * 3, (Fraction(3, 4),) * 3, Fraction(3, floor)
    assert minimum_chart_box_profile_counts(*args, 1) is None


def test_fixed_budget_inverse_reports_infeasibility_before_unpermitted_allocations(monkeypatch):
    from tools.risk_research import target_risk_budget

    original = target_risk_budget.minimum_marginal_allocation
    floors = [1, 3]
    costs = [Fraction(1), Fraction(4)]
    target = Fraction(11, 10)
    cap = 8

    def allocate(coefficients, lower, total):
        assert total <= cap
        return original(coefficients, lower, total)

    monkeypatch.setattr(target_risk_budget, "minimum_marginal_allocation", allocate)
    assert target_risk_budget._minimum_target_risk_budget(costs, floors, target, total_cap=cap) == cap + 1
    assert target_risk_budget._minimum_target_risk_budget(costs, floors, Fraction(17, 15), total_cap=cap) == cap


def test_repeated_proportional_families_can_share_a_common_fitting_block():
    n = 10**12
    rows = [
        (3 * scale,) + tuple(scale if j == i else 0 for j in range(3))
        for i in range(3)
        for scale in (2, 1)
    ]
    floors = (1,) * 4
    bounds = (0,) * 6, (Fraction(1, 5), Fraction(1)) * 3
    args = rows, floors, *bounds, Fraction(16, 5 * n)
    assert minimum_chart_box_profile_counts(*args, 6 * n - 4) == (3 * n, n, n, n)
    assert minimum_chart_box_profile_counts(*args, 6 * n - 5) is None



def test_repeated_families_with_shared_blocks_agree_with_exhaustive_counts():
    rng = Random(1652)
    lower = (Fraction(1, 24), Fraction(1, 12)) * 3
    upper = (Fraction(1, 3), Fraction(1, 2)) * 3
    allowance = 5
    for _ in range(20):
        common = (rng.randint(1, 5), rng.randint(1, 5))
        private = rng.randint(1, 5)
        floors = (rng.randint(1, 3), rng.randint(1, 3)) + (rng.randint(1, 3),) * 3
        scales = (1, rng.randint(2, 5))
        rows = [
            tuple(scale * c for c in common) + tuple(scale * private if j == i else 0 for j in range(3))
            for i in range(3)
            for scale in scales
        ]

        def risk(counts):
            scores = [sum(Fraction(c, n) for c, n in zip(row, counts, strict=True)) for row in rows]
            weights = list(lower)
            left = 1 - sum(lower)
            for j in sorted(range(len(rows)), key=scores.__getitem__, reverse=True):
                added = min(left, upper[j] - lower[j])
                weights[j] += added
                left -= added
            return sum(w * value for w, value in zip(weights, scores, strict=True))

        target = risk(tuple(floor + add for floor, add in zip(floors, (1, 1, 0, 1, 0), strict=True)))
        exact = min(
            sum(counts)
            for extra in product(range(allowance + 1), repeat=5)
            if sum(extra) <= allowance
            if risk(counts := tuple(floor + d for floor, d in zip(floors, extra, strict=True))) <= target
        )
        result = minimum_chart_box_profile_counts(rows, floors, lower, upper, target, allowance)
        assert result is not None and sum(result) == exact and risk(result) <= target



def test_shared_chart_family_support_rejects_inconsistent_intersections_early():
    from tools.risk_research.symmetric_chart_families import symmetric_chart_families

    def profiles():
        for support in ((0, 1), (0, 2), (1, 2)):
            yield tuple((i, Fraction(1)) for i in support)
        raise AssertionError("A later support cannot restore a common intersection.")

    assert symmetric_chart_families(profiles(), [1] * 4, [Fraction(0)] * 4, [Fraction(1)] * 4) is None



def test_shared_chart_family_averaged_bracket_can_need_all_equalization_rows():
    from tools.risk_research.target_risk_budget import minimum_target_risk_budget

    common_floor = 10**6
    strong = ((1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 1))
    rows = tuple(tuple(Fraction(cost) * scale for cost in row) for row in strong for scale in (1, Fraction(1, 2)))
    floors = (common_floor, 4, 4, 4)
    target = Fraction(1, common_floor) + Fraction(7, 30)
    averaged = [Fraction(1), *([Fraction(1, 3)] * 3)]
    assert minimum_target_risk_budget(averaged, floors, target) == sum(floors) + 1
    args = rows, floors, (0,) * 6, (Fraction(3, 4), Fraction(1, 5)) * 3, target
    assert minimum_chart_box_profile_counts(*args, 3) == (common_floor, 5, 5, 5)
    assert minimum_chart_box_profile_counts(*args, 2) is None



def test_shared_chart_average_witness_can_certify_before_any_residue_search(monkeypatch):
    from tools.risk_research import symmetric_chart_families

    def unexpected(*args, **kwargs):
        raise AssertionError("The averaged optimum is already robust.")

    monkeypatch.setattr(symmetric_chart_families, "_minimum_shared_family_risk", unexpected)
    size, n = 4, 10**20
    rows = []
    for family in range(1, size + 1):
        for scale in (1, 2):
            row = [3 * scale] + [0] * size
            row[family] = scale
            rows.append(row)
    floors = (1,) + (10 * n,) * size
    target = 2 * (Fraction(3, n) + Fraction(1, 10 * n))
    args = rows, floors, (0,) * len(rows), (Fraction(3, 4),) * len(rows), target
    assert minimum_chart_box_profile_counts(*args, n - 1) == (n,) + floors[1:]
    assert minimum_chart_box_profile_counts(*args, n - 2) is None


def test_mixed_scale_chart_families_certify_the_exact_row_budget(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets, symmetric_chart_families

    def unexpected(*args):
        raise AssertionError("Repeated chart blocks have an exact inverse.")

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", unexpected)
    monkeypatch.setattr(symmetric_chart_families, "_minimum_shared_family_risk", unexpected)
    n = 10**8
    rows = []
    for family in range(1, 4):
        for common, private in ((4, 1), (1, 4)):
            row = [common, 0, 0, 0]
            row[family] = private
            rows.append(row)
    # With equal counts n, every chart has risk 5/n. An admissible mean
    # puts weight 1/12 on the first type, uniformly within each type.
    # Its four coefficients are all 5/4, which needs at least 4*n rows.
    args = rows, [1] * 4, [0] * 6, [Fraction(2, 3)] * 6, Fraction(5, n)
    assert minimum_chart_box_profile_counts(*args, 10**100) == (n,) * 4
    assert minimum_chart_box_profile_counts(*args, 4 * n - 5) is None



def test_mixed_scale_families_keep_an_original_certifying_cut(monkeypatch):
    from tools.risk_research import symmetric_chart_families

    def unexpected(*args):
        raise AssertionError("The first separating cut certifies the exact budget.")

    monkeypatch.setattr(symmetric_chart_families, "_minimum_averaged_family_budget", unexpected)
    rows = [(4, 1, 0, 0), (1, 4, 0, 0), (4, 0, 1, 0), (1, 0, 4, 0), (4, 0, 0, 1), (1, 0, 0, 4)]
    floors = (1, 2, 2, 2)
    lower = (0, Fraction(11, 36)) * 3
    upper = (Fraction(1, 36), Fraction(1, 2)) * 3
    n = 2**64
    args = rows, floors, lower, upper, Fraction(5, n)
    assert minimum_chart_box_profile_counts(*args, 4 * n - 7) == (n,) * 4
    assert minimum_chart_box_profile_counts(*args, 4 * n - 8) is None


def test_mixed_scale_chart_budgets_match_exhaustive_counts_with_paired_intervals():
    from itertools import combinations_with_replacement

    rows = []
    for family in range(3):
        for common, private in ((4, 1), (1, 4)):
            row = [common, 2 * common, 0, 0, 0, 0, 0, 0]
            coefficients = (private, 3 * private)
            row[2 + 2 * family : 4 + 2 * family] = coefficients[::-1] if family == 1 else coefficients
            rows.append(row)
    floors = [2, 3, 1, 2, 2, 1, 1, 2]
    lower = [Fraction(1, 12), Fraction(0)] * 3
    upper = [Fraction(1, 4), Fraction(1, 3)] * 3

    def risk(counts):
        values = [sum((Fraction(c, n) for c, n in zip(row, counts, strict=True)), Fraction(0)) for row in rows]
        value = sum((weight * score for weight, score in zip(lower, values, strict=True)), Fraction(0))
        remaining = 1 - sum(lower)
        for i in sorted(range(len(rows)), key=values.__getitem__, reverse=True):
            weight = min(remaining, upper[i] - lower[i])
            value += weight * values[i]
            remaining -= weight
        return value

    for budget in (1, 2, 4):
        best = None
        for added in combinations_with_replacement(range(len(floors)), budget):
            counts = floors.copy()
            for i in added:
                counts[i] += 1
            value = risk(counts)
            best = value if best is None else min(best, value)
        assert best is not None
        result = minimum_chart_box_profile_counts(rows, floors, lower, upper, best, budget)
        assert minimum_chart_box_profile_counts(rows, floors, lower, upper, best, budget - 1) is None
        assert result is not None and sum(result) == sum(floors) + budget
        assert risk(result) == best



@pytest.mark.parametrize(
    ("size", "scales", "target", "unused"),
    [(3, ((0, 5), (4, 1)), 5, 0), (3, ((0, 5), (4, 1)), 5, 11_000), (2, ((1, 3), (3, 1)), 4, 0)],
)
def test_mixed_scale_solver_accepts_optional_common_coefficients_and_two_families(monkeypatch, size, scales, target, unused):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args, **kwargs):
        raise AssertionError("Repeated mixed-scale families admit a direct exact inverse.")

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", unexpected)
    rows = []
    for i in range(1, size + 1):
        for common, private in scales:
            row = [common] + [0] * (size + unused)
            row[i] = private
            rows.append(row)
    n = 100
    floors = [1] * (size + 1 + unused)
    cap = (size + 1) * (n - 1)
    upper = [Fraction(2, 3)] * (2 * size)
    args = rows, floors, [0] * (2 * size), upper, Fraction(target, n)
    assert minimum_chart_box_profile_counts(*args, 10**100) == (n,) * (size + 1) + (1,) * unused
    assert minimum_chart_box_profile_counts(*args, cap - 1) is None



def test_mixed_scale_budget_rejects_obviously_impossible_caps_before_bisection(monkeypatch):
    from tools.risk_research import symmetric_chart_families

    def unexpected(*args, **kwargs):
        raise AssertionError("The optimistic cap already proves infeasibility.")

    monkeypatch.setattr(symmetric_chart_families, "_minimum_averaged_family_budget", unexpected)
    rows = []
    for i in range(1, 4):
        for common, private in ((4, 1), (1, 4)):
            row = [common, 0, 0, 0]
            row[i] = private
            rows.append(row)
    cap = 10**30
    args = rows, [1] * 4, [0] * 6, [Fraction(2, 3)] * 6, Fraction(1, cap**2)
    assert minimum_chart_box_profile_counts(*args, cap) is None


def test_two_disjoint_chart_orbits_have_an_exact_large_row_budget(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args, **kwargs):
        raise AssertionError("The two exchangeable types share one exact box inverse.")

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", unexpected)
    rows = []
    for family, cost in enumerate((1, 1, 4, 4, 4)):
        row = [0] * 10
        row[2 * family : 2 * family + 2] = [cost, cost]
        rows.append(row)
    n = 10**7
    # Invariant weights (1/14, 1/14, 2/7, 2/7, 2/7) certify the
    # exact total by Cauchy equality at (n within A, 4*n within B).
    args = rows, (1,) * 10, (0,) * 5, (Fraction(1, 4),) * 2 + (Fraction(1, 2),) * 3, Fraction(2, n)
    assert minimum_chart_box_profile_counts(*args, 28 * n - 10) == (n,) * 4 + (4 * n,) * 6
    assert minimum_chart_box_profile_counts(*args, 28 * n - 11) is None


def test_disjoint_orbits_can_need_more_rows_than_the_averaged_budget(monkeypatch):
    from tools.risk_research import symmetric_chart_families

    searched = []
    original = symmetric_chart_families._minimum_shared_family_risk

    def trace(total, stride, risk):
        searched.append(stride)
        return original(total, stride, risk)

    monkeypatch.setattr(symmetric_chart_families, "_minimum_shared_family_risk", trace)
    rows = [tuple(cost if j == i else 0 for j in range(5)) for i, cost in enumerate((1, 1, 2, 2, 2))]
    args = rows, (1,) * 5, (0,) * 5, (Fraction(2, 3),) * 5, Fraction(5, 3)
    assert minimum_chart_box_profile_counts(*args, 1) is None
    answer = minimum_chart_box_profile_counts(*args, 2)
    assert answer is not None and sum(answer) == 7
    assert sorted(answer[2:]) == [1, 2, 2]
    assert searched and set(searched) == {6}


def test_unrestricted_unary_chart_orbits_keep_the_direct_inverse(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args):
        raise AssertionError("Unrestricted disjoint profiles invert directly.")

    monkeypatch.setattr(overlapping_chart_budgets, "minimum_two_orbit_chart_counts", unexpected)
    n = 10**30
    rows = [(1, 0, 0), (0, 2, 0), (0, 0, 2)]
    args = rows, (1,) * 3, (0,) * 3, (1,) * 3, Fraction(1, n)
    assert minimum_chart_box_profile_counts(*args, 5 * n - 3) == (n, 2 * n, 2 * n)
    assert minimum_chart_box_profile_counts(*args, 5 * n - 4) is None


def test_disjoint_chart_orbits_reject_an_impossible_cap_before_bisection(monkeypatch):
    from tools.risk_research import symmetric_chart_families

    def unexpected(*args):
        raise AssertionError("The optimistic score already proves this cap infeasible.")

    monkeypatch.setattr(symmetric_chart_families, "_minimum_averaged_family_budget", unexpected)
    rows = [(1, 0, 0), (0, 2, 0), (0, 0, 2)]
    cap = 10**20
    args = rows, (1,) * 3, (0,) * 3, (Fraction(2, 3),) * 3, Fraction(1, cap**2)
    assert minimum_chart_box_profile_counts(*args, cap) is None


def test_unrestricted_multi_face_orbits_keep_the_direct_inverse(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args, **kwargs):
        raise AssertionError("Unrestricted disjoint components invert separately.")

    monkeypatch.setattr(overlapping_chart_budgets, "minimum_two_orbit_chart_counts", unexpected)
    small, large, n = 2, 89, 10**10
    size = small + large
    rows = [[int(i == f // 2) for f in range(2 * size)] for i in range(size)]
    floors = (1,) * (2 * small) + (n,) * (2 * large)
    target = Fraction(2, n) + Fraction(small - 1, small * n * (n - 1))
    assert minimum_chart_box_profile_counts(
        rows, floors, (0,) * size, (1,) * size, target, 2 * small * (n - 1)
    ) == (n,) * (2 * size)


def test_disjoint_chart_orbits_keep_the_first_cut_cap_certificate(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args, **kwargs):
        raise AssertionError("The first separating profile already proves the cap infeasible.")

    monkeypatch.setattr(overlapping_chart_budgets, "minimum_two_orbit_chart_counts", unexpected)
    rows = [(1, 0, 0), (0, 2, 0), (0, 0, 2)]
    cap = 10**30
    assert minimum_chart_box_profile_counts(rows, (1,) * 3, (0,) * 3, (Fraction(2, 3),) * 3, Fraction(3, cap), cap) is None


def test_capped_orbits_at_their_floors_leave_independent_direct_constraints(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args):
        raise AssertionError("The upper-one charts are the only binding constraints.")

    monkeypatch.setattr(overlapping_chart_budgets, "minimum_two_orbit_chart_counts", unexpected)
    binding, inactive, n = 2, 251, 10**12
    size = binding + inactive
    costs = (Fraction(1),) * binding + (Fraction(1, binding * n + 1),) * inactive
    rows = [[cost if i == j else Fraction(0) for j in range(size)] for i, cost in enumerate(costs)]
    upper = (Fraction(1),) * binding + (Fraction(1, 2),) * inactive
    target = (Fraction(binding - 1, n) + Fraction(1, n - 1)) / binding
    assert minimum_chart_box_profile_counts(
        rows, (1,) * size, (0,) * size, upper, target, binding * (n - 1)
    ) == (n,) * binding + (1,) * inactive


def test_disjoint_orbit_solver_can_use_separation_when_residues_are_too_wide(monkeypatch):
    from tools.risk_research import symmetric_chart_families

    def wide(*args):
        raise symmetric_chart_families._TwoOrbitResidueWorkLimit

    monkeypatch.setattr(symmetric_chart_families, "_check_two_orbit_residue_work", wide)
    rows = [tuple(cost if j == i else 0 for j in range(5)) for i, cost in enumerate((1, 1, 2, 2, 2))]
    args = rows, (1,) * 5, (0,) * 5, (Fraction(2, 3),) * 5, Fraction(5, 3)
    assert minimum_chart_box_profile_counts(*args, 1) is None
    actual = minimum_chart_box_profile_counts(*args, 2)
    assert actual is not None and sum(actual) == 7


@pytest.mark.parametrize("unused", [(), (7, 9)])
def test_unrestricted_heterogeneous_shared_chart_budgets_follow_private_row_drops(unused):
    rows: list[tuple[int | Fraction, ...]] = [
        (Fraction(3, 2), 2, 0, 0),
        (Fraction(3, 2), 0, 1, 0),
        (Fraction(1, 4), 0, 0, Fraction(1, 2)),
    ]
    # Rounding the relaxed minimum costs nine rows. At the next
    # private budget drop, four common rows give an eight-row design.
    profiles = [(*row, *(0,) * len(unused)) for row in rows]
    args = profiles, (1,) * 4 + unused, (0,) * 3, (1,) * 3, Fraction(7, 5)
    assert minimum_chart_box_profile_counts(*args, 4) == (4, 2, 1, 1) + unused
    assert minimum_chart_box_profile_counts(*args, 3) is None


def test_unrestricted_heterogeneous_shared_chart_budgets_certify_large_totals():
    n = 3 * 10**35
    rows = [(1, 1, 0, 0), (1, 0, 3, 0), (1, 0, 0, 5)]
    args = rows, (1,) * 4, (0,) * 3, (1,) * 3, Fraction(1, n)
    assert minimum_chart_box_profile_counts(*args, 16 * n - 4) == (4 * n, 4 * n // 3, 4 * n, 20 * n // 3)
    assert minimum_chart_box_profile_counts(*args, 16 * n - 5) is None


@pytest.mark.parametrize("private_only", [False, True])
def test_unrestricted_shared_layout_accepts_binding_common_only_charts(
    monkeypatch, private_only
):
    from tools.risk_research import (
        overlapping_chart_budgets,
        unrestricted_chart_families,
    )

    n = 10**30
    rows: list[tuple[int, ...]] = [
        (3, 3, 0, 0, 0),
        (1, 1, 1, 0, 0),
        (1, 1, 0, 3, 0),
        (1, 1, 0, 0, 5),
        (2, 2, 0, 0, 0),
    ]
    expected: tuple[int, ...] = (6 * n, 6 * n, 3 * n // 2, 9 * n // 2, 15 * n // 2)
    if private_only:
        rows = [(0, 0, 0, 0, 0, 2), *(row + (0,) for row in rows)]
        expected += (2 * n,)

    def unexpected(*args, **kwargs):
        raise AssertionError("The common-only charts impose a minimum common subtotal.")

    monkeypatch.setattr(
        overlapping_chart_budgets, "_minimum_separated_profile_counts", unexpected
    )
    profiles = [
        tuple((i, Fraction(cost)) for i, cost in enumerate(row) if cost) for row in rows
    ]
    lower, upper = [Fraction(0)] * len(rows), [Fraction(1)] * len(rows)
    layout = unrestricted_chart_families.unrestricted_shared_chart_layout(
        profiles, lower, upper
    )
    assert layout is not None and layout[0] == (0, 1) and layout[3] == 6
    malformed = [*profiles, ((0, Fraction(2)), (1, Fraction(1)))]
    assert (
        unrestricted_chart_families.unrestricted_shared_chart_layout(
            malformed, lower + [Fraction(0)], upper + [Fraction(1)]
        )
        is None
    )

    args = rows, (1,) * len(expected), lower, upper, Fraction(1, n)
    allowance = sum(expected) - len(expected)
    assert minimum_chart_box_profile_counts(*args, allowance) == expected
    assert minimum_chart_box_profile_counts(*args, allowance - 1) is None


def test_unrestricted_shared_layout_handles_ambiguous_common_only_support():
    n = 10**20
    rows = [(0, 0, 1), (1, 1, 1), (3, 3, 0)]
    args = rows, (1, 1, 1), (0, 0, 0), (1, 1, 1), Fraction(1, n)
    assert minimum_chart_box_profile_counts(*args, 27 * n // 2 - 3) == (
        6 * n,
        6 * n,
        3 * n // 2,
    )
    assert minimum_chart_box_profile_counts(*args, 27 * n // 2 - 4) is None


def test_chart_dominance_tries_the_highest_priorities_before_the_work_cutoff():
    from tools.risk_research.overlapping_chart_budgets import _dominance_restricted_chart_upper

    rows: list[tuple[int | Fraction, ...]] = [
        *((Fraction(i, 204), Fraction(51 - i, 204), 0, 0, 0) for i in range(1, 51)),
        (Fraction(1, 4), Fraction(1, 4), 1, 0, 0),
        (Fraction(1, 4), Fraction(1, 4), 0, 3, 0),
        (Fraction(1, 4), Fraction(1, 4), 0, 0, 5),
    ]
    profiles = [tuple((i, Fraction(cost)) for i, cost in enumerate(row) if cost) for row in rows]
    lower, upper = [Fraction(0)] * len(rows), [Fraction(1)] * len(rows)
    assert _dominance_restricted_chart_upper(profiles, lower, upper) == (Fraction(0),) * 50 + (Fraction(1),) * 3
    args = rows, (1,) * 5, lower, upper, Fraction(1, 3000)
    assert minimum_chart_box_profile_counts(*args, 47_995) == (6000, 6000, 4000, 12000, 20000)

    antichain = [(0, 0, 0, 0, 0, 100 + i, 300 - 2 * i) for i in range(100)]
    extended = [*antichain, *(row + (0, 0) for row in rows)]
    floors = (1,) * 5 + (3_000_000,) * 2
    lower, upper = [Fraction(0)] * len(extended), [Fraction(1)] * len(extended)
    assert minimum_chart_box_profile_counts(extended, floors, lower, upper, Fraction(1, 3000), 47_995) == (
        6000, 6000, 4000, 12000, 20000, 3_000_000, 3_000_000
    )


def test_mixed_support_dominance_keeps_the_full_comparison_allowance():
    from tools.risk_research.overlapping_chart_budgets import _dominance_restricted_chart_upper

    rows: list[tuple[int | Fraction, ...]] = [
        *((Fraction(50 + i, 50), Fraction(99 - i, 50), 1, 0, 0) for i in range(50)),
        *((Fraction(1, 4), Fraction(1, 4), 8 + Fraction(i, 10), 0, 0) for i in range(50)),
        (Fraction(1, 4), Fraction(1, 4), 20, 0, 0),
        (2, 2, 1, 0, 0),
        (Fraction(1, 4), Fraction(1, 4), 0, 3, 0),
        (Fraction(1, 4), Fraction(1, 4), 0, 0, 5),
    ]
    profiles = [tuple((i, Fraction(cost)) for i, cost in enumerate(row) if cost) for row in rows]
    lower, upper = [Fraction(0)] * len(rows), [Fraction(1)] * len(rows)
    caps = _dominance_restricted_chart_upper(profiles, lower, upper)
    assert caps == (Fraction(0),) * 100 + (Fraction(1),) * 4
    target = Fraction(1, 100)
    args = rows, (1,) * 5, lower, upper, target
    result = minimum_chart_box_profile_counts(*args, 4013)
    assert result is not None and sum(result) == 4018
    assert all(sum(Fraction(c, n) for c, n in zip(row, result, strict=True)) <= target for row in rows)
    assert minimum_chart_box_profile_counts(*args, 4012) is None


def test_sparse_dominance_keeps_the_original_candidate_order():
    rows: list[tuple[int | Fraction, ...]] = [
        (1, 2, 2, 0, 0),
        *((Fraction(1, 2), 1 + Fraction(i, 200), 0, 0, 0) for i in range(200)),
        *((3 + Fraction(i, 100), 1 - Fraction(i, 400), 1 - Fraction(i, 400), 0, 0) for i in range(200)),
        (1, 0, 0, 3, 0),
        (1, 0, 0, 0, 5),
    ]
    target = Fraction(1, 1000)
    args = rows, (1,) * 5, (0,) * len(rows), (1,) * len(rows), target
    result = minimum_chart_box_profile_counts(*args, 25_328)
    assert result is not None and sum(result) == 25_333
    assert all(sum(Fraction(c, n) for c, n in zip(row, result, strict=True)) <= target for row in rows)
    assert minimum_chart_box_profile_counts(*args, 25_327) is None


def test_uniform_two_face_capacities_use_integer_prefix_counts(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args):
        raise AssertionError("The equal capacities allow an integer prefix calculation.")

    monkeypatch.setattr(overlapping_chart_budgets, "_indexed_dominance_upper", unexpected)
    size = 3000
    rows = [(Fraction(9), Fraction(5)), (Fraction(8), Fraction(7)), (Fraction(6), Fraction(8))]
    rows.extend((Fraction(i, size + 1), Fraction(1)) for i in range(1, size + 1))
    profiles = [tuple(enumerate(row)) for row in rows]
    lower = [Fraction(0)] * len(rows)
    upper = [Fraction(3, 4)] * len(rows)
    caps = overlapping_chart_budgets._dominance_restricted_chart_upper(profiles, lower, upper)
    assert caps == (Fraction(3, 4),) * 3 + (Fraction(0),) * size


def test_two_face_prefix_scales_variable_capacities_on_one_grid(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args):
        raise AssertionError("The probability grid gives integer prefix updates.")

    monkeypatch.setattr(overlapping_chart_budgets, "_indexed_dominance_upper", unexpected)
    size = 3200
    rows = [(Fraction(9), Fraction(5)), (Fraction(8), Fraction(7)), (Fraction(6), Fraction(8))]
    rows.extend((Fraction(i, size + 1), Fraction(1)) for i in range(1, size + 1))
    profiles = [tuple(enumerate(row)) for row in rows]
    lower = [Fraction(0)] * len(rows)
    upper = [Fraction(1, 4), Fraction(1, 6), Fraction(2, 3)]
    upper.extend(Fraction(1, k) for k in (4, 6) * (size // 2))
    caps = overlapping_chart_budgets._dominance_restricted_chart_upper(profiles, lower, upper)
    assert caps == tuple(upper[:3]) + (Fraction(0),) * size


@pytest.mark.parametrize("divisors", [(2**64, 3), (2**40, 3**26)])
def test_two_face_prefix_retains_fractional_updates_for_a_large_grid(divisors):
    from tools.risk_research import overlapping_chart_budgets

    capacities = [Fraction(1, d) for d in divisors]
    scale, increments = overlapping_chart_budgets._dominance_capacity_units(capacities, range(2))
    assert scale == 1
    assert increments is capacities


def test_equal_totals_skip_two_face_prefix_before_capacity_scaling(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args):
        raise AssertionError("Equal totals rule out dominance among distinct profiles.")

    monkeypatch.setattr(overlapping_chart_budgets, "_dominance_capacity_units", unexpected)
    profiles = [tuple(enumerate(map(Fraction, row))) for row in ((2, 3), (3, 2), (1, 4))]
    lower, upper = [Fraction(0)] * 3, [Fraction(3, 4)] * 3
    assert overlapping_chart_budgets._dominance_restricted_chart_upper(profiles, lower, upper) == tuple(upper)


def test_chart_dominance_preserves_two_face_profiles_with_opposite_orders():
    from tools.risk_research.overlapping_chart_budgets import _dominance_restricted_chart_upper

    profiles = [
        ((0, Fraction(3)), (1, Fraction(2))),
        ((0, Fraction(2)), (1, Fraction(4))),
        ((0, Fraction(1)), (1, Fraction(6))),
    ]
    lower, upper = [Fraction(0)] * 3, [Fraction(3, 4)] * 3
    assert _dominance_restricted_chart_upper(profiles, lower, upper) == tuple(upper)


def test_equal_coefficient_totals_preserve_chart_probability_caps():
    from tools.risk_research.overlapping_chart_budgets import _dominance_restricted_chart_upper

    rows = [(2, 0), (1, 1), (0, 2)]
    profiles = [tuple((i, Fraction(cost)) for i, cost in enumerate(row) if cost) for row in rows]
    lower = [Fraction(0), Fraction(1, 4), Fraction(0)]
    upper = [Fraction(3, 4), Fraction(1, 2), Fraction(3, 4)]
    assert _dominance_restricted_chart_upper(profiles, lower, upper) == tuple(upper)
    assert minimum_chart_box_profile_counts(rows, (1, 2), lower, upper, Fraction(15, 8), 0) == (1, 2)
    assert minimum_chart_box_profile_counts(rows, (1, 2), lower, upper, Fraction(15, 8), 5) == (1, 2)
    assert minimum_chart_box_profile_counts(rows, (1, 2), lower, upper, Fraction(14, 8), 0) is None


def test_unrestricted_chart_budget_certifies_a_convex_minimum_at_the_first_subtotal():
    from tools.risk_research.unrestricted_chart_families import minimum_unrestricted_block_subtotals

    n = 10**45
    coefficients = [(Fraction(1, 2), Fraction(1, 2)), *((Fraction(1),) for _ in range(3))]
    floors = [[1, 1], [1], [1], [1]]
    scales = [[(Fraction(2), Fraction(b))] for b in (1, 3, 5)]
    budget = 51 * n // 2
    rows = (12 * n, (3 * n // 2, 9 * n // 2, 15 * n // 2))
    # One initialization and the two adjacent relaxed values are sufficient.
    args = coefficients, floors, scales, Fraction(1, n)
    assert minimum_unrestricted_block_subtotals(*args, budget - 5, work_limit=24, common_only_scale=Fraction(6)) == rows
    assert minimum_unrestricted_block_subtotals(*args, budget - 6, work_limit=24, common_only_scale=Fraction(6)) is None


def test_unrestricted_interior_search_keeps_its_original_work_allowance():
    from tools.risk_research.unrestricted_chart_families import minimum_unrestricted_block_subtotals

    size = 1152
    coefficients = [(Fraction(1, 2), Fraction(1, 2)), *((Fraction(1),) for _ in range(size))]
    floors = [[1, 1], *([1] for _ in range(size))]
    scales = [[(Fraction(1), Fraction(1))] for _ in range(size)]
    args = coefficients, floors, scales, Fraction(1, 24), 30_000 - sum(map(sum, floors))
    result = minimum_unrestricted_block_subtotals(*args, work_limit=65_536, common_only_scale=Fraction(1))
    assert result == (1200, (25,) * size)


def test_unrestricted_private_only_blocks_keep_their_exact_subtotals(monkeypatch):
    from tools.risk_research import unrestricted_chart_families

    def unexpected(*args):
        raise AssertionError("The integer budgets of the private-only blocks certify the result.")

    monkeypatch.setattr(unrestricted_chart_families, "_search_unrestricted_subtotal_drops", unexpected)
    n = 10**12
    a, b, c = Fraction(1, 4), Fraction(3, 4), Fraction(11, 10 * n)
    rows: list[tuple[int | Fraction, ...]] = [
        (a, a, a, a, 0, 0, 0, 0),
        (a, a, 0, 0, b, b, 0, 0),
        (0, 0, 0, 0, 0, 0, c, 0),
        (0, 0, 0, 0, 0, 0, 0, c),
    ]
    args = rows, (1,) * 8, (0,) * 4, (1,) * 4, Fraction(1, n)
    expected = (3 * n // 2,) * 2 + (3 * n // 4,) * 2 + (9 * n // 4,) * 2 + (2, 2)
    assert minimum_chart_box_profile_counts(*args, 9 * n - 4) == expected
    assert minimum_chart_box_profile_counts(*args, 9 * n - 5) is None


def test_optional_common_incidence_supports_heterogeneous_private_widths(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets, unrestricted_chart_families

    def unexpected(*args):
        raise AssertionError("The variable-width layout has an exact private subtotal inverse.")

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", unexpected)
    rows: list[tuple[int | Fraction, ...]] = [
        (Fraction(1, 4), Fraction(1, 2), 1, 0, 0, 0, 0, 0),
        (Fraction(1, 4), Fraction(1, 2), 0, Fraction(1, 2), 1, 0, 0, 0),
        (Fraction(1, 2), 1, 0, 0, 0, Fraction(1, 3), Fraction(2, 3), 1),
        (0, 0, 0, 0, 0, Fraction(2, 3), Fraction(4, 3), 2),
        (0, 0, 0, 1, 2, 0, 0, 0),
    ]
    profiles = [tuple((i, Fraction(cost)) for i, cost in enumerate(row) if cost) for row in rows]
    lower, upper = [Fraction(0)] * 5, [Fraction(1)] * 5
    target = Fraction(7, 3)
    layout = unrestricted_chart_families.unrestricted_shared_chart_layout(profiles, lower, upper)
    assert layout is not None and layout[0] == (0, 1)
    args = rows, (1,) * 8, lower, upper, target
    assert minimum_chart_box_profile_counts(*args, 3) is None
    result = minimum_chart_box_profile_counts(*args, 4)
    assert result is not None and sum(result) == 12
    assert max(sum(Fraction(c, n) for c, n in zip(row, result, strict=True)) for row in rows) == target


def test_optional_common_incidence_rejects_nonstar_memberships_and_large_work():
    from tools.risk_research import symmetric_chart_families

    rows = tuple(((i, Fraction(1)), (i + 1, Fraction(1))) for i in range(3))
    def repeat_profiles():
        return iter(rows)

    assert symmetric_chart_families._incidence_common_faces(repeat_profiles) is None
    assert symmetric_chart_families._incidence_common_faces(repeat_profiles, work_limit=1) is None


def test_optional_common_incidence_certifies_equal_width_charts(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args):
        raise AssertionError("The equal-width layout has an exact common subtotal inverse.")

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", unexpected)
    n = 3 * 10**20
    a, b = Fraction(1, 4), Fraction(1, 100)
    rows: list[tuple[int | Fraction, ...]] = [
        (a, a, 1, 0, 0, 0, 0, 0),
        (a, a, 0, 3, 0, 0, 0, 0),
        (a, a, 0, 0, 5, 0, 0, 0),
        (0, 0, 0, 0, 0, b, b, b),
    ]
    args = rows, (1,) * 8, (0,) * 4, (1,) * 4, Fraction(1, n)
    cap = 16 * n + 9 * n // 100 - 8
    expected = (2 * n, 2 * n, 4 * n // 3, 4 * n, 20 * n // 3) + (3 * n // 100,) * 3
    assert minimum_chart_box_profile_counts(*args, cap) == expected
    assert minimum_chart_box_profile_counts(*args, cap - 1) is None


def test_unrestricted_shared_layout_keeps_disjoint_binding_inverse(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args, **kwargs):
        raise AssertionError("Dropping the weak shared chart leaves independent constraints.")

    monkeypatch.setattr(overlapping_chart_budgets, "minimum_unrestricted_shared_chart_counts", unexpected)
    width, n = 10, 10**25
    rows: list[tuple[int | Fraction, ...]] = [
        (n, *(n,) * width, 0, 0),
        (Fraction(1, 4), *(0,) * width, Fraction(1, 4), 0),
        (0, *(0,) * width, 0, 2),
    ]
    expected = ((width + 1) * n,) * (width + 1) + (1, 2)
    cap = sum(expected) - (width + 3)
    args = rows, (1,) * (width + 3), (0,) * 3, (1,) * 3, Fraction(1)
    assert minimum_chart_box_profile_counts(*args, cap) == expected
    assert minimum_chart_box_profile_counts(*args, cap - 1) is None



def test_chart_family_frontier_skips_large_prefix_denominators(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args):
        raise AssertionError("The optional prefix arithmetic would exceed its bit limit.")

    monkeypatch.setattr(overlapping_chart_budgets, "_chart_family_moment", unexpected)
    one, zero = Fraction(1), Fraction(0)
    rows = [(Fraction(2), zero), (one, zero), (zero, one)] + [(one, zero)] * 32
    lower = [zero] * 35
    upper = [Fraction(1, 11**410), Fraction(1, 13**400), one] + [one] * 32
    with pytest.raises(overlapping_chart_budgets._ChartFamilyArithmeticLimit):
        overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)
    scales = [one, one + Fraction(1, 11**130), one + Fraction(1, 13**130)]
    with pytest.raises(overlapping_chart_budgets._ChartFamilyArithmeticLimit):
        overlapping_chart_budgets._two_chart_family_frontier(
            [(zero, one), (scales[1], zero), (scales[2], zero)] + [(one, zero)] * 32, lower, [one] * 35
        )


def test_chart_family_frontier_preserves_a_large_common_cost_scale():
    from tools.risk_research import overlapping_chart_budgets

    scale = 2**257
    rows = [
        [Fraction(scale * factor * cost) for cost in direction]
        for direction in ((3, 18, 4, 1), (1, 4, 18, 3))
        for factor in (25, 22)
    ]
    lower = [Fraction(0)] * 4
    upper = [Fraction(7, 10), Fraction(1, 2)] * 2
    frontier = overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)
    assert frontier is not None
    target = Fraction(17950 * scale, 1219)
    assert overlapping_chart_budgets.minimum_chart_box_profile_counts(rows, [1] * 4, lower, upper, target, 148) == (23, 53, 53, 23)


def test_chart_family_frontier_keeps_mass_and_scale_denominators_separate():
    from tools.risk_research import overlapping_chart_budgets

    rows: list[tuple[Fraction, ...]] = [
        tuple(Fraction(factor * cost) for cost in direction)
        for direction in ((3, 18, 4, 1), (1, 4, 18, 3))
        for factor in (25, 22 - Fraction(1, 13**130))
    ]
    lower = [Fraction(0)] * 4
    cap = Fraction(7, 10) - Fraction(1, 11**130)
    upper = [cap, Fraction(1, 2)] * 2
    frontier = overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)
    reversed_frontier = overlapping_chart_budgets._two_chart_family_frontier(rows[::-1], lower, upper[::-1])
    assert frontier is not None and reversed_frontier is not None
    assert set(frontier) == set(reversed_frontier)
    counts = overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1] * 4, lower, upper, Fraction(17950, 1219), 148
    )
    assert counts == (23, 53, 53, 23)


def test_chart_family_frontier_accepts_small_direction_coordinates():
    from tools.risk_research import overlapping_chart_budgets

    small = Fraction(1, 2**130)
    rows = [
        tuple(Fraction(multiplier * cost) for cost in row)
        for row in ((4, 14, 2, 0, small), (0, 2, 14, 4, small))
        for multiplier in (1, small)
    ]
    lower = [Fraction(0)] * 4
    upper = [Fraction(7, 10), Fraction(1, 2)] * 2
    assert overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper) is not None


def test_chart_family_probe_uses_tightened_caps_without_eliminating_a_chart(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    rows = [
        tuple(multiplier * cost for cost in row)
        for row in ((3, 18, 14, 5), (5, 14, 18, 3))
        for multiplier in (Fraction(25), Fraction(249, 10))
    ]
    lower = [Fraction(0)] * 4
    upper = [Fraction(7, 10), Fraction(1, 2) - Fraction(1, 2**3000)] * 2
    build_frontier = overlapping_chart_budgets._two_chart_family_frontier

    def check_caps(rows, lower, upper):
        assert tuple(upper) == (Fraction(7, 10), Fraction(3, 10)) * 2
        return build_frontier(rows, lower, upper)

    monkeypatch.setattr(overlapping_chart_budgets, "_two_chart_family_frontier", check_caps)
    assert overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1] * 4, lower, upper, Fraction(12), 296
    ) == (50, 100, 100, 50)


def test_chart_family_frontier_preserves_a_wide_input_denominator():
    from tools.risk_research import overlapping_chart_budgets

    rows = [
        tuple(multiplier * cost for cost in direction)
        for direction, denominator in (((3, 18, 4, 1), 2**300), ((1, 4, 18, 3), 3**190))
        for multiplier in (Fraction(25), Fraction(22) - Fraction(1, denominator))
    ]
    rows.extend(
        tuple(Fraction(scale * cost) for cost in direction)
        for direction in ((3, 18, 4, 1), (1, 4, 18, 3))
        for scale in range(26, 41)
    )
    fixed = [Fraction(1, 10**30)] * 30
    lower = [Fraction(0)] * 4 + fixed
    upper = [Fraction(7, 10), Fraction(1, 2)] * 2 + fixed
    assert overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper) is not None
    n = 10**12
    counts = overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1] * 4, lower, upper, Fraction(17_950, 1219 * n), 160 * n
    )
    assert counts == (22_717_595_574_442, 53_277_484_153_830, 53_277_484_153_830, 22_717_595_574_442)


def test_chart_family_frontier_preserves_incommensurate_large_integer_scales():
    from tools.risk_research import overlapping_chart_budgets

    first = 2**300
    second = first - 1
    common = first * second
    scales = (25 * common + first, 25 * common + second, 22 * common)
    rows = [
        tuple(Fraction(scale * cost) for cost in direction)
        for direction in ((3, 18, 4, 1), (1, 4, 18, 3))
        for scale in scales
    ]
    lower = [Fraction(0)] * 6
    upper = [Fraction(7, 10), Fraction(1, 5), Fraction(1, 2)] * 2
    assert overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper) is not None
    n = 10**12
    counts = overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1] * 4, lower, upper, Fraction(718 * scales[0], 1219 * n), 160 * n
    )
    assert counts == (22_717_595_574_442, 53_277_484_153_830, 53_277_484_153_830, 22_717_595_574_442)


def test_chart_family_frontier_combines_fixed_mass_moments():
    from tools.risk_research import overlapping_chart_budgets

    rows: list[tuple[Fraction, ...]] = [
        tuple(scale * cost for cost in direction)
        for direction, epsilon in (((3, 18, 4, 1), Fraction(1, 2**300)), ((1, 4, 18, 3), Fraction(1, 3**200)))
        for scale in (Fraction(25), Fraction(22), 25 + epsilon, 25 - epsilon)
    ]
    lower = [Fraction(0)] * 2 + [Fraction(1, 100)] * 2
    upper = [Fraction(17, 25), Fraction(1, 2), *lower[2:]]
    zeros = [Fraction(0)] * 32
    rows.extend([(Fraction(0),) * 4] * len(zeros))
    lower = lower * 2 + zeros
    upper = upper * 2 + zeros
    assert overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper) is not None
    counts = overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1] * 4, lower, upper, Fraction(17_950, 1219), 160
    )
    assert counts == (23, 53, 53, 23)


def test_chart_family_frontier_bounds_growth_in_the_reduced_fixed_moment():
    from tools.risk_research import overlapping_chart_budgets

    one, zero = Fraction(1), Fraction(0)
    scales = [one + Fraction(1, 11**130), one + Fraction(1, 13**130), *[one] * 31]
    rows = [(scale, zero) for scale in scales] + [(zero, one)]
    fixed = [Fraction(1, 100)] * len(scales)
    lower = [*fixed, Fraction(0)]
    upper = [*fixed, one]
    with pytest.raises(overlapping_chart_budgets._ChartFamilyArithmeticLimit):
        overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)


def test_chart_family_frontier_measures_prefix_growth_within_each_family():
    from tools.risk_research import overlapping_chart_budgets

    rows = [
        tuple(scale * cost for cost in direction)
        for direction, denominator in (((3, 18, 4, 1), 2**300), ((1, 4, 18, 3), 3**190))
        for scale in (Fraction(25), *(22 - Fraction(i, denominator) for i in range(1, 18)))
    ]
    lower = [Fraction(0)] * len(rows)
    upper = [Fraction(7, 10), *[Fraction(3, 170)] * 17] * 2
    assert overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper) is not None
    n = 10**12
    counts = overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1] * 4, lower, upper, Fraction(17_950, 1219 * n), 160 * n
    )
    assert counts == (22_717_595_574_442, 53_277_484_153_830, 53_277_484_153_830, 22_717_595_574_442)


def test_chart_family_frontier_checks_reduced_moment_increments():
    from tools.risk_research import overlapping_chart_budgets

    divisors = 2**316, 3**199
    product = divisors[0] * divisors[1]
    scales = (Fraction(25), *(22 - Fraction(i, divisors[i % 2]) for i in range(1, 35)))
    rows = [tuple(scale * cost for cost in direction) for direction in ((3, 18, 4, 1), (1, 4, 18, 3)) for scale in scales]
    lower = [Fraction(0)] * len(rows)
    upper = [Fraction(7, 10), *[Fraction(3 * product, 340 * product + 1)] * 34] * 2
    assert overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper) is not None
    n = 10**12
    assert overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1] * 4, lower, upper, Fraction(17_950, 1219 * n), 160 * n
    ) == (22_717_595_574_442, 53_277_484_153_830, 53_277_484_153_830, 22_717_595_574_442)


def test_chart_family_frontier_recovers_interleaved_fixed_cancellations():
    from tools.risk_research import overlapping_chart_budgets

    a, b, c = Fraction(1, 2**220), Fraction(1, 3**139), Fraction(1, 5**94)
    scales = (
        Fraction(25), Fraction(22), Fraction(8, 5) + a, Fraction(11, 5) + b,
        Fraction(14, 5) + c, Fraction(9, 7) - a / 3, Fraction(13, 7) - b / 3,
        Fraction(17, 7) - c / 3, Fraction(16, 7) - 2 * a / 3, Fraction(18, 7) - 2 * b / 3,
        Fraction(20, 7) - 2 * c / 3, *map(Fraction, range(26, 34)),
    )
    rows = [tuple(scale * cost for cost in direction) for direction in ((3, 18, 4, 1), (1, 4, 18, 3)) for scale in scales]
    fixed = [Fraction(1, 10**30)] * 17
    lower = ([Fraction(0), Fraction(0)] + fixed) * 2
    upper = ([Fraction(7, 10), Fraction(1, 2)] + fixed) * 2
    frontier = overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)
    reversed_frontier = overlapping_chart_budgets._two_chart_family_frontier(rows[::-1], lower[::-1], upper[::-1])
    assert frontier is not None and reversed_frontier is not None
    assert set(frontier) == set(reversed_frontier)
    n = 10**12
    assert overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1] * 4, lower, upper, Fraction(17_950, 1219 * n), 160 * n
    ) == (22_717_595_574_442, 53_277_484_153_830, 53_277_484_153_830, 22_717_595_574_442)


def test_chart_family_frontier_declines_growth_in_a_weighted_prefix():
    from tools.risk_research import overlapping_chart_budgets

    one, zero = Fraction(1), Fraction(0)
    rows = [(2 + Fraction(1, 2**3000), zero), (one + Fraction(1, 5**1295), zero)]
    rows += [(one, zero)] * 32 + [(zero, one)]
    lower = [zero] * len(rows)
    upper = [Fraction(1, 2), *[Fraction(1, 3**1893)] * 33, one]
    with pytest.raises(overlapping_chart_budgets._ChartFamilyArithmeticLimit):
        overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)


def test_chart_family_frontier_keeps_fixed_zero_mass_outside_both_families():
    from tools.risk_research import overlapping_chart_budgets

    first, second = (3, 18, 4, 1), (1, 4, 18, 3)
    rows = [tuple(Fraction(scale * cost) for cost in direction) for direction in (first, second) for scale in (25, 22)]
    rows.extend(tuple(Fraction(scale * cost) for cost in first) for scale in range(26, 56))
    rows.append((Fraction(0),) * 4)
    fixed = [Fraction(1, 2**300)] * 30 + [Fraction(1, 3**190)]
    lower = [Fraction(0)] * 4 + fixed
    upper = [Fraction(7, 10), Fraction(1, 2)] * 2 + fixed
    frontier = overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)
    other = overlapping_chart_budgets._two_chart_family_frontier(rows[::-1], lower[::-1], upper[::-1])
    assert frontier is not None and other is not None
    assert set(frontier) == set(other)
    n = 10**12
    assert overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1] * 4, lower, upper, Fraction(17_950, 1219 * n), 160 * n
    ) == (22_717_595_574_442, 53_277_484_153_830, 53_277_484_153_830, 22_717_595_574_442)


def test_wide_chart_family_keeps_complete_search_when_one_cut_cannot_certify():
    from math import isqrt

    from tools.risk_research import overlapping_chart_budgets

    primes = [
        prime for prime in range(3, 400, 2)
        if all(prime % divisor for divisor in range(3, isqrt(prime) + 1, 2))
    ][:70]
    unit = 10**30
    fixed = [Fraction(unit, prime ** (320 // prime.bit_length() + 1)) for prime in primes]
    fixed += [1 - scale for scale in fixed]
    scales = [Fraction(25), Fraction(22), *fixed]
    rows = [
        tuple(scale * cost for cost in direction)
        for direction in ((3, 18, 4, 1), (1, 4, 18, 3))
        for scale in scales
    ]
    fixed_mass = [Fraction(1, unit)] * len(fixed)
    lower = [Fraction(0), Fraction(0), *fixed_mass] * 2
    upper = [Fraction(7, 10), Fraction(1, 2), *fixed_mass] * 2
    with pytest.raises(overlapping_chart_budgets._ChartFamilyArithmeticLimit):
        overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)
    n = 10**12
    assert overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1] * 4, lower, upper, Fraction(17_950, 1219 * n), 160 * n
    ) == (22_717_595_574_442, 53_277_484_153_830, 53_277_484_153_830, 22_717_595_574_442)


def test_wide_chart_family_accepts_a_single_cut_witness_before_rebuilding(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    calls = []

    def exhausted(*_, check_growth=True):
        calls.append(check_growth)
        if not check_growth:
            raise AssertionError("The first separating profile already certifies the minimum.")
        raise overlapping_chart_budgets._ChartFamilyArithmeticLimit

    monkeypatch.setattr(overlapping_chart_budgets, "_two_chart_family_frontier", exhausted)
    first, second = tuple(map(Fraction, (3, 1, 1))), (Fraction(3),) * 3
    rows = [first, tuple(value * Fraction(4, 5) for value in first),
            second, tuple(value * Fraction(9, 10) for value in second)]
    lower = [Fraction(0)] * 4
    upper = [Fraction(3, 5), Fraction(2, 5), Fraction(7, 10), Fraction(1, 2)]
    assert overlapping_chart_budgets._minimum_separated_chart_counts(
        rows, [1] * 3, lower, upper, Fraction(11, 3), 12
    ) == (3, 3, 2)
    assert calls == [True]


@pytest.mark.parametrize("retry", [False, True])
def test_chart_family_continues_separating_without_rebuilding_an_oversized_frontier(monkeypatch, retry):
    from tools.risk_research import overlapping_chart_budgets

    class TrackedList(list[Fraction]):
        pass

    class TrackedKnots(list[overlapping_chart_budgets._ChartFamilyKnot]):
        pass

    calls = []
    discarded_frontiers = []
    discarded_knots = []
    profile_counts = []
    first, second = [tuple(map(Fraction, direction)) for direction in ((3, 18, 4, 1), (1, 4, 18, 3))]
    solve = overlapping_chart_budgets._minimum_separated_profile_counts

    def oversized(*args, check_growth=True):
        calls.append(check_growth)
        frontier = TrackedList()
        discarded_frontiers.append(ref(frontier))
        if check_growth and retry:
            raise overlapping_chart_budgets._ChartFamilyArithmeticLimit
        knots = TrackedKnots()
        discarded_knots.append(ref(knots))
        curve: overlapping_chart_budgets._ChartMassCurve = ([], [], [])
        search = overlapping_chart_budgets._ChartFamilyCurves((first, second), curve, curve, Fraction(1), knots)
        raise overlapping_chart_budgets._ChartFamilyExpansionLimit(search)

    def checked(profiles, *args):
        profile_counts.append(len(profiles))
        assert all(frontier() is None for frontier in discarded_frontiers)
        if len(profiles) > 1:
            assert all(knots() is None for knots in discarded_knots)
        return solve(profiles, *args)

    monkeypatch.setattr(overlapping_chart_budgets, "_two_chart_family_frontier", oversized)
    monkeypatch.setattr(overlapping_chart_budgets, "_chart_family_candidate_cuts", lambda *_: iter(()))
    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", checked)
    rows = [first, tuple(Fraction(9, 10) * value for value in first),
            second, tuple(Fraction(4, 5) * value for value in second)]
    lower = [Fraction(0)] * 4
    upper = [Fraction(3, 4), Fraction(1, 2)] * 2
    assert overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1] * 4, lower, upper, Fraction(5), 20
    ) == (3, 6, 6, 3)
    assert calls == ([True, False] if retry else [True])
    assert profile_counts == [1, 2]


def test_chart_family_uses_a_compact_cut_when_the_large_frontier_does_not_fit(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    first, second = (3, 18, 4, 1), (1, 4, 18, 3)
    rows = [tuple(Fraction(scale * cost) for cost in direction) for direction in (first, second) for scale in (25, 22)]
    rows.extend(tuple((26 + Fraction(i, 100)) * cost for cost in first) for i in range(32))
    lower = [Fraction(0)] * len(rows)
    upper = [Fraction(7, 10), Fraction(1, 2)] * 2 + [Fraction(1, 2**34_000)] * 32
    with pytest.raises(overlapping_chart_budgets._ChartFamilyExpansionLimit):
        overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)
    solve = overlapping_chart_budgets._minimum_separated_profile_counts
    calls = []

    def checked(profiles, *args):
        calls.append(len(profiles))
        assert len(profiles) == 1
        return solve(profiles, *args)

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", checked)
    n = 10**12
    assert overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1] * 4, lower, upper, Fraction(17_950, 1219 * n), 160 * n
    ) == (22_717_595_574_442, 53_277_484_153_830, 53_277_484_153_830, 22_717_595_574_442)
    assert calls == [1, 1]


@pytest.mark.parametrize(
    ("lower", "upper", "limit", "expected"),
    [
        (Fraction(2, 5), Fraction(3, 5), 2, Fraction(1, 2)),
        (Fraction(1, 3), Fraction(2, 5), 3, Fraction(1, 3)),
        (Fraction(3, 5), Fraction(2, 3), 3, Fraction(2, 3)),
        (Fraction(3, 11), Fraction(3, 11), 10, None),
        (Fraction(3, 11), Fraction(3, 11), 11, Fraction(3, 11)),
    ],
)
def test_simplest_chart_family_mass_includes_endpoints(lower, upper, limit, expected):
    from tools.risk_research import overlapping_chart_budgets

    assert overlapping_chart_budgets._simplest_chart_family_mass(lower, upper, limit) == expected


def test_chart_family_candidate_cuts_keep_both_midpoint_and_simplest_mass(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    endpoints = [Fraction(0), Fraction(1)]
    linear = (endpoints, endpoints, [Fraction(1)])
    directions = ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)))
    knot = overlapping_chart_budgets._ChartFamilyKnot
    search = overlapping_chart_budgets._ChartFamilyCurves(
        directions, linear, linear, Fraction(1), [knot(Fraction(1, 3), False), knot(Fraction(7, 12), True)]
    )
    def unexpected(*args):
        pytest.fail("disjoint directions cannot cancel a shared weighted column")

    monkeypatch.setattr(overlapping_chart_budgets, "_small_chart_weight_ratio", unexpected)
    cuts = tuple(overlapping_chart_budgets._chart_family_candidate_cuts(search, [1, 1], 10))
    profiles = tuple(cut.profile for cut in cuts)
    assert profiles[:2] == ((Fraction(3, 8), Fraction(5, 8)), (Fraction(1, 3), Fraction(2, 3)))
    assert all(cut.unit == 1 for cut in cuts)
    assert all(Fraction(1, 3) <= a <= Fraction(5, 12) and a + b == 1 for a, b in profiles)


def test_chart_family_candidate_cut_bounds_hold_even_for_small_denominator_masses(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    first, second = [Fraction(1, denominator) for denominator in (2**4096, 3**2600)]
    capacities = [Fraction(0), Fraction(1)]
    slopes = [Fraction(1)]
    curve_a = (capacities, [first, first + 1], slopes)
    curve_b = (capacities, [second, second + 1], slopes)
    directions = ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)))
    knot = overlapping_chart_budgets._ChartFamilyKnot
    search = overlapping_chart_budgets._ChartFamilyCurves(
        directions, curve_a, curve_b, Fraction(1), [knot(Fraction(1, 3), False), knot(Fraction(1, 3), True)]
    )
    monkeypatch.setattr(overlapping_chart_budgets, "_CHART_FAMILY_COMPACT_WORK_LIMIT", 64)
    monkeypatch.setattr(overlapping_chart_budgets, "_CHART_FAMILY_EXACT_CUT_STORAGE_BITS", 4096)
    assert tuple(overlapping_chart_budgets._chart_family_candidate_cuts(search, [1, 1], 10)) == ()


def test_chart_family_cut_measures_the_reduced_coefficients_after_cancellation(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    t = Fraction(1, 2**3000)
    one = Fraction(1)
    rows = ((one, 4 + t, 4 + 2 * t, 4 - 3 * t, one), (one, 4 - t, 4 - 2 * t, 4 + 3 * t, one))
    lower = [Fraction(0)] * 2
    upper = [Fraction(3, 4)] * 2
    monkeypatch.setattr(overlapping_chart_budgets, "_CHART_FAMILY_FRONTIER_BIT_BUDGET", 8192)
    monkeypatch.setattr(overlapping_chart_budgets, "_CHART_FAMILY_COMPACT_WORK_LIMIT", 64)
    with pytest.raises(overlapping_chart_budgets._ChartFamilyExpansionLimit) as oversized:
        overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)
    search = oversized.value.search
    assert search is not None
    cuts = tuple(overlapping_chart_budgets._chart_family_candidate_cuts(search, [1] * 5, 1000))
    assert cuts == (((1, 4, 4, 4, 1), Fraction(1)),)


def test_chart_family_rounds_reflected_knots_on_their_native_grids():
    from tools.risk_research import overlapping_chart_budgets

    t = Fraction(1, (1 << 20_000) - 3)
    available = Fraction(3, 4) + t
    grid = 1 << 130
    knot = overlapping_chart_budgets._ChartFamilyKnot
    knots = (
        knot(Fraction(1, 5), False),
        knot(Fraction(1, 4), True),
        knot(Fraction(1, 4) + t, True),
        knot(Fraction(1, 4) + 4 * t, True),
        knot(Fraction(2, 7), True),
    )
    expected = sum((item.first_mass(available) * grid) // 1 for item in knots)
    assert overlapping_chart_budgets._chart_family_grid_total(iter(knots), available, grid) == expected


def test_chart_family_rounding_compares_remainders_directly_on_one_grid(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    den = 1 << 20_000
    available = Fraction(den - 1, den)
    grid = 1 << 130
    knot = overlapping_chart_budgets._ChartFamilyKnot
    reflected = [knot(Fraction(den // 2 + i, den), True) for i in (1, 3, 5)]
    expected = sum((item.first_mass(available) * grid) // 1 for item in reflected)
    monkeypatch.setattr(overlapping_chart_budgets, "_CHART_FAMILY_GRID_COMPARISON_WORK", 0)
    rounded = overlapping_chart_budgets._chart_family_grid_total
    assert rounded(reflected, available, grid) == expected
    assert rounded([knot(Fraction(1, 3), True)], available, grid) is None


def test_chart_family_rounding_reduces_shared_factors_on_unequal_grids(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    den = 1 << 131_072
    available = 1 - Fraction(1, den)
    grid = 1 << 130
    knot = overlapping_chart_budgets._ChartFamilyKnot
    knots = [knot(Fraction(i, 1024) - Fraction(1, 3 * den), True) for i in range(1, 200)]
    assert all(item.mass.denominator == 3 * den for item in knots)
    expected = sum(item.first_mass(available) * grid // 1 for item in knots)
    assert overlapping_chart_budgets._chart_family_grid_total(iter(knots), available, grid) == expected

    # Change cofactors between successive knots. Corrections above and
    # below 1/den exercise both possible borrow decisions.
    factors = (3, 5, 15, 3, 7, 5)
    holdout = [
        knot(Fraction(i, 1024) - Fraction(factor + (-2 if i % 2 else 2), factor * den), True)
        for i, factor in enumerate(factors, 1)
    ]
    borrows = {
        available * grid // 1 - item.mass * grid // 1 - item.first_mass(available) * grid // 1 for item in holdout
    }
    assert borrows == {0, 1}
    holdout.extend((knot(Fraction(1, 2), False), knot(Fraction(1, 4), True)))
    probes = []
    reduce = overlapping_chart_budgets._chart_family_grid_factor

    def checked(first, second, work):
        probes.append((first, second))
        return reduce(first, second, work)

    monkeypatch.setattr(overlapping_chart_budgets, "_CHART_FAMILY_GRID_COMPARISON_WORK", 1 << 16)
    monkeypatch.setattr(overlapping_chart_budgets, "_chart_family_grid_factor", checked)
    expected = sum(item.first_mass(available) * grid // 1 for item in holdout)
    assert overlapping_chart_budgets._chart_family_grid_total(iter(holdout), available, grid) == expected
    assert probes == []


def test_chart_family_reduces_three_extremely_wide_reflected_knots():
    from tools.risk_research import overlapping_chart_budgets as charts

    den = 1 << 1_048_566
    available = 1 - Fraction(1, den)
    grid = 1 << 130
    knots = [
        charts._ChartFamilyKnot(Fraction(i, 1024) - Fraction(1, 3 * den), True) for i in range(1, 4)
    ]
    expected = sum(item.first_mass(available) * grid // 1 for item in knots)
    assert charts._chart_family_grid_total(iter(knots), available, grid) == expected


def test_chart_family_reduces_odd_shared_grids_after_the_direct_limit(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets as charts

    den = 3**4096
    grid = 1 << 130
    available = 1 - Fraction(1, den)
    factors = (5, 7, 11, 5, 13, 7)
    knots = []
    for i, factor in enumerate(factors):
        size = factor * den
        step = (-1)**i
        remainder = factor * (den - grid) + step
        while remainder % 3 == 0 or remainder % factor == 0:
            remainder += step
        numerator = remainder * pow(grid, -1, size) % size
        knots.append(charts._ChartFamilyKnot(Fraction(numerator, size), True))
    monkeypatch.setattr(charts, "_CHART_FAMILY_GRID_COMPARISON_WORK", 4096)
    expected = sum(item.first_mass(available) * grid // 1 for item in knots)
    assert charts._chart_family_grid_total(iter(knots), available, grid) == expected


def test_chart_family_cheap_comparisons_keep_a_reduced_odd_grid(monkeypatch):
    from math import gcd
    from tools.risk_research import overlapping_chart_budgets as charts

    den = (1 << 800_000) - 1
    available = 1 - Fraction(1, den)
    grid = 1 << 130
    wide_den = 3 * den
    knots: list[charts._ChartFamilyKnot] = []
    for i in reversed(range(1, 9)):
        numerator = i * wide_den // 17 - 1
        while gcd(numerator, wide_den) != 1 or numerator * grid % wide_den < wide_den // 2:
            numerator -= wide_den // grid // 4 + 1
        knots.extend((
            charts._ChartFamilyKnot(Fraction(i, 17), True),
            charts._ChartFamilyKnot(Fraction(numerator, wide_den), True),
        ))
    probes = []
    reduce = charts._chart_family_grid_factor

    def checked(left, right, work):
        probes.append((left, right))
        return reduce(left, right, work)

    monkeypatch.setattr(charts, "_chart_family_grid_factor", checked)
    expected = sum(item.first_mass(available) * grid // 1 for item in knots)
    assert charts._chart_family_grid_total(iter(knots), available, grid) == expected
    assert probes == [(den, wide_den)]


def test_chart_family_bounds_comparisons_on_unrelated_wide_grids(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    rng = Random(17)
    bits = 2_200_000
    small, large = sorted((1 << bits) | rng.getrandbits(bits) | 1 for _ in range(2))
    grid = 1 << 130
    factor = overlapping_chart_budgets._chart_family_grid_factor
    probes = []

    def checked(left, right, work):
        result, remaining = factor(left, right, work)
        probes.append((result, remaining))
        return result, remaining

    monkeypatch.setattr(overlapping_chart_budgets, "_chart_family_grid_factor", checked)
    rounded = overlapping_chart_budgets._chart_family_grid_total
    knot = overlapping_chart_budgets._ChartFamilyKnot
    assert rounded([knot(Fraction(1, large), True)], Fraction(1, small), grid) == 0
    assert not probes
    assert rounded([knot(Fraction(small - 1, small), True)], Fraction(large - 1, large), grid) is None
    assert probes == [(None, 0)]


def test_chart_family_two_ties_keep_one_wide_exact_midpoint_cut(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    t = Fraction(1, 2**540_000)
    direction = (3 + t, 15 + 25 * t, Fraction(10), 1 + 4 * t)
    rows = [
        tuple(Fraction(100 - i, 100) * coefficient for coefficient in side)
        for side in (direction, direction[::-1])
        for i in range(20)
    ]
    rows.append((Fraction(0),) * 4)
    center, gap = Fraction(3, 8), Fraction(1, 10**4)
    lower = [Fraction(0)] * 40 + [1 - 2 * center]
    upper = ([center + gap] + [gap / 10] * 19) * 2 + [lower[-1]]
    n = 10**6
    counts = (2 * n, 5 * n, 5 * n, 2 * n)
    midpoint = tuple(center * (a + b) for a, b in zip(direction, direction[::-1], strict=True))
    target = sum(a / k for a, k in zip(midpoint, counts, strict=True))
    solve = overlapping_chart_budgets._minimum_separated_profile_counts
    calls = []

    def checked(profiles, *args):
        assert len(profiles) == 1
        calls.append(profiles[0])
        return solve(profiles, *args)

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", checked)
    assert minimum_chart_box_profile_counts(rows, [1] * 4, lower, upper, target, 14 * n - 4) == counts
    assert len(calls) == 2
    assert calls[-1] == midpoint


def test_chart_family_cut_bounds_wide_arithmetic_before_exact_cancellation(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    t = Fraction(1, (1 << 150_000) - 3)
    one = Fraction(1)
    endpoints = [Fraction(0), one]
    linear = (endpoints, endpoints, [one])
    directions = ((one, 4 + t, 4 - t), (one, 4 - t, 4 + t))
    knot = overlapping_chart_budgets._ChartFamilyKnot
    search = overlapping_chart_budgets._ChartFamilyCurves(
        directions, linear, linear, one, [knot(Fraction(1, 4), False), knot(Fraction(1, 4), True)]
    )
    cuts = overlapping_chart_budgets._chart_family_candidate_cuts
    assert next(cuts(search, [1, 1, 1], 12)).profile == (1, 4, 4)
    monkeypatch.setattr(overlapping_chart_budgets, "_CHART_FAMILY_PRECOMBINATION_BITS", 64)
    assert tuple(cuts(search, [1, 1, 1], 12)) == ()


@pytest.mark.parametrize("columns", ["repeated", "distinct", "unequal"])
def test_chart_family_cut_combines_wide_columns_before_charging_products(monkeypatch, columns):
    from tools.risk_research import overlapping_chart_budgets

    if columns == "repeated":
        t = Fraction(1, 2**68_000)
        differences = [1 + t, 2 + 2 * t, -3 - 3 * t] * 21
    else:
        t = Fraction(1, 2**150_000)
        grid = 1000 if columns == "unequal" else 651
        differences = [Fraction(j, grid) + j * t for j in range(1, 63)]
        differences.append(-sum(differences, Fraction(0)))
    one = Fraction(1)
    if columns == "unequal":
        first = (Fraction(2), *(6 + 2 * value for value in differences), one)
        second = (one, *(6 - 2 * value for value in differences), Fraction(2))
        unit = Fraction(6, 5)
    else:
        first = (one, *(4 + value for value in differences), one)
        second = (one, *(4 - value for value in differences), one)
        unit = Fraction(4, 5)
    rows = (first, second, (Fraction(0),) * 65)
    lower = [Fraction(0), Fraction(0), Fraction(1, 5)]
    upper = [Fraction(3, 4), Fraction(3, 4), Fraction(1, 5)]

    solve = overlapping_chart_budgets._minimum_separated_profile_counts
    cuts = []

    def checked(profiles, *args):
        assert len(profiles) == 1
        cuts.append(profiles[0])
        return solve(profiles, *args)

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", checked)
    n = 1000
    assert minimum_chart_box_profile_counts(
        rows, [1] * 65, lower, upper, unit * Fraction(128, n), 128 * n - 65
    ) == (n, *([2 * n] * 63), n)
    assert len(cuts) == 2
    assert cuts[1] == (unit, *([4 * unit] * 63), unit)


@pytest.mark.parametrize(
    ("lower", "upper", "weights"),
    [
        ((1, 0), (1, 1), (1, 0)),
        ((0, 0), (Fraction(3, 4), Fraction(1, 4)), (Fraction(3, 4), Fraction(1, 4))),
    ],
)
def test_chart_fixed_weight_box_skips_wide_normalization(monkeypatch, lower, upper, weights):
    from tools.risk_research import overlapping_chart_budgets

    rows = ((Fraction(1, 2**2001 - 1),), (Fraction(1, 3**1235),))
    target = sum(weight * row[0] for weight, row in zip(weights, rows, strict=True)) / 2

    def unexpected(*args):
        pytest.fail("a fixed chart box has a single separating profile")

    monkeypatch.setattr(overlapping_chart_budgets, "_wide_common_chart_denominator", unexpected)
    assert minimum_chart_box_profile_counts(rows, [1], lower, upper, target, 1) == (2,)
    assert minimum_chart_box_profile_counts(rows, [1], lower, upper, target, 0) is None


def test_chart_family_groups_reduced_columns_without_fraction_hashes(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(value):
        pytest.fail("grouping exact coefficient pairs should not hash a Fraction")

    directions = (
        (Fraction(1, 3), Fraction(2, 5), Fraction(1, 3), Fraction(6, 15)),
        (Fraction(1, 7), Fraction(2, 7), Fraction(2, 14), Fraction(6, 21)),
    )
    monkeypatch.setattr(Fraction, "__hash__", unexpected)
    groups = overlapping_chart_budgets._chart_family_column_groups(directions)
    assert len(set(groups)) == 2
    assert groups[0] == groups[2]
    assert groups[1] == groups[3]


def test_chart_family_cut_tries_original_directions_when_both_weight_ratios_are_small():
    from tools.risk_research import overlapping_chart_budgets

    pivot = Fraction(1 << 66_000)
    den = 3**20_000
    deviations = [Fraction(i, den) for i in range(1, 140)]
    deviations.append(-sum(deviations, Fraction(0)))
    a = (pivot, *(4 + deviation for deviation in deviations))
    b = (pivot, *(4 - deviation for deviation in deviations))
    rows = a, b, (Fraction(0),) * len(a)
    with pytest.raises(overlapping_chart_budgets._ChartFamilyExpansionLimit) as oversized:
        overlapping_chart_budgets._two_chart_family_frontier(
            rows, [Fraction(0), Fraction(0), Fraction(1, 5)], [Fraction(3, 4), Fraction(3, 4), Fraction(1, 5)]
        )
    search = oversized.value.search
    assert search is not None
    cuts = overlapping_chart_budgets._chart_family_candidate_cuts
    floors = [1] * len(a)
    assert tuple(cuts(search._replace(references=None), floors, 1000)) == ()
    compact = next(cuts(search, floors, 1000))
    assert compact.profile == (Fraction(4, 5) * pivot, *([Fraction(16, 5)] * len(deviations)))


def test_chart_family_cut_retries_original_coefficients_without_a_small_weight_ratio():
    from tools.risk_research import overlapping_chart_budgets

    pivot = Fraction(1, 2**66_000)
    rising = tuple(map(Fraction, range(1, 100)))
    a, b = (pivot,) * 65 + rising, (pivot,) * 65 + rising[::-1]
    rows = a, b, (Fraction(0),) * len(a)
    available = Fraction(4, 5)
    center = Fraction(1, 3) + Fraction(1, 2**100)
    gap = Fraction(1, 2**102)
    lower = Fraction(0), Fraction(0), 1 - available
    upper = center + gap, available - center + gap, lower[-1]
    with pytest.raises(overlapping_chart_budgets._ChartFamilyExpansionLimit) as oversized:
        overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)
    search = oversized.value.search
    assert search is not None
    assert overlapping_chart_budgets._small_chart_weight_ratio(center, available - center) is None
    cuts = overlapping_chart_budgets._chart_family_candidate_cuts
    assert tuple(cuts(search._replace(references=None), [1] * len(a), 10_000)) == ()
    cut = next(cuts(search, [1] * len(a), 10_000))
    assert cut.unit == 1
    assert cut.profile == tuple(center * x + (available - center) * y for x, y in zip(a, b, strict=True))


def test_chart_family_cut_preserves_cancellation_on_the_original_direction_scales(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    t = Fraction(1, 2**80_000)
    differences = [Fraction(i, 1000) + i * t for i in range(1, 63)]
    differences.append(-sum(differences, Fraction(0)))
    first = (1 + t, 1 - t, *(4 + value for value in differences))
    second = (1 - t, 1 + t, *(4 - value for value in differences))
    rows = (first, second, (Fraction(0),) * 65)
    lower = (Fraction(0), Fraction(0), Fraction(1, 5))
    upper = (Fraction(3, 4), Fraction(3, 4), Fraction(1, 5))

    solve = overlapping_chart_budgets._minimum_separated_profile_counts
    cuts = []

    def checked(profiles, *args):
        assert len(profiles) == 1
        cuts.append(profiles[0])
        return solve(profiles, *args)

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", checked)
    n = 1000
    assert minimum_chart_box_profile_counts(
        rows, [1] * 65, lower, upper, Fraction(512, 5 * n), 128 * n - 65
    ) == (n, n, *([2 * n] * 63))
    assert len(cuts) == 2
    compact = cuts[1]
    assert tuple(value / compact[0] for value in compact) == (1, 1, *([4] * 63))
    assert all(value.denominator == 5 for value in compact)


def test_chart_family_uses_a_simple_rational_mass_on_a_narrow_maximizing_interval(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    directions = ((3, 15, 10, 1), (1, 10, 15, 3))
    rows = [tuple(map(Fraction, direction)) for direction in directions]
    rows.extend(
        tuple((1 - Fraction(1, 10**8) - Fraction(i, 2**40_000)) * cost for cost in direction)
        for direction in directions for i in range(1, 35)
    )
    rows.append((Fraction(0),) * 4)
    cap = Fraction(1, 3) + Fraction(1, 2**20)
    lower = [*[Fraction(0)] * 70, Fraction(1, 3)]
    upper = [cap, cap, *[Fraction(1, 128)] * 68, Fraction(1, 3)]
    with pytest.raises(overlapping_chart_budgets._ChartFamilyExpansionLimit):
        overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)
    solve = overlapping_chart_budgets._minimum_separated_profile_counts

    def checked(profiles, *args):
        assert len(profiles) == 1
        return solve(profiles, *args)

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", checked)
    n = 10**16
    assert overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1] * 4, lower, upper, Fraction(14, 3 * n), 14 * n - 4
    ) == (2 * n, 5 * n, 5 * n, 2 * n)


def test_chart_family_compact_cut_stores_a_shared_wide_coefficient_once(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    t = Fraction(1, 2**140_000)
    a = (Fraction(1), *([3 + t, 5 + 3 * t] * 32))
    b = (Fraction(1), *([5 + 3 * t, 3 + t] * 32))
    rows = a, b, (Fraction(0),) * len(a)
    center = Fraction(2, 5)
    lower = Fraction(0), Fraction(0), 1 - 2 * center
    upper = Fraction(3, 4), Fraction(3, 4), lower[-1]
    n = 10_000
    expected = (n, *([2 * n] * 64))
    midpoint = tuple(center * (x + y) for x, y in zip(a, b, strict=True))
    target = sum(x / count for x, count in zip(midpoint, expected, strict=True))
    solve = overlapping_chart_budgets._minimum_separated_profile_counts
    cuts = []

    def checked(profiles, *args):
        assert len(profiles) == 1
        cuts.append(profiles[0])
        return solve(profiles, *args)

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", checked)
    assert minimum_chart_box_profile_counts(rows, [1] * len(a), lower, upper, target, sum(expected) - len(a)) == expected
    assert len(cuts) == 2
    assert cuts[1] == midpoint


def test_chart_family_rounds_a_wide_two_endpoint_tie_on_the_public_path(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    center = Fraction(32_768, 65_537)
    gap = Fraction(1, 10**11)
    tiny = Fraction(1, 2**80_000)
    rows = ((3, 15, 10, 1), (1, 10, 15, 3), (0, 0, 0, 0))
    lower = (0, 0, 1 - 2 * center)
    upper = (center + gap + tiny, center + gap, lower[-1])
    monkeypatch.setattr(overlapping_chart_budgets, "_CHART_FAMILY_FRONTIER_BIT_BUDGET", 4096)
    monkeypatch.setattr(overlapping_chart_budgets, "_CHART_FAMILY_COMPACT_WORK_LIMIT", 4096)
    solve = overlapping_chart_budgets._minimum_separated_profile_counts
    widths = []

    def checked(profiles, *args):
        assert len(profiles) == 1
        widths.append(max(value.denominator.bit_length() for value in profiles[0]))
        return solve(profiles, *args)

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", checked)
    n = 10**12
    assert minimum_chart_box_profile_counts(
        rows, [1] * 4, lower, upper, 14 * center / n, 14 * n - 4
    ) == (2 * n, 5 * n, 5 * n, 2 * n)
    assert widths[0] > 80_000
    assert widths[1:] == [17]


def test_chart_family_keeps_the_exact_midpoint_when_wide_endpoint_coordinates_cancel(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    center = Fraction(32_768, 65_537)
    gap = Fraction(1, 10**11) + Fraction(1, 2**4000)
    rows = ((3, 15, 10, 1), (1, 10, 15, 3), (0, 0, 0, 0))
    lower = (0, 0, 1 - 2 * center)
    upper = (center + gap, center + gap, lower[-1])
    for name in ("_CHART_FAMILY_FRONTIER_BIT_BUDGET", "_CHART_FAMILY_PREFIX_BIT_BUDGET"):
        monkeypatch.setattr(overlapping_chart_budgets, name, 4096)
    solve = overlapping_chart_budgets._minimum_separated_profile_counts
    widths = []

    def checked(profiles, *args):
        assert len(profiles) == 1
        widths.append(max(value.denominator.bit_length() for value in profiles[0]))
        return solve(profiles, *args)

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", checked)
    n = 10**12
    assert minimum_chart_box_profile_counts(
        rows, [1] * 4, lower, upper, 14 * center / n, 14 * n - 4
    ) == (2 * n, 5 * n, 5 * n, 2 * n)
    assert widths[0] > 4000
    assert widths[1:] == [17]


def test_chart_family_recovers_a_bounded_bit_mean_mass_after_the_exact_sum_exceeds_budget(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    available = Fraction(6, 10**6)
    center = available / 2 + Fraction(1, 2**40)
    half_width = available / 3
    rows, lower, upper = [], [], []
    first, second = (3, 18, 4, 1), (1, 4, 18, 3)
    for direction, denominator, start in (
        (first, 2**12_000, center - half_width),
        (second, 5**5168, available - center - half_width),
    ):
        rows.extend([tuple(map(Fraction, direction))] * 41)
        rows.append(tuple(Fraction(99 * cost, 100) for cost in direction))
        upper.extend([start + Fraction(1, denominator), *[half_width / 20] * 41])
        lower.extend([Fraction(0)] * 42)
    rows.append(tuple((2 * center - available) / (1 - available) * cost for cost in second))
    lower.append(1 - available)
    upper.append(1 - available)
    for name in ("_CHART_FAMILY_FRONTIER_BIT_BUDGET", "_CHART_FAMILY_PREFIX_BIT_BUDGET"):
        monkeypatch.setattr(overlapping_chart_budgets, name, 4096)

    solve = overlapping_chart_budgets._minimum_separated_profile_counts
    widths = []

    def checked(profiles, *args):
        assert len(profiles) == 1
        widths.append(max(value.denominator.bit_length() for value in profiles[0]))
        return solve(profiles, *args)

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", checked)
    n = 10**12
    assert overlapping_chart_budgets._minimum_separated_chart_counts(
        rows, [1] * 4, lower, upper, 2 * center * Fraction(718, 1219 * n), 160 * n
    ) == (22_717_595_574_442, 53_277_484_153_830, 53_277_484_153_830, 22_717_595_574_442)
    assert len(widths) == 2
    assert widths[0] > 12_000
    assert widths[1] <= 64


@pytest.mark.parametrize("power", [78, 200])
def test_chart_family_mean_precision_tracks_a_narrow_tie_and_large_budget(monkeypatch, power):
    from tools.risk_research import overlapping_chart_budgets

    shift = Fraction(1, 10**power)
    width = shift / 10
    directions = (3, 13, 3, 1), (1, 3, 13, 3)
    rows, lower, upper = [], [], []
    for sign, direction, denominator in zip((1, -1), directions, (2**12_000, 5**5168), strict=True):
        capacities = (
            (Fraction(1), Fraction(0), Fraction(3, 8) + sign * shift - width + Fraction(1, denominator)),
            *[(Fraction(1), Fraction(0), width / 10)] * 20,
            (Fraction(99, 100), Fraction(0), Fraction(1, 10)),
            (Fraction(1, 2) + (16 * shift if sign < 0 else 0), Fraction(1, 8), Fraction(0)),
        )
        for scale, floor, optional in capacities:
            rows.append(tuple(scale * cost for cost in direction))
            lower.append(floor)
            upper.append(floor + optional)
    for name in ("_CHART_FAMILY_FRONTIER_BIT_BUDGET", "_CHART_FAMILY_PREFIX_BIT_BUDGET"):
        monkeypatch.setattr(overlapping_chart_budgets, name, 4096)

    n = 10 ** (power + 3)
    expected = (n, 2 * n, 2 * n, n)
    target = (Fraction(7, 16) + shift) * 24 / n
    if power == 200:
        with pytest.raises(overlapping_chart_budgets._ChartFamilyExpansionLimit) as oversized:
            overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper, check_growth=False)
        search = oversized.value.search
        assert search is not None
        cuts = tuple(overlapping_chart_budgets._chart_family_candidate_cuts(search, [1] * 4, 6 * n))
        cut, unit = cuts[-1]
        assert unit == 1
        assert 12_000 < max(value.denominator.bit_length() for value in cut) < 25_000
        assert sum(value / count for value, count in zip(cut, expected, strict=True)) == target
        # Decreasing marginal gains certify optimality at this total.
        last = min(value / ((count - 1) * count) for value, count in zip(cut, expected, strict=True))
        following = max(value / (count * (count + 1)) for value, count in zip(cut, expected, strict=True))
        assert following <= last
        assert overlapping_chart_budgets._meets_chart_box(rows, expected, lower, upper, target)
        return

    solve = overlapping_chart_budgets._minimum_separated_profile_counts
    widths = []

    def checked(profiles, *args):
        assert len(profiles) == 1
        widths.append(max(value.denominator.bit_length() for value in profiles[0]))
        return solve(profiles, *args)

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", checked)
    assert overlapping_chart_budgets._minimum_separated_chart_counts(
        rows, [1] * 4, lower, upper, target, 6 * n - 4
    ) == expected
    assert len(widths) == 2
    assert widths[0] > 12_000
    assert 256 < widths[1] < 300


def test_chart_family_retains_an_admissible_grid_mean_on_an_off_center_tie(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    shift = Fraction(1, 10**200)
    width = shift / 10
    center = Fraction(3, 8) + shift
    perturbation = Fraction(1, 2**12_000)
    first_knots = [
        center - width + 4 * width / 101 + i * (2 * width - 4 * width / 101) / 100 + perturbation
        for i in range(101)
    ]
    first_caps = [b - a for a, b in zip((Fraction(0), *first_knots[:-1]), first_knots, strict=True)]
    second_caps = [Fraction(3, 4) - (center - 2 * width) + Fraction(1, 5**5168)]
    first, second = (3, 13, 3, 1), (1, 3, 13, 3)
    rows, lower, upper = [], [], []
    for direction, caps, fixed_scale in (
        (first, first_caps, Fraction(1, 2)),
        (second, second_caps, Fraction(1, 2) + 16 * shift),
    ):
        for scale, floor, optional in (
            *((Fraction(1), Fraction(0), cap) for cap in caps),
            (Fraction(99, 100), Fraction(0), Fraction(1, 10)),
            (fixed_scale, Fraction(1, 8), Fraction(0)),
        ):
            rows.append(tuple(scale * value for value in direction))
            lower.append(floor)
            upper.append(floor + optional)
    for name in ("_CHART_FAMILY_FRONTIER_BIT_BUDGET", "_CHART_FAMILY_PREFIX_BIT_BUDGET"):
        monkeypatch.setattr(overlapping_chart_budgets, name, 4096)

    with pytest.raises(overlapping_chart_budgets._ChartFamilyExpansionLimit) as oversized:
        overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper, check_growth=False)
    search = oversized.value.search
    assert search is not None
    n = 10**203
    counts = (n, 2 * n, 2 * n, n)
    target = (Fraction(7, 16) + shift) * 24 / n
    grid_cut, midpoint_cut = overlapping_chart_budgets._chart_family_candidate_cuts(search, [1] * 4, 6 * n)
    assert grid_cut.unit == midpoint_cut.unit == 1

    def optimal_for_cut(cut):
        assert sum(value / count for value, count in zip(cut, counts, strict=True)) == target
        removed = min(value / ((count - 1) * count) for value, count in zip(cut, counts, strict=True))
        added = max(value / (count * (count + 1)) for value, count in zip(cut, counts, strict=True))
        return added <= removed

    assert optimal_for_cut(grid_cut.profile)
    assert not optimal_for_cut(midpoint_cut.profile)
    assert overlapping_chart_budgets._meets_chart_box(rows, counts, lower, upper, target)


def test_chart_box_retries_compact_cuts_before_a_reflection_shift(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    floor = Fraction(1, 2**300_000)
    first, second = (3, 15, 10, 1) * 4, (1, 10, 15, 3) * 4
    charts = [
        (first, Fraction(2), Fraction(0), Fraction(1, 8) - 2 * floor),
        (first, Fraction(1), Fraction(0), Fraction(5, 8) + 2 * floor),
        (first, Fraction(2), floor, Fraction(0)),
        (second, Fraction(3), floor, Fraction(0)),
        (second, Fraction(2), Fraction(1, 8) - floor, Fraction(0)),
        (second, Fraction(1), Fraction(0), Fraction(17, 40)),
        *[(second, Fraction(64 - i, 64), Fraction(0), Fraction(1, 30)) for i in range(1, 15)],
    ]
    rows = [tuple(scale * value for value in direction) for direction, scale, _, _ in charts]
    lower = [lo for _, _, lo, _ in charts]
    upper = [lo + cap for _, _, lo, cap in charts]
    grids = []
    charges = []
    candidates = overlapping_chart_budgets._chart_family_grid_candidate_cuts
    separate = overlapping_chart_budgets._minimum_separated_profile_counts

    def checked_candidates(search, *args):
        grids.append((search.available.denominator.bit_length(), len(search.knots)))
        yield from candidates(search, *args)

    def checked_separation(profiles, *args):
        assert len(profiles) == 1
        counts = separate(profiles, *args)
        assert counts is not None
        charges.append(sum(counts))
        return counts

    monkeypatch.setattr(overlapping_chart_budgets, "_chart_family_grid_candidate_cuts", checked_candidates)
    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", checked_separation)
    n = 1000
    counts = overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1] * 16, lower, upper, Fraction(35, n), 56 * n - 16
    )
    assert counts == (2 * n, 5 * n, 5 * n, 2 * n) * 4
    assert grids == [(4, 17), (300_001, 17)]
    assert charges == [55_775, 55_965, 55_965, 56_000]

    with pytest.raises(overlapping_chart_budgets._ChartFamilyExpansionLimit) as oversized:
        overlapping_chart_budgets._two_chart_family_frontier(rows[::-1], lower[::-1], upper[::-1])
    search = oversized.value.search
    assert search is not None
    assert search.available.denominator.bit_length() == 4
    assert search.unshifted is None


def test_chart_box_skips_denominator_search_when_fitting_floors_are_feasible(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args):
        pytest.fail("there is no separating constraint to normalize")

    monkeypatch.setattr(overlapping_chart_budgets, "_wide_common_chart_denominator", unexpected)
    a, b, z = Fraction(1, 2**4096), Fraction(1, 3**2600), Fraction(0)
    rows = ((a, z), (z, b), (a, b))
    lower = (0, 0, 0)
    upper = (Fraction(1, 2), Fraction(3, 4), 1)
    assert minimum_chart_box_profile_counts(rows, [1, 1], lower, upper, 1, 100) == (1, 1)


def test_two_chart_separation_skips_the_wide_common_denominator_probe(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args):
        pytest.fail("two rows bypass the chart-family frontier")

    monkeypatch.setattr(overlapping_chart_budgets, "_wide_common_chart_denominator", unexpected)
    den = 2**4000 + 1
    rows = ((Fraction(1, den), 0), (0, Fraction(1, 2 * den + 1)))
    assert minimum_chart_box_profile_counts(rows, [1, 1], [0, 0], [1, 1], Fraction(1, 2 * den), 1) == (2, 1)


def test_common_chart_denominator_respects_its_work_budget(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    unit = 2**3000 + 1
    rows = ((Fraction(1, 3 * unit), Fraction(1, 5 * unit)),)
    common = overlapping_chart_budgets._wide_common_chart_denominator
    assert common(rows) == unit
    monkeypatch.setattr(overlapping_chart_budgets, "_CHART_FAMILY_DENOMINATOR_WORK", 1)
    assert common(rows) == 1


def test_chart_rescaling_preserves_shared_wide_coefficient_payloads(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    unit = 2**300 + 1
    wide_den = unit * 2**64_000
    q, d, zero = Fraction(1, wide_den), Fraction(1, unit), Fraction(0)
    n = 3_000
    rows = ((q,) * n, (zero,) * n, (zero,) * (n - 1) + (d,))
    dominance = overlapping_chart_budgets._dominance_restricted_chart_upper
    observed = []

    def checked(support, *args):
        values = [value for _, value in support[0]]
        assert len(values) == n
        assert values[0] == Fraction(1, 2**64_000)
        assert all(value is values[0] for value in values)
        observed.append(True)
        return dominance(support, *args)

    monkeypatch.setattr(overlapping_chart_budgets, "_dominance_restricted_chart_upper", checked)
    caps = (Fraction(1, 2), Fraction(1, 2), Fraction(1))
    assert minimum_chart_box_profile_counts(rows, [1] * n, [0, 0, 0], caps, d / 4, 1) is None
    assert observed == [True]

    distinct = (tuple(Fraction(i, wide_den) for i in (1, 3, 5)),)
    monkeypatch.setattr(overlapping_chart_budgets, "_CHART_FAMILY_FRONTIER_BIT_BUDGET", 128_256)
    assert overlapping_chart_budgets._bounded_rescale_chart_rows(distinct, unit) is None


def test_chart_family_search_removes_a_wide_common_coefficient_unit(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    center = Fraction(32_768, 65_537)
    gap = Fraction(1, 10**11)
    unit = Fraction(1, 2**280_000)
    directions = (3, 15, 10, 1), (1, 10, 15, 3)
    rows = [tuple(unit * Fraction((100 - i) * cost, 100) for cost in direction)
            for direction in directions for i in range(20)]
    rows.append((Fraction(0),) * 4)
    lower = [Fraction(0)] * 40 + [1 - 2 * center]
    upper = ([center + gap] + [gap / 10] * 19) * 2 + [lower[-1]]

    solve = overlapping_chart_budgets._minimum_separated_profile_counts
    widths = []

    def checked(profiles, *args):
        assert len(profiles) == 1
        widths.append(max(cost.denominator.bit_length() for cost in profiles[0]))
        return solve(profiles, *args)

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", checked)
    n = 10**12
    assert minimum_chart_box_profile_counts(rows, [1] * 4, lower, upper, 14 * center * unit / n, 14 * n - 4) == (
        2 * n, 5 * n, 5 * n, 2 * n
    )
    assert len(widths) == 2 and max(widths) < 128


@pytest.mark.parametrize(("bits", "last", "power"), [(132_000, 4, 12), (190_000, 5, 16)])
def test_chart_family_keeps_one_exact_cut_when_the_box_has_no_common_denominator(monkeypatch, bits, last, power):
    from tools.risk_research import overlapping_chart_budgets

    t = Fraction(1, 2**bits)
    direction = (Fraction(3), 15 + 25 * t, Fraction(10), 1 + last * t)
    rows = [tuple(Fraction(100 - i, 100) * cost for cost in family)
            for family in (direction, direction[::-1]) for i in range(20)]
    rows.append((Fraction(0),) * 4)
    center = Fraction(32_768, 65_537)
    lower = [Fraction(0)] * 40 + [1 - 2 * center]
    upper = ([center + Fraction(1, 10**11)] + [Fraction(1, 10**12)] * 19) * 2 + [lower[-1]]

    solve = overlapping_chart_budgets._minimum_separated_profile_counts
    cuts = []

    def checked(profiles, *args):
        assert len(profiles) == 1
        cuts.append(profiles[0])
        return solve(profiles, *args)

    monkeypatch.setattr(overlapping_chart_budgets, "_minimum_separated_profile_counts", checked)
    n = 10**power
    target = center * (14 + (10 + last) * t) / n
    assert minimum_chart_box_profile_counts(rows, [1] * 4, lower, upper, target, 14 * n - 4) == (2 * n, 5 * n, 5 * n, 2 * n)
    assert len(cuts) == 2
    if last == 4:
        assert cuts[1] == (1, Fraction(25, 4), Fraction(25, 4), 1)
    else:
        assert cuts[1] == tuple(center * cost for cost in (4 + 5 * t, 25 + 25 * t, 25 + 25 * t, 4 + 5 * t))


def test_chart_family_frontier_can_pool_zero_floors_with_either_positive_family():
    from tools.risk_research import overlapping_chart_budgets

    first_grid, zero_grid, second_grid = 3**190, 5**135, 2**290
    first_floor = Fraction(first_grid - 2, 32 * first_grid)
    second_floor = Fraction(1, second_grid)
    first, second = (3, 18, 4, 1), (1, 4, 18, 3)
    zero = Fraction(0)
    rows = [
        tuple(Fraction(scale) * coefficient for coefficient in direction)
        for direction, scale in (
            (first, 25),
            (second, 25),
            (first, 22),
            (second, 22),
            (first, 1),
            (second, first_floor / second_floor),
        )
    ] + [(zero,) * 4] * 28
    lower = [zero] * 4 + [
        first_floor,
        second_floor,
        Fraction(1, 16 * zero_grid),
        Fraction(1, 16 * first_grid),
    ] + [zero] * 26
    upper = [Fraction(7, 10)] * 2 + [Fraction(1, 2)] * 2 + lower[4:]
    frontier = overlapping_chart_budgets._two_chart_family_frontier
    exact = frontier(rows, lower, upper, check_growth=False)
    assert exact is not None
    for profiles, lo, hi in ((rows, lower, upper), (rows[::-1], lower[::-1], upper[::-1])):
        guarded = frontier(profiles, lo, hi)
        assert guarded is not None
        assert set(guarded) == set(exact)


def test_chart_family_frontier_shares_a_capacity_grid_with_zero_risk_charts():
    from tools.risk_research import overlapping_chart_budgets

    first, second = 2**300, 3**190
    zero, one = Fraction(0), Fraction(1)
    rows = [(one, zero)] * 34 + [(zero, one), (zero, zero)]
    lower = [zero] * len(rows)
    upper = [Fraction(7, 8), *[Fraction(1, first)] * 16, *[Fraction(1, second)] * 17, one, Fraction(1, first * second)]
    frontier = overlapping_chart_budgets._two_chart_family_frontier
    exact = frontier(rows, lower, upper, check_growth=False)
    assert exact is not None
    assert frontier(rows, lower, upper) == exact


def test_chart_family_frontier_keeps_capacity_factors_already_in_fixed_mass(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    first, second = 2**300, 3**190
    zero, one = Fraction(0), Fraction(1)
    fixed = Fraction(1, first * second)
    rows = [(one, zero)] * 35 + [(zero, one)]
    lower = [zero] * 34 + [fixed, zero]
    upper = [Fraction(7, 8), *[Fraction(1, first)] * 16, *[Fraction(1, second)] * 17, fixed, one]
    frontier = overlapping_chart_budgets._two_chart_family_frontier
    exact = frontier(rows, lower, upper, check_growth=False)
    assert exact is not None
    starting_sum = overlapping_chart_budgets._chart_family_starting_sum

    def checked_sum(terms, guarded, **options):
        assert guarded
        return starting_sum(terms, guarded, **options)

    monkeypatch.setattr(overlapping_chart_budgets, "_chart_family_starting_sum", checked_sum)
    assert frontier(rows, lower, upper) == exact


def test_chart_family_starting_sum_keeps_the_original_group_order_candidate():
    from tools.risk_research import overlapping_chart_budgets

    denominators = (2**300 - 1, 7 * 2**298 - 1)
    terms = [Fraction(1, 12 * denominator) for denominator in denominators for _ in range(3)]
    terms.extend(Fraction(denominator - 2, 8 * denominator) for denominator in denominators)
    terms.extend(Fraction(1, 2**i) for i in range(10, 40))
    assert overlapping_chart_budgets._chart_family_starting_sum(terms, True) == sum(terms)


def test_chart_family_frontier_retains_absolute_masses_after_floor_cancellation():
    from tools.risk_research import overlapping_chart_budgets

    floor = Fraction(1, 2**10_000)
    capacities = [Fraction(1, 2) - floor, *[Fraction(1, 4096)] * 40]
    scales = [Fraction(2), *(Fraction(4096 + i, 4096) for i in range(40))]
    charts = list(zip(scales, [floor, *[Fraction(0)] * 40], capacities, strict=True))
    curve = overlapping_chart_budgets._chart_family_mass_curve(charts, True, True)
    assert curve is not None
    assert curve[0][0] == floor
    assert all(mass.denominator <= 4096 for mass in curve[0][1:])
    rows = [(3 * s, s) for s in scales] + [(Fraction(1), Fraction(4))]
    lower = [floor, *[Fraction(0)] * 41]
    upper = [Fraction(1, 2), *capacities[1:], Fraction(3, 4)]
    assert overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1, 1], lower, upper, Fraction(6), 10
    ) == (2, 1)


def test_chart_family_frontier_retains_absolute_masses_after_later_cancellation():
    from tools.risk_research import overlapping_chart_budgets

    tiny = Fraction(1, 2**10_000)
    floor = Fraction(1, 4) - tiny
    scales = [Fraction(3), Fraction(2), *(Fraction(1) + Fraction(i, 80) for i in range(40))]
    capacities = [Fraction(1, 4), tiny, *[Fraction(1, 160)] * 40]
    lower = [Fraction(0), floor, *[Fraction(0)] * 40]
    curve = overlapping_chart_budgets._chart_family_mass_curve(list(zip(scales, lower, capacities, strict=True)), True, True)
    assert curve is not None
    assert curve[0][:3] == [floor, floor + Fraction(1, 4), Fraction(1, 2)]
    assert all(mass.denominator <= 160 for mass in curve[0][2:])


@pytest.mark.parametrize(("early", "floor_power", "tail_grid"), [(16, 65_536, 3**170), (18, 70_000, 5**120)])
def test_chart_family_recovers_feasible_knots_after_a_bounded_absolute_prefix(early, floor_power, tail_grid, monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    zero, floor = Fraction(0), Fraction(1, 2**floor_power)
    cap = Fraction(1, 64)
    start = early * cap + Fraction(1, 128)
    tail = Fraction(1, tail_grid)
    charts = [(Fraction(early + 2 - i), zero, cap) for i in range(early)]
    charts.append((Fraction(2), floor, Fraction(1, 128) - floor))
    charts.extend((1 + Fraction(i, 4096), zero, tail) for i in range(40))

    curve = overlapping_chart_budgets._chart_family_mass_curve(charts, True, True)
    assert curve is not None
    assert curve[0][: early + 1] == [floor + i * cap for i in range(early + 1)]
    assert curve[0][early + 1 :] == [start + i * tail for i in range(41)]

    rows = [(scale, 2 * scale) for scale, _, _ in charts] + [(Fraction(2), Fraction(1))]
    lower = [lo for _, lo, _ in charts] + [zero]
    upper = [lo + capacity for _, lo, capacity in charts] + [1 - start]
    moment = sum(scale * cap for scale, _, _ in charts[:early]) + Fraction(1, 64)
    expected = []
    for i in range(41):
        second_mass = 1 - start - i * tail
        expected.append((moment + 2 * second_mass, 2 * moment + second_mass))
        moment += (1 + Fraction(39 - i, 4096)) * tail
    assert overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper) == tuple(expected)

    monkeypatch.setattr(overlapping_chart_budgets, "_CHART_FAMILY_CANCELLATION_BIT_BUDGET", 1 << 20)
    assert overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper) == tuple(expected)

    # Without a feasible-window hint the untrimmed curve still needs the
    # separate late-discovery allowance and refuses this narrower budget.
    monkeypatch.setattr(overlapping_chart_budgets, "_chart_family_absolute_minimum", lambda *args: None)
    with pytest.raises(overlapping_chart_budgets._ChartFamilyArithmeticLimit, match="probe budget"):
        overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)


def test_chart_family_does_not_rebuild_a_wide_optional_mass_after_early_cancellation():
    from tools.risk_research import overlapping_chart_budgets

    class AbsoluteMass(Fraction):
        def __add__(self, other):
            return AbsoluteMass(super().__add__(other))

        def __sub__(self, other):
            if self.denominator.bit_length() < other.denominator.bit_length():
                pytest.fail("a narrow absolute mass should not reconstruct the wide optional mass")
            return super().__sub__(other)

    floor = AbsoluteMass(1, 2**65_536)
    first = Fraction(1, 2) - Fraction(floor)
    tail = Fraction(1, 3**100)
    changes = [(Fraction(2), first)] + [(Fraction(1), tail)] * 4_000
    masses = overlapping_chart_budgets._chart_family_absolute_masses(
        changes, floor, None, late_cancellation=False
    )
    assert masses == [floor, *(Fraction(1, 2) + i * tail for i in range(4_001))]


def test_chart_family_retries_a_late_absolute_curve_after_optional_moment_rejection():
    from tools.risk_research import overlapping_chart_budgets

    zero, floor = Fraction(0), Fraction(1, 2**65_536)
    charts = [(Fraction(18 - i), zero, Fraction(1, 64)) for i in range(16)]
    charts.append((Fraction(2), floor, Fraction(1, 128) - floor))
    charts.extend((1 + Fraction(i, grid), zero, Fraction(1, 4096)) for grid in (3**170, 5**116) for i in (-1, 1))
    charts.extend([(Fraction(1), zero, Fraction(1, 4096))] * 36)
    with pytest.raises(overlapping_chart_budgets._ChartFamilyArithmeticLimit, match="probe budget"):
        overlapping_chart_budgets._chart_family_optional_curve(charts, True, True, 1)

    rows = [(scale, 4 * scale) for scale, _, _ in charts] + [(Fraction(1, 16), Fraction(1, 8))]
    lower = [lo for _, lo, _ in charts] + [zero]
    upper = [lo + capacity for _, lo, capacity in charts] + [Fraction(95, 128)]
    for n, expected in ((10**8, (806_556_401, 1_606_251_226)), (10**12, (8_065_564_010_343, 16_062_512_252_531))):
        assert minimum_chart_box_profile_counts(rows, [1, 1], lower, upper, Fraction(1, n), 100 * n) == expected


@pytest.mark.parametrize("reverse", [False, True])
def test_chart_family_frontier_does_not_copy_a_wide_floor_to_the_opposite_grid(monkeypatch, reverse):
    from tools.risk_research import overlapping_chart_budgets

    count = 80
    floor = Fraction(1, 2**10_000)
    rows = [tuple(map(Fraction, (3, 18, 4, 0)))]
    rows.extend(tuple(map(Fraction, (0, 4 * i, 18 * i, 3 * i))) for i in range(1, count + 1))
    lower = [floor, *[Fraction(0)] * count]
    upper = [floor + Fraction(3, 4), *[Fraction(1, 2 * count)] * count]
    if reverse:
        rows.reverse()
        lower.reverse()
        upper.reverse()

    monkeypatch.setattr(overlapping_chart_budgets, "_CHART_FAMILY_FRONTIER_BIT_BUDGET", 0)
    with pytest.raises(overlapping_chart_budgets._ChartFamilyExpansionLimit) as caught:
        overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)
    search = caught.value.search
    assert search is not None
    assert search.available == 1
    expected = [Fraction(i, 2 * count) for i in range(count, 3 * count // 2 + 1)]
    expected.append(Fraction(3, 4) + floor)
    if reverse:
        expected = [1 - mass for mass in reversed(expected)]
    assert [knot.first_mass(search.available) for knot in search.knots] == expected
    assert sum(knot.mass.denominator.bit_length() > 256 for knot in search.knots) == 1


def test_chart_family_expansion_keeps_wide_zero_mass_out_of_stored_knots(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    count = 1024
    fixed_zero = Fraction(1, 2**65_536)
    first = tuple(map(Fraction, (3, 18, 4, 1)))
    second = (1, 4, 18, 3)
    rows = [first, *(tuple(Fraction(count + i, count) * cost for cost in second) for i in range(count))]
    rows.append((Fraction(0),) * 4)
    lower = [*[Fraction(0)] * (count + 1), fixed_zero]
    upper = [Fraction(3, 4), *[Fraction(1, count)] * count, fixed_zero]
    original = overlapping_chart_budgets._two_chart_family_frontier
    expansions = []

    def check_storage(*args, **kwargs):
        try:
            return original(*args, **kwargs)
        except overlapping_chart_budgets._ChartFamilyExpansionLimit as error:
            search = error.search
            assert search is not None
            expansions.append(len(search.knots))
            assert search.available == 1 - fixed_zero
            assert search.knots[0] == (Fraction(0), False)
            assert search.knots[-1] == (Fraction(3, 4), False)
            assert search.knots[1:-1] == [(Fraction(i, count), True) for i in range(count - 1, count // 4 - 1, -1)]
            # Even when no positive family floor can cancel the wide offset,
            # the exception retains the narrow source grid for the cut checks.
            assert max(knot.mass.denominator for knot in search.knots) == count
            raise

    monkeypatch.setattr(overlapping_chart_budgets, "_two_chart_family_frontier", check_storage)
    assert overlapping_chart_budgets.minimum_chart_box_profile_counts(rows, [1] * 4, lower, upper, 10, 16) == (2, 3, 6, 2)
    assert expansions == [770]


def test_chart_family_reflection_skips_copying_knots_outside_the_feasible_window(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    count = 64
    floor = Fraction(1, 2**14_000)
    mandatory = [floor, Fraction(1, 8) - floor / 2]
    first_capacity, second_capacity = Fraction(3, 8), Fraction(1, 2)
    rows = [(Fraction(1), Fraction(2)), (Fraction(2), Fraction(4))]
    rows.extend((Fraction(i), Fraction(2 * i)) for i in range(3, count + 3))
    rows.extend((Fraction(2 * i), Fraction(i)) for i in range(1, 2 * count + 1))
    lower = [*mandatory, *[Fraction(0)] * (3 * count)]
    upper = [*mandatory, *[first_capacity / count] * count, *[second_capacity / (2 * count)] * (2 * count)]

    def unexpected_copy(*args, **kwargs):
        pytest.fail("Only the endpoint windows are feasible on these grids")

    monkeypatch.setattr(overlapping_chart_budgets, "_chart_family_shifted_masses", unexpected_copy)
    a = Fraction(1, 4) + first_capacity * Fraction(sum(range(3, count + 3)), count)
    b = second_capacity * Fraction(sum(range(1, 2 * count + 1)), 2 * count)
    # The feasible interval loses half the tiny floor. At each endpoint
    # this comes from the last, lowest-slope segment of one family.
    assert overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper) == (
        (a + 2 * b - 3 * floor / 2, 2 * a + b - 3 * floor),
        (a + 2 * b - floor, 2 * a + b - floor / 2),
    )


def test_chart_family_wide_dyadic_prefixes_keep_the_exact_width_charge(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets as charts

    class DyadicMass(Fraction):
        def __add__(self, other):
            return DyadicMass(super().__add__(other))

        def __sub__(self, other):
            pytest.fail("Dyadic prefix width uses the difference numerator without normalization")

    bits = 131_072
    den = 1 << bits
    floor = DyadicMass(Random(127).getrandbits(bits - 2) | 1, den)
    start = Fraction(den // 2 + 1, den)
    step = Fraction(2, den)
    near = [start + i * step for i in range(251)]
    changes = [
        (Fraction(3), start - floor),
        *[(Fraction(2), step)] * 250,
        (Fraction(1), Fraction(3, 4) - near[-1]),
    ]
    differences = (mass.numerator - floor.numerator for mass in near)
    budget = bits + sum((delta - 1).bit_count() - delta.bit_count() + 1 for delta in differences)
    monkeypatch.setattr(charts, "_CHART_FAMILY_PREFIX_BIT_BUDGET", budget)
    assert charts._chart_family_mass_prefix_cancels(floor, changes, None)
    assert charts._chart_family_absolute_masses(changes, floor, None, late_cancellation=False) == [
        floor, *near, Fraction(3, 4)
    ]
    monkeypatch.setattr(charts, "_CHART_FAMILY_PREFIX_BIT_BUDGET", budget - 1)
    assert not charts._chart_family_mass_prefix_cancels(floor, changes, None)
    assert charts._chart_family_absolute_masses(changes, floor, None, late_cancellation=False) is None


def test_chart_family_knot_merge_keeps_one_reflection_for_a_run_of_direct_knots(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets as charts

    reflections: list[Fraction] = []

    class NativeMass(Fraction):
        def __add__(self, other):
            pytest.fail("The merge compares against one reflected coordinate")

    class AvailableMass(Fraction):
        def __sub__(self, other):
            reflections.append(other)
            return super().__sub__(other)

    available = AvailableMass(1 - Fraction(1, 2**65_536))
    first = [NativeMass(0), *(NativeMass(i, 1024) for i in range(1, 81)), NativeMass(1)]
    second = [Fraction(0), Fraction(1, 8), Fraction(1, 4), Fraction(1, 3), Fraction(available)]
    low, high = Fraction(0), Fraction(available)
    scaled_native = []
    scale = charts._chart_family_scale_numerator

    def count_scalings(numerator, multiplier):
        if numerator == second[-2].numerator and multiplier == available.denominator:
            scaled_native.append(numerator)
        return scale(numerator, multiplier)

    monkeypatch.setattr(charts, "_chart_family_scale_numerator", count_scalings)
    assert charts._chart_family_knots(first, second, available, low, high) == [
        *(charts._ChartFamilyKnot(x, False) for x in first[:-1]),
        *(charts._ChartFamilyKnot(y, True) for y in reversed(second[1:-1])),
        charts._ChartFamilyKnot(high, False),
    ]
    assert reflections == [low, high]
    assert scaled_native == [second[-2].numerator]


def test_chart_family_merge_aligns_unequal_wide_dyadic_denominators():
    from tools.risk_research import overlapping_chart_budgets as charts

    den = 1 << 131_072
    pivot = (Random(23).getrandbits(131_070) + den // 2) | 1
    first = [Fraction(pivot + 2 * i, den) for i in range(200)]
    second = [Fraction(2 * den - 2 * pivot - 4 * i - 1, 2 * den) for i in reversed(range(200))]
    low, high = Fraction(1, 4), Fraction(3, 4)
    expected = [charts._ChartFamilyKnot(low, False)]
    expected.extend(
        knot for direct, native in zip(first, reversed(second), strict=True)
        for knot in (charts._ChartFamilyKnot(direct, False), charts._ChartFamilyKnot(native, True))
    )
    expected.append(charts._ChartFamilyKnot(high, False))
    assert charts._chart_family_knots(first, second, Fraction(1), low, high) == expected
    assert charts._chart_family_scale_numerator(first[0].numerator, 2) < (1 - second[-1]).numerator


def test_chart_family_merges_unequal_wide_binary_and_odd_cofactors():
    from tools.risk_research import overlapping_chart_budgets as charts

    den = 1 << 262_144
    pivot = (den // 2 + Random(5).getrandbits(262_140)) | 1
    available = Fraction(6, 7)
    direct = Fraction(pivot, den)
    reflected = [Fraction(den - pivot + 2 * i, den) for i in range(1, 101)]
    assert charts._chart_family_knots([direct], reflected, available, Fraction(0), available) == [
        charts._ChartFamilyKnot(Fraction(0), False),
        *(charts._ChartFamilyKnot(x, True) for x in reversed(reflected)),
        charts._ChartFamilyKnot(direct, False),
        charts._ChartFamilyKnot(available, False),
    ]
    assert charts._chart_family_knot_cofactors(den, 7 * den, 0) == ((1, 7), 0)

    den = (1 << 131_072) - 1
    pivot = den // 2 + Random(12).getrandbits(131_069)
    first = [Fraction(3 * pivot + 30 * i + 1, 3 * den) for i in range(120)]
    second = [Fraction(5 * (den - pivot) - 50 * i - 3, 5 * den) for i in reversed(range(120))]
    low, high = Fraction(1, 4), Fraction(3, 4)
    expected = [charts._ChartFamilyKnot(low, False)]
    expected.extend(
        knot for x, y in zip(first, reversed(second), strict=True)
        for knot in (charts._ChartFamilyKnot(x, False), charts._ChartFamilyKnot(y, True))
    )
    expected.append(charts._ChartFamilyKnot(high, False))
    assert charts._chart_family_knots(first, second, Fraction(1), low, high) == expected
    factors, _ = charts._chart_family_knot_cofactors(3 * den, 5 * den, 1 << 22)
    assert factors == (3, 5)


@pytest.mark.parametrize("saturated", [False, True])
def test_chart_family_skips_width_measurements_below_the_feasible_absolute_grid(monkeypatch, saturated):
    from tools.risk_research import overlapping_chart_budgets as charts

    den = (1 << 131_072) - 1
    zero = Fraction(0)
    floor = Fraction(Random(12).getrandbits(131_069), den)
    start = Fraction(den // 2, den)
    tail = Fraction(1, den)
    last_wide = start + 120 * tail
    last = Fraction(15, 16)
    first = [(Fraction(3), floor, zero), (Fraction(3), zero, start - floor)]
    first.extend([(Fraction(1), zero, tail)] * 120)
    first.append((Fraction(1, 2), zero, last - last_wide))
    opposite_cap = Fraction(1, 32) if saturated else Fraction(1, 8)
    rows = [(scale, 2 * scale) for scale, _, _ in first] + [(Fraction(2), Fraction(1)), (zero, zero)]
    lower = [lo for _, lo, _ in first] + [zero, zero]
    upper = [lo + capacity for _, lo, capacity in first] + [opposite_cap, Fraction(1)]
    checked_masses = []
    measure = charts._chart_family_added_mass_bits

    def checked(absolute, *args):
        checked_masses.append(absolute)
        return measure(absolute, *args)

    monkeypatch.setattr(charts, "_chart_family_added_mass_bits", checked)
    available = min(Fraction(1), last + opposite_cap)
    masses = (last,) if saturated else (Fraction(7, 8), last)
    expected = []
    for mass in masses:
        moment = 3 * start + 120 * tail + (mass - last_wide) / 2
        other = available - mass
        expected.append((moment + 2 * other, 2 * moment + other))

    assert charts._two_chart_family_frontier(rows, lower, upper) == tuple(expected)
    assert checked_masses == ([last] if saturated else [last_wide, last])


def test_chart_family_keeps_a_bounded_frontier_after_wide_dyadic_prefixes():
    from tools.risk_research import overlapping_chart_budgets as charts

    zero = Fraction(0)
    floor = Fraction(1, 2**65_536)
    start = Fraction(1, 4)
    early = Fraction(1, 1024)
    first_tail, second_tail = sorted((Fraction(1, 3**170), Fraction(1, 5**116)), reverse=True)
    first = [
        *[(Fraction(3), zero, early)] * 130,
        (Fraction(2), floor, start - 130 * early - floor),
        (Fraction(1), zero, first_tail),
        (Fraction(1), zero, second_tail),
    ]
    rows = [(scale, 4 * scale) for scale, _, _ in first] + [(Fraction(1, 16), Fraction(1, 8))]
    lower = [lo for _, lo, _ in first] + [zero]
    upper = [lo + capacity for _, lo, capacity in first] + [Fraction(3, 4)]
    fixed_moment = 2 * start + 130 * early
    expected = []
    for extra in (zero, first_tail, first_tail + second_tail):
        moment = fixed_moment + extra
        other = 1 - start - extra
        expected.append((moment + other / 16, 4 * moment + other / 8))
    assert charts._two_chart_family_frontier(rows, lower, upper) == tuple(expected)


def test_chart_family_grid_mean_checks_odd_factors_before_spending_the_binary_budget(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets as charts

    odd = (1 << 1_431_613) + 1
    denominator = odd << 104_384
    available = 1 - Fraction(1, denominator)
    grid = 1 << 130
    bounds = (
        (Fraction(1, 8), False),
        (Fraction(3, 4) - Fraction(1, 3 * denominator), True),
        (Fraction(1, 2) - Fraction(1, 3 * denominator), True),
        (Fraction(3, 4), False),
    )
    total = sum((available - mass if reflected else mass) * grid // 1 for mass, reflected in bounds)
    calls = []
    grid_factor = charts._chart_family_grid_factor

    def record(left, right, work):
        calls.append((left, right))
        return grid_factor(left, right, work)

    monkeypatch.setattr(charts, "_chart_family_grid_factor", record)
    assert charts._chart_family_grid_total(
        (charts._ChartFamilyKnot(*bound) for bound in bounds), available, grid
    ) == total
    assert calls == [(odd, 3 * odd)]

    small = charts._ChartFamilyKnot(Fraction(5, 18), True)
    available = Fraction(7, 12)
    assert charts._chart_family_grid_total((small, small), available, grid) == 2 * ((available - small.mass) * grid // 1)
    assert calls == [(odd, 3 * odd)]


def test_chart_family_grid_mean_uses_the_unshifted_schedule_after_a_binary_saving():
    from tools.risk_research import overlapping_chart_budgets as charts

    words = 19_000
    odd = (1 << (64 * words)) - 1
    grid = 1 << 130
    available = 1 - Fraction(1, 2 * odd)

    def native_mass(odd_denominator, multiplier, remainder_words, offset, cofactor):
        # Prescribe the scaled remainder so the first two shifted
        # comparisons fit, leaving the last one dependent on reduction.
        shift = 129 if multiplier == 2 else 130
        remainder = (1 << (64 * remainder_words - 2)) + offset
        residue = remainder * pow(cofactor, -1, 1 << shift) % (1 << shift)
        numerator = (residue * odd_denominator + remainder) >> shift
        if multiplier == 2 and numerator % 2 == 0:
            numerator += odd_denominator
        return Fraction(numerator, multiplier * odd_denominator)

    first = native_mass(odd - 2, 2, 10_510, 2, 3)
    second = native_mass(odd, 1, 8000, (1 << 128) + 2, 1)
    third = native_mass(odd, 1, words, 0, 1)
    assert available > first > second > third
    assert (first.denominator, second.denominator, third.denominator) == (2 * (odd - 2), odd, odd)
    expected = sum((available - mass) * grid // 1 for mass in (first, second, third))
    assert charts._chart_family_grid_total(
        (charts._ChartFamilyKnot(mass, True) for mass in (first, second, third)), available, grid
    ) == expected


def test_chart_family_grid_mean_keeps_required_factors_across_a_speculative_reduction():
    from math import gcd

    from tools.risk_research import overlapping_chart_budgets as charts

    odd = (1 << 680_000) - 1
    shift = 640_000
    available_den = odd << shift
    shared_den = 3 * odd << (shift - 1)
    available = 1 - Fraction(1, available_den)
    grid = 1 << 130
    numerator = 15 * (available_den - 1) // 16 - 1
    while gcd(numerator, available_den - 1) != 1:
        numerator -= 1
    masses = (
        Fraction(numerator, available_den - 1),
        Fraction(11, 16) - Fraction(1, 1 << shift),
        Fraction(10, 16) - Fraction(1, shared_den),
        Fraction(3, 5),
        Fraction(1, 2) - Fraction(1, shared_den),
    )
    expected = sum((available - mass) * grid // 1 for mass in masses)
    assert charts._chart_family_grid_total(
        (charts._ChartFamilyKnot(mass, True) for mass in masses), available, grid
    ) == expected


def test_chart_family_complement_grid_mean_recovers_four_near_one_remainders(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets as charts

    odd = (1 << 768_000) - 1
    shift = 1 << 512_000
    available = 1 - Fraction(1, odd * shift)
    coarse = 1 << 56
    grid = 1 << 130
    masses = [
        Fraction(3, 4) + Fraction(offset, coarse) - Fraction(1, denominator)
        for offset, denominator in zip((14, 12, 9, 5), (shift, (odd + 2) * shift, 3 * odd * shift, shift), strict=True)
    ]
    low = available - (Fraction(3, 4) + Fraction(15, coarse))
    high = Fraction(1, 4) - Fraction(2, coarse)
    knots = [
        charts._ChartFamilyKnot(low, False),
        *(charts._ChartFamilyKnot(mass, True) for mass in masses),
        charts._ChartFamilyKnot(high, False),
    ]
    expected = sum(knot.first_mass(available) * grid // 1 for knot in knots)
    assert charts._chart_family_grid_total(iter(knots), available, grid) is None

    def no_replay(*args, **kwargs):
        pytest.fail("All four complemented comparisons fit without the original pass")

    monkeypatch.setattr(charts, "_chart_family_grid_total", no_replay)
    assert charts._chart_family_grid_mean_total(knots, 0, len(knots), available, grid) == expected


def test_chart_family_complement_grid_mean_replays_an_original_accepted_slice(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets as charts

    odd = (1 << 2048) - 1
    available = 1 - Fraction(1, odd)
    grid = 1 << 130
    first = Fraction(3, 4) - Fraction(1, 3 * odd)
    second = Fraction(1, 2) - Fraction(1, 3 * odd)
    knots = [
        charts._ChartFamilyKnot(Fraction(0), False),
        charts._ChartFamilyKnot(first, True),
        charts._ChartFamilyKnot(second, True),
        charts._ChartFamilyKnot(available, False),
    ]
    span = knots[1:3]
    expected = sum(knot.first_mass(available) * grid // 1 for knot in span)
    monkeypatch.setattr(charts, "_CHART_FAMILY_GRID_COMPARISON_WORK", 300)
    raw = charts._chart_family_grid_total
    assert raw(iter(span), available, grid) == expected

    replays = []

    def record(knots, *args, **kwargs):
        replays.append(tuple(knots))
        return raw(iter(replays[-1]), *args, **kwargs)

    monkeypatch.setattr(charts, "_chart_family_grid_total", record)
    assert charts._chart_family_grid_mean_total(knots, 1, 3, available, grid) == expected
    assert replays == [tuple(span)]


def test_chart_family_complement_grid_mean_leaves_wide_products_to_the_original_pass(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets as charts

    denominator = 9 * ((1 << 4096) + 1)
    available = 1 - Fraction(1, denominator)
    native = Fraction(2 * denominator // 3 - 1, 2 * denominator)
    grid = 1 << 130
    assert native.denominator == 2 * denominator
    assert (2 * denominator - native.numerator * grid % (2 * denominator)).bit_length() > 256
    knots = [charts._ChartFamilyKnot(native, True)]
    expected = (available - native) * grid // 1
    raw = charts._chart_family_grid_total
    replays = []

    def record(knots, *args, **kwargs):
        replays.append(tuple(knots))
        return raw(iter(replays[-1]), *args, **kwargs)

    monkeypatch.setattr(charts, "_chart_family_grid_total", record)
    assert charts._chart_family_grid_mean_total(knots, 0, 1, available, grid) == expected
    assert replays == [tuple(knots)]


def test_chart_family_complement_grid_mean_does_not_borrow_on_a_strict_tie(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets as charts

    odd = (1 << 768) - 1
    available = 1 - Fraction(1, 2 * odd)
    native = Fraction(1, 2) - Fraction(1, 2 * odd)
    grid = 1 << 130
    assert available.denominator != native.denominator
    knots = [charts._ChartFamilyKnot(native, True)]

    def no_replay(*args, **kwargs):
        pytest.fail("The strict tie should be resolved by the complement pass")

    monkeypatch.setattr(charts, "_chart_family_grid_total", no_replay)
    assert charts._chart_family_grid_mean_total(knots, 0, 1, available, grid) == grid // 2


def test_chart_family_grid_mean_reuses_a_coprime_result_to_preserve_later_reduction(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets as charts

    odd = (1 << 100) + 1
    shift = 512
    available = 1 - Fraction(1, odd << shift)
    grid = 1 << 64
    masses = (
        Fraction(3, 4) - Fraction(1, (odd + 2) << shift),
        Fraction(1, 2) - Fraction(1, (odd + 2) << shift),
        Fraction(1, 3) - Fraction(1, (3 * odd) << shift),
    )
    total = sum((available - mass) * grid // 1 for mass in masses)
    monkeypatch.setattr(charts, "_CHART_FAMILY_GRID_COMPARISON_WORK", 100)
    monkeypatch.setattr(charts, "_CHART_FAMILY_GRID_REDUCTION_WORK", 350)
    calls = []
    grid_factor = charts._chart_family_grid_factor

    def record(left, right, work):
        calls.append((left, right))
        return grid_factor(left, right, work)

    monkeypatch.setattr(charts, "_chart_family_grid_factor", record)
    assert charts._chart_family_grid_total(
        (charts._ChartFamilyKnot(mass, True) for mass in masses), available, grid
    ) == total
    assert calls == [(odd, odd + 2), (odd, 3 * odd)]


def test_chart_family_bounds_the_opposite_mass_hint_on_unrelated_grids(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets as charts

    denominators_seen = set()

    class Capacity(Fraction):
        @property
        def denominator(self):
            denominators_seen.add(super().denominator)
            return super().denominator

    primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67)
    capacities = [Capacity(1, p ** (65_536 // p.bit_length())) for p in primes]
    monkeypatch.setattr(charts, "_CHART_FAMILY_PREFIX_BIT_BUDGET", 1 << 19)
    one, zero = Fraction(1), Fraction(0)
    first = [(one, Fraction(1, 2**512), one)]
    opposite = [(one, zero, capacity) for capacity in capacities]

    assert charts._chart_family_absolute_minimum(first, opposite, []) is None
    assert 0 < len(denominators_seen) < len(capacities)
    assert charts._chart_family_absolute_minimum(first, [(one, zero, Fraction(3, 4))], []) == Fraction(1, 4)


def test_chart_family_saturated_absolute_prefix_uses_the_proved_common_grid(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets as charts

    repeat = 100
    floor = Fraction(1, (1 << 131_072) - 1)
    step = Fraction(1, (1 << 8_192) + 1)
    last = Fraction(1, 2) - floor - repeat * step
    first_scale = 1 / floor
    rows = [(first_scale, 2 * first_scale), *[(Fraction(2), Fraction(4))] * repeat,
            (Fraction(1), Fraction(2)), (Fraction(2), Fraction(1))]
    lower = [floor, *[Fraction(0)] * (repeat + 2)]
    upper = [floor, *[step] * repeat, last, Fraction(1, 2)]
    moment = 1 + 2 * repeat * step + last

    def no_prefixes(*args):
        pytest.fail("The terminal mass and its common grid determine the saturated absolute curve")

    monkeypatch.setattr(charts, "_chart_family_absolute_bracket", no_prefixes)
    assert charts._two_chart_family_frontier(rows, lower, upper) == ((moment + 1, 2 * moment + Fraction(1, 2)),)


def test_chart_family_bounds_the_clipped_scan_even_with_a_narrow_terminal(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets as charts

    class Changes(list[tuple[Fraction, Fraction]]):
        observed = 0

        def __iter__(self):
            for change in super().__iter__():
                self.observed += 1
                yield change

    floor = Fraction(1, (1 << 131_072) - 1)
    step = Fraction(1, 4096)
    minimum = Fraction(1, 2)
    terminal = minimum + step
    changes = Changes([
        *[(Fraction(2), step)] * 1000,
        (Fraction(1), minimum - floor - 1000 * step),
        (Fraction(1), step),
    ])
    monkeypatch.setattr(charts, "_CHART_FAMILY_CLIPPED_SCAN_BIT_BUDGET", 1 << 21)
    with pytest.raises(charts._ChartFamilyClippedScanLimit):
        charts._chart_family_absolute_masses(
            changes, floor, 131_350, late_cancellation=False, require_cancellation=True,
            minimum_absolute=minimum, terminal=terminal,
        )
    assert 0 < changes.observed < 17


def test_chart_family_retries_exactly_when_the_clipped_scan_is_too_wide():
    from tools.risk_research import overlapping_chart_budgets as charts

    zero = Fraction(0)
    floor = Fraction(1, 2**131_072)
    start = Fraction(261, 2048)
    early = Fraction(1, 1024) + floor
    offsets = [Fraction(i, 16_384) for i in range(1, 131)]
    low_scale_tail, high_scale_tail = Fraction(1, 3**170), Fraction(1, 5**116)
    first = [
        (3 - sum(offsets, zero), floor, zero),
        *((3 + offset, zero, early) for offset in offsets),
        (Fraction(3), zero, start - 130 * early - floor),
        (Fraction(1), zero, low_scale_tail),
        (Fraction(2), zero, high_scale_tail),
    ]
    rows = [(scale, 4 * scale) for scale, _, _ in first] + [(Fraction(1, 16), Fraction(1, 8))]
    lower = [lo for _, lo, _ in first] + [zero]
    upper = [lo + capacity for _, lo, capacity in first] + [1 - start]
    start_moment = 3 * start + sum(offsets) / 1024
    expected = []
    for extra, gain in (
        (zero, zero),
        (high_scale_tail, 2 * high_scale_tail),
        (low_scale_tail + high_scale_tail, low_scale_tail + 2 * high_scale_tail),
    ):
        moment = start_moment + gain
        other = 1 - start - extra
        expected.append((moment + other / 16, 4 * moment + other / 8))
    assert charts._two_chart_family_frontier(rows, lower, upper) == tuple(expected)


def test_chart_family_reflects_raw_numerators_on_a_shared_odd_grid():
    from tools.risk_research import overlapping_chart_budgets as charts

    denominator = 3**41_350
    numerator = Random(42).getrandbits(65_534) | 1
    numerator += (1 - numerator) % 3
    pivot = Fraction(numerator, denominator)
    available = Fraction(denominator - 2, denominator)
    native = [Fraction(denominator - numerator + 3 * i + 2, denominator) for i in range(1, 81)]
    tie = available - native[40]
    assert tie.denominator < denominator

    class SharedAvailable(Fraction):
        def __sub__(self, value):
            assert value is zero or value is self
            return super().__sub__(value)

    zero = Fraction(0)
    guarded = SharedAvailable(available)
    reflected = [charts._ChartFamilyKnot(value, True) for value in reversed(native)]
    reflected[len(native) - 1 - 40] = charts._ChartFamilyKnot(tie, False)
    assert charts._chart_family_knots([tie, pivot], native, guarded, zero, guarded) == [
        charts._ChartFamilyKnot(zero, False), *reflected,
        charts._ChartFamilyKnot(pivot, False), charts._ChartFamilyKnot(guarded, False),
    ]


@pytest.mark.parametrize("available_grid_larger", [False, True])
def test_chart_family_reflects_unequal_dyadic_grids_without_normalization(available_grid_larger):
    from tools.risk_research import overlapping_chart_budgets as charts

    denominator = 1 << 65_536
    available_grid = 2 * denominator if available_grid_larger else denominator
    native_grid = denominator if available_grid_larger else 2 * denominator
    random = Random(123)
    available = Fraction(7 * available_grid // 8 + (random.getrandbits(65_532) | 1), available_grid)
    direct = Fraction(3 * native_grid // 4 + (random.getrandbits(65_532) | 1), native_grid)
    native = [Fraction(i, 512) - direct for i in range(480, 640)]
    zero = Fraction(0)

    class DyadicAvailable(Fraction):
        def __sub__(self, value):
            assert value is zero or value is self
            return super().__sub__(value)

    guarded = DyadicAvailable(available)
    assert charts._chart_family_knots([direct], native, guarded, zero, guarded) == [
        charts._ChartFamilyKnot(zero, False),
        *(charts._ChartFamilyKnot(value, True) for value in reversed(native)),
        charts._ChartFamilyKnot(direct, False),
        charts._ChartFamilyKnot(guarded, False),
    ]


def test_chart_family_reflects_wide_odd_cofactors_without_normalization():
    from tools.risk_research import overlapping_chart_budgets as charts

    denominator = 3**41_350
    numerator = 3 * denominator // 4 + (Random(123).getrandbits(65_532) | 1)
    numerator += (1 - numerator) % 3
    available = Fraction(9 * denominator // 2 + 7, 5 * denominator)
    direct = Fraction(numerator, denominator)
    native = [Fraction(i, 243) - direct for i in range(224, 304)]
    zero = Fraction(0)

    class OddAvailable(Fraction):
        def __sub__(self, value):
            assert value is zero or value is self
            return super().__sub__(value)

    guarded = OddAvailable(available)
    assert charts._chart_family_knots([direct], native, guarded, zero, guarded) == [
        charts._ChartFamilyKnot(zero, False),
        *(charts._ChartFamilyKnot(value, True) for value in reversed(native)),
        charts._ChartFamilyKnot(direct, False),
        charts._ChartFamilyKnot(guarded, False),
    ]


def test_chart_family_wide_odd_multiplier_uses_the_shared_native_grid(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets as charts

    bits = 65_536
    denominator = 1 << bits
    odd = Random(1).getrandbits(bits) | 1 | (denominator >> 1)
    epsilon = Fraction(1, denominator)
    available = 1 - Fraction(1, odd * denominator)
    direct = [Fraction(i, 1024) + epsilon for i in range(128, 192)]
    native = [Fraction(i, 1024) - epsilon for i in range(832, 896)]
    low, high = Fraction(0), available

    class SharedMass(Fraction):
        def __add__(self, value):
            pytest.fail("Compare the numerator sum with the shared-grid threshold")

    scale = charts._chart_family_scale_numerator

    def checked_scale(numerator, multiplier):
        assert multiplier != odd
        return scale(numerator, multiplier)

    monkeypatch.setattr(charts, "_chart_family_scale_numerator", checked_scale)
    expected = {value: charts._ChartFamilyKnot(value, False) for value in direct}
    expected.update({available - value: charts._ChartFamilyKnot(value, True) for value in native})
    assert charts._chart_family_knots(list(map(SharedMass, direct)), native, available, low, high) == [
        charts._ChartFamilyKnot(low, False),
        *(expected[value] for value in sorted(expected)),
        charts._ChartFamilyKnot(high, False),
    ]


def test_chart_family_guarded_reflection_avoids_an_unrelated_wide_grid(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets as charts

    bits = 131_072
    denominator = (1 << bits) - 1
    other = (1 << bits) | Random(42).getrandbits(bits) | 1
    pivot = denominator // 2
    interior = [Fraction(denominator - pivot - i, denominator) for i in range(100, 0, -1)]
    def scale(*args):
        pytest.fail("Unrelated wide grids should not build a scaled reflection")

    monkeypatch.setattr(charts, "_chart_family_scale_numerator", scale)
    available = Fraction(3, 4) + Fraction(1, other)
    direct = Fraction(pivot, denominator)
    low, high = Fraction(1, other), Fraction(3, 4)
    first = [Fraction(0), direct, high]
    second = [Fraction(0), *interior, high]
    assert charts._chart_family_knots(first, second, available, low, high) == [
        charts._ChartFamilyKnot(low, False),
        *(charts._ChartFamilyKnot(value, True) for value in reversed(interior)),
        charts._ChartFamilyKnot(direct, False),
        charts._ChartFamilyKnot(high, False),
    ]


def test_chart_family_feasible_hint_preserves_bounded_early_discovery():
    from tools.risk_research import overlapping_chart_budgets as charts

    class Changes(list[tuple[Fraction, Fraction]]):
        observed = 0

        def __iter__(self):
            for change in super().__iter__():
                self.observed += 1
                yield change

    floor = Fraction(1, 16 * ((1 << 131_071) - 1))
    changes = Changes([
        (Fraction(3), floor),
        (Fraction(2), Fraction(1, 16) - floor),
        *[(Fraction(1), Fraction(1, 4096))] * 1000,
    ])
    assert charts._chart_family_absolute_masses(
        changes, floor, 131_340, late_cancellation=False, require_cancellation=True, minimum_absolute=Fraction(3, 4)
    ) is None
    assert changes.observed == 10


def test_chart_family_late_probe_charges_skipped_wide_prefixes_once(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets as charts

    class Changes(list[tuple[Fraction, Fraction]]):
        observed = 0

        def __iter__(self):
            for change in super().__iter__():
                self.observed += 1
                yield change

    floor = Fraction(1, (1 << 131_072) - 1)
    changes = Changes([(Fraction(2), Fraction(1, 1024))] * 240)
    assert charts._chart_family_absolute_masses(
        changes, floor, 131_328, late_cancellation=True, minimum_absolute=Fraction(1, 2),
    ) is None
    assert changes.observed == 63

    floor = Fraction(1, 2**600 - 1)
    first = Fraction(1, 16)
    predecessor = floor + first
    late = Fraction(1, 2) - predecessor
    budget = floor.denominator.bit_length() + predecessor.denominator.bit_length() + 2
    monkeypatch.setattr(charts, "_CHART_FAMILY_CANCELLATION_BIT_BUDGET", budget)
    assert charts._chart_family_absolute_masses(
        [(Fraction(2), first), (Fraction(1), late)],
        floor, None, late_cancellation=True, minimum_absolute=Fraction(3, 8),
    ) == [predecessor, Fraction(1, 2)]


def test_chart_family_coprime_dyadic_and_odd_grids_add_no_width():
    from tools.risk_research import overlapping_chart_budgets as charts

    class NoSubtraction(Fraction):
        def __sub__(self, other):
            pytest.fail("coprime denominators need no difference arithmetic")

    pure = NoSubtraction(1, 2**65_536)
    odd = NoSubtraction(1, 2**65_536 - 1)
    for absolute, floor in ((pure, odd), (odd, pure)):
        assert charts._chart_family_added_mass_bits(
            absolute, floor, absolute.denominator.bit_length(), floor.denominator.bit_length()
        ) == 0


def test_chart_family_checks_denominators_of_skipped_absolute_prefixes():
    from tools.risk_research import overlapping_chart_budgets as charts

    floor = Fraction(1, 2**500 - 1)
    early = Fraction(1, 3**250)
    changes = [(Fraction(2), early), (Fraction(1), Fraction(1, 2) - floor - early)]
    assert (floor + early).denominator.bit_length() > 700
    terminal = Fraction(1, 2)
    assert charts._chart_family_absolute_masses(
        changes, floor, 700, late_cancellation=False,
        require_cancellation=True, minimum_absolute=terminal, terminal=terminal,
    ) is None


def test_chart_family_reflection_keeps_narrow_interpolation_coordinates_after_cancellation(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    count, unit = 128, 2**10_000
    floor = Fraction(1, unit)
    first_capacity = Fraction(1, 4) - floor
    other_step = Fraction(1, 2 * count)
    # Both starting moments are one. The reciprocal slope cancels the
    # wide first capacity in the long curve's accumulated moment.
    rows = [
        (Fraction(unit), Fraction(2 * unit)),
        (Fraction(1), Fraction(2)),
        (2 / first_capacity, 1 / first_capacity),
    ]
    scales = (Fraction(3) - Fraction(i, count) for i in range(count))
    rows.extend((2 * scale, scale) for scale in scales)
    lower = [floor, *[Fraction(0)] * (count + 2)]
    upper = [floor, Fraction(3, 4), first_capacity, *[other_step] * count]

    original = overlapping_chart_budgets._chart_family_moment
    coordinates: list[Fraction] = []

    def record_moment(curve, mass):
        if curve[2] == [Fraction(1)]:
            coordinates.append(mass)
        return original(curve, mass)

    monkeypatch.setattr(overlapping_chart_budgets, "_chart_family_moment", record_moment)
    expected = []
    for k in range(count, -1, -1):
        a = Fraction(7, 4) - k * other_step
        b = 1 + other_step * (3 * k - Fraction(k * (k - 1), 2 * count))
        expected.append((a + 2 * b, 2 * a + b))
    assert overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper) == tuple(expected)
    assert coordinates == [Fraction(1, 4) + i * other_step for i in range(count + 1)]


def test_chart_family_reflection_keeps_the_interpolation_brackets_of_a_useful_shift():
    from tools.risk_research import overlapping_chart_budgets

    floor = Fraction(1, 2**10_000)
    masses = [Fraction(i, 4) for i in range(5)]
    moments = [Fraction(0), Fraction(1), Fraction(7, 4), Fraction(9, 4), Fraction(5, 2)]
    slopes = [Fraction(i) for i in range(4, 0, -1)]
    curve = masses, moments, slopes
    other_masses = [Fraction(i, 100) for i in range(26)]
    other = other_masses, other_masses, [Fraction(1)] * 25
    available = Fraction(13, 16) - floor
    clipped, shifted = overlapping_chart_budgets._chart_family_reflection_shift(
        curve, other, [(Fraction(1), floor, Fraction(0))], available, True
    )
    assert shifted == Fraction(13, 16)
    assert clipped == ([mass + floor for mass in masses[2:]], moments[2:], slopes[2:])
    for knot in other_masses:
        assert overlapping_chart_budgets._chart_family_moment(clipped, shifted - knot) == (
            overlapping_chart_budgets._chart_family_moment(curve, available - knot)
        )


def test_chart_family_skips_a_reflection_shift_that_widens_the_source_grid():
    from tools.risk_research import overlapping_chart_budgets

    count = 128
    unit = 2**16_000
    zero = Fraction(0)
    floor = Fraction(1, unit)
    charts = [(Fraction(unit), floor, zero)] + [(Fraction(1), zero, Fraction(1, 3**190))] * count
    other_charts = [(Fraction(1), zero, Fraction(1, 2 * count))] * (3 * count)
    curve = overlapping_chart_budgets._chart_family_mass_curve(charts, True, True)
    other = overlapping_chart_budgets._chart_family_mass_curve(other_charts, True, True)
    assert curve is not None and other is not None
    assert sum((mass + floor).denominator.bit_length() for mass in curve[0]) == 2_102_539
    shifted, available = overlapping_chart_budgets._chart_family_reflection_shift(curve, other, charts, 1 - floor, True)
    assert shifted is curve
    assert available == 1 - floor


def test_chart_family_late_mass_cancellation_does_not_retain_a_wide_fixed_grid():
    from tools.risk_research import overlapping_chart_budgets

    unit = 2**16_000
    zero = Fraction(0)
    floor = Fraction(1, unit)
    capacity = Fraction(1, 3**120)
    charts = [(Fraction(unit), floor, zero), *[(Fraction(1), zero, capacity)] * 128]
    charts.append((Fraction(1, 2), zero, Fraction(1, 4) - floor))
    curve = overlapping_chart_budgets._chart_family_mass_curve(charts, True, True)
    assert curve is not None
    assert curve[0] == [*(i * capacity for i in range(129)), 128 * capacity + Fraction(1, 4) - floor]
    assert curve[1][-1] == 1 + 128 * capacity + (Fraction(1, 4) - floor) / 2


def test_chart_family_checks_actual_mass_cancellation_before_building_weighted_prefixes():
    from tools.risk_research import overlapping_chart_budgets

    class Scale(Fraction):
        def __mul__(self, other):
            raise AssertionError("A wide fixed mass persists through all capacity prefixes.")

    floor = Fraction(1, 2**10_000)
    zero = Fraction(0)
    charts = [(Scale(2), floor, zero)] + [(Scale(1), zero, Fraction(1, 1024))] * 64
    charts.append((Scale(Fraction(1, 2)), zero, floor))
    curve = overlapping_chart_budgets._chart_family_fixed_prefix_curve
    assert curve(charts, True, True, require_cancellation=True) is None


def test_chart_family_bounds_mass_growth_during_the_cancellation_probe():
    from tools.risk_research import overlapping_chart_budgets

    added = []

    class Mass(Fraction):
        def __add__(self, other):
            added.append(other)
            return Mass(super().__add__(other))

    floor = Mass(1, 2**300)
    early = Fraction(1, 3**190)
    changes = [(Fraction(1), cap) for cap in (early, Fraction(1, 5**130), Fraction(floor))]
    assert not overlapping_chart_budgets._chart_family_mass_prefix_cancels(floor, changes, 557)
    assert added == [early]


def test_chart_family_tries_a_single_cut_before_materializing_a_large_widened_grid(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    size = 128
    divisor = 3**20_000
    scales = [Fraction(2), *(Fraction(divisor + i, divisor) for i in range(1, size + 1))]
    rows = [(3 * scale, scale) for scale in scales] + [(Fraction(1), Fraction(4))]
    lower = [Fraction(0)] * len(rows)
    upper = [Fraction(1, 2**32_000), *[Fraction(1, 2 * size)] * size, Fraction(3, 4)]
    frontier = overlapping_chart_budgets._two_chart_family_frontier

    def guarded_only(*args, check_growth=True):
        assert check_growth
        return frontier(*args, check_growth=check_growth)

    monkeypatch.setattr(overlapping_chart_budgets, "_two_chart_family_frontier", guarded_only)
    with pytest.raises(overlapping_chart_budgets._ChartFamilyArithmeticLimit):
        frontier(rows, lower, upper)
    assert overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1, 1], lower, upper, Fraction(4), 1
    ) == (1, 2)


def test_chart_family_keeps_metering_after_the_first_grid_widening():
    from tools.risk_research import overlapping_chart_budgets

    size = 512
    scales = [Fraction(4), 3 + Fraction(1, 3**180), 2 + Fraction(1, 3**940)]
    scales.extend(1 + Fraction(i, 1024) for i in range(1, size - 2))
    capacities = [Fraction(1, 2**1500), *[Fraction(1, 1024)] * (size - 1)]
    changes = list(zip(scales, capacities, strict=True))
    budget = overlapping_chart_budgets._chart_family_capacity_budget(changes, 1)
    with pytest.raises(overlapping_chart_budgets._ChartFamilyArithmeticLimit, match="probe budget"):
        overlapping_chart_budgets._chart_family_curve_moments(changes, Fraction(0), budget)


def test_chart_family_meters_wide_prefixes_on_a_shared_zero_risk_grid():
    from tools.risk_research import overlapping_chart_budgets

    size = 128
    first = 2**6000
    second = first - 1
    scales = [Fraction(2), *(1 + Fraction(i, 2 * size) for i in range(size, 0, -1))]
    rows = [(3 * scale, scale) for scale in scales] + [(Fraction(1), Fraction(4)), (Fraction(0), Fraction(0))]
    lower = [Fraction(0)] * len(rows)
    upper = [Fraction(7, 8), *(Fraction(1, (first, second)[i % 2]) for i in range(size))]
    upper.extend([Fraction(3, 4), Fraction(1, first * second)])
    with pytest.raises(overlapping_chart_budgets._ChartFamilyArithmeticLimit, match="probe budget"):
        overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)
    assert overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1, 1], lower, upper, Fraction(5), 1
    ) == (2, 1)


def test_chart_family_moments_accumulate_compact_prefixes_from_the_fixed_baseline():
    from tools.risk_research import overlapping_chart_budgets

    class FixedBaseline(Fraction):
        def __add__(self, other):
            assert other == first_gain
            return super().__add__(other)

    tiny = Fraction(1, 2**10_000)
    first_gain = (2 + tiny) / 4
    baseline = FixedBaseline((2 - tiny) / 4)
    changes = [(2 + tiny, Fraction(1, 4))] + [(Fraction(1), Fraction(1, 1024))] * 40
    budget = overlapping_chart_budgets._chart_family_capacity_budget(changes, 1)
    moments = overlapping_chart_budgets._chart_family_curve_moments(changes, baseline, budget)
    assert moments == [baseline, *(1 + Fraction(i, 1024) for i in range(41))]


def test_chart_family_materializes_wide_masses_after_the_moment_probe():
    from tools.risk_research import overlapping_chart_budgets

    zero, first, step = Fraction(0), Fraction(1, 2**10_000), Fraction(1, 1024)
    charts = [(Fraction(2), zero, first)] + [(Fraction(1), zero, step)] * 127
    curve = overlapping_chart_budgets._chart_family_mass_curve(charts, True, True)
    assert curve is not None
    assert curve[0] == [zero, *(first + i * step for i in range(128))]
    assert curve[1] == [zero, *(2 * first + i * step for i in range(128))]


def test_chart_family_rejects_wide_optional_moments_incompatible_with_the_fixed_term():
    from tools.risk_research import overlapping_chart_budgets

    fixed = Fraction(1, 3**6300)
    changes = [(2 + Fraction(1, 2**10_000), Fraction(1, 2))] + [(Fraction(1), Fraction(1, 1024))] * 127
    budget = overlapping_chart_budgets._chart_family_capacity_budget(changes, 1)
    assert overlapping_chart_budgets._chart_family_curve_moments(changes, fixed, budget) is None


def test_chart_family_checks_fixed_moment_even_after_the_first_wide_prefix_fits():
    from tools.risk_research import overlapping_chart_budgets

    fixed = Fraction(1, 16 * 3**125 * 5**107)
    first = (2 + Fraction(1, 3**6300), Fraction(1, 2))
    later = (1 + Fraction(1, 1024), Fraction(1, 1024))
    changes = [first, *[later] * 127]
    budget = overlapping_chart_budgets._chart_family_capacity_budget(changes, 1)
    first_gain = first[0] * first[1]
    assert (fixed + first_gain).denominator.bit_length() <= first_gain.denominator.bit_length() + 256
    assert overlapping_chart_budgets._chart_family_curve_moments(changes, fixed, budget) is None


def test_chart_family_checks_wide_moments_after_restoring_original_units():
    from tools.risk_research import overlapping_chart_budgets

    first, second, size = 2**3000, 3**1900, 256
    rows = [(Fraction(3, first), Fraction(1, first))]
    rows.extend((Fraction(3 * i, second), Fraction(i, second)) for i in range(1, size + 1))
    rows.append((Fraction(1, first * second), Fraction(4)))
    lower = [Fraction(1, 16), *[Fraction(0)] * (size + 1)]
    upper = [lower[0], *[Fraction(1, 4 * size)] * size, Fraction(15, 16)]
    with pytest.raises(overlapping_chart_budgets._ChartFamilyArithmeticLimit, match="probe budget"):
        overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)
    assert overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1, 1], lower, upper, Fraction(3), 1
    ) == (1, 2)


def test_chart_family_checks_the_retained_moment_when_the_gain_grid_shares_factors():
    from tools.risk_research import overlapping_chart_budgets

    first, second, size = 2**300, 3**190, 512
    fixed_denominator = 2**3000 * second
    scales = [Fraction(2), *(1 + Fraction(i, 2 * size) for i in range(size, 0, -1)), Fraction(1, fixed_denominator)]
    rows = [tuple(coefficient * scale for coefficient in (3, 1, 3, 1)) for scale in scales]
    rows.extend([tuple(map(Fraction, (4, 1, 2, 1))), (Fraction(0),) * 4])
    lower = [*[Fraction(0)] * (size + 1), Fraction(1, 16), Fraction(0), Fraction(0)]
    upper = [Fraction(3, 4), *(Fraction(1, (first, second)[i % 2]) for i in range(size))]
    upper.extend([Fraction(1, 16), Fraction(3, 4), Fraction(1, first * second)])
    with pytest.raises(overlapping_chart_budgets._ChartFamilyArithmeticLimit, match="probe budget"):
        overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)
    assert overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1] * 4, lower, upper, Fraction(25, 2), 1
    ) == (2, 1, 1, 1)


def test_chart_family_checks_the_cost_of_expanding_wide_directions(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    width = 96
    first, second = 2**3000, 3**1900
    direction_a = tuple(map(Fraction, [12, 1, *[2] * (width - 2)]))
    direction_b = tuple(map(Fraction, [10, 3, *[1] * (width - 2)]))
    rows = [direction_a] * 33 + [direction_b, (Fraction(0),) * width]
    lower = [Fraction(0)] * len(rows)
    upper = [Fraction(7, 8), *(Fraction(1, (first, second)[i % 2]) for i in range(32))]
    upper.extend([Fraction(3, 4), Fraction(1, first * second)])
    moment = overlapping_chart_budgets._chart_family_moment
    evaluations = 0

    def count_moment(*args):
        nonlocal evaluations
        evaluations += 1
        return moment(*args)

    monkeypatch.setattr(overlapping_chart_budgets, "_chart_family_moment", count_moment)
    with pytest.raises(overlapping_chart_budgets._ChartFamilyArithmeticLimit, match="expanded chart frontier"):
        overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)
    assert evaluations < 2 * 34


def test_chart_family_charges_reduced_coefficients_after_direction_cancellation():
    from tools.risk_research import overlapping_chart_budgets

    tiny = Fraction(1, 2**100_000)
    first = (tiny, Fraction(3), Fraction(18), Fraction(4), Fraction(1))
    second = (tiny, Fraction(1), Fraction(4), Fraction(18), Fraction(3))
    scales = [Fraction(2), *(Fraction(128 - i, 64) for i in range(1, 34))]
    rows = [tuple(scale * value for value in first) for scale in scales]
    rows.append(tuple(2 * value for value in second))
    lower = [Fraction(0)] * len(rows)
    upper = [Fraction(7, 8), *[Fraction(1, 1024)] * 33, Fraction(3, 4)]
    frontier = overlapping_chart_budgets._two_chart_family_frontier(rows, lower, upper)
    assert frontier is not None and len(frontier) == 35
    assert overlapping_chart_budgets.minimum_chart_box_profile_counts(
        rows, [1] * 5, lower, upper, Fraction(7), 30
    ) == (1, 4, 9, 9, 4)


def test_chart_family_mass_curve_uses_the_original_units_when_possible(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args):
        raise AssertionError("The input units already fit the arithmetic budget.")

    monkeypatch.setattr(overlapping_chart_budgets, "_common_chart_family_scale", unexpected)
    scales = [Fraction(i) for i in range(1, 128)] + [Fraction(1, 2**100_000)]
    capacity = Fraction(1, 256)
    charts = [(scale, Fraction(0), capacity) for scale in scales]
    curve = overlapping_chart_budgets._chart_family_mass_curve(charts, True, True)
    assert curve is not None
    masses, moments, _ = curve
    assert masses[-1] == Fraction(1, 2)
    assert moments[-1] == capacity * sum(scales)


def test_chart_family_mass_curve_checks_capacities_before_rescaling_costs(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    def unexpected(*args):
        raise AssertionError("Rescaling costs cannot help the capacity grid.")

    monkeypatch.setattr(overlapping_chart_budgets, "_common_chart_family_scale", unexpected)
    zero = Fraction(0)
    charts = [(Fraction(4), zero, Fraction(1, 2**300)), (Fraction(1, 2**100_000), zero, zero)]
    charts.extend([(Fraction(2), zero, Fraction(1, 3**190))] * 32)
    assert overlapping_chart_budgets._chart_family_mass_curve(charts, True, True) is None


def test_chart_family_mass_curve_bounds_numerator_growth_on_a_primitive_grid(monkeypatch):
    from tools.risk_research import overlapping_chart_budgets

    original = overlapping_chart_budgets._chart_family_curve_moments
    calls = 0

    def one_pass(*args):
        nonlocal calls
        calls += 1
        assert calls == 1
        return original(*args)

    monkeypatch.setattr(overlapping_chart_budgets, "_chart_family_curve_moments", one_pass)
    first, second = 3**190, 5**130
    zero, capacity = Fraction(0), Fraction(1, 256)
    charts = [(Fraction(1), zero, capacity)] * 130 + [
        (Fraction(1, first), zero, capacity),
        (Fraction(1, second), zero, capacity),
        (Fraction(1, first * second * 2**4096), Fraction(1, 4096), zero),
    ]
    assert overlapping_chart_budgets._chart_family_optional_curve(charts, True, True, 1) is None
    assert calls == 1


def test_chart_family_curve_defers_the_fixed_baseline_when_optional_moments_fail():
    from tools.risk_research import overlapping_chart_budgets

    class FixedBaseline(Fraction):
        def __add__(self, other):
            raise AssertionError("The optional moments exceeded their arithmetic allowance.")

    capacity = Fraction(1, 4)
    changes = [(Fraction(1, 3**190), capacity), (Fraction(1, 5**130), capacity)]
    assert overlapping_chart_budgets._chart_family_curve_moments(changes, FixedBaseline(1), (560, (1, 0))) is None


def test_chart_family_moment_budget_measures_gains_after_capacity_cancellation():
    from tools.risk_research import overlapping_chart_budgets

    zero = Fraction(0)
    charts = [(Fraction(2**100_000), zero, Fraction(1, 2**100_000))]
    charts.extend(
        (Fraction(1, denominator), zero, Fraction(1, 1024))
        for denominator in (3**192, 5**132, 7**112)
        for _ in range(11)
    )
    assert overlapping_chart_budgets._chart_family_mass_curve(charts, True, True) is None


def test_chart_family_mass_curve_bounds_the_combined_fixed_and_optional_moments():
    from tools.risk_research import overlapping_chart_budgets

    zero, capacity = Fraction(0), Fraction(1, 5**130)
    floor, fixed_scale = Fraction(1, 32), Fraction(1, 3**190)
    charts = [(fixed_scale, floor, zero)] + [(Fraction(1), zero, capacity)] * 33
    curve = overlapping_chart_budgets._chart_family_mass_curve
    assert curve(charts, True, True) is None
    exact = curve(charts, False, False)
    assert exact is not None
    assert exact[1][-1] == fixed_scale * floor + 33 * capacity


def test_chart_family_mass_curve_accepts_a_two_factor_primitive_grid():
    from tools.risk_research import overlapping_chart_budgets

    first = 2**300
    second = first - 1
    unit = Fraction(1, first * second)
    scales = [i * first for i in range(1, 20)] + [i * second for i in range(1, 20)]
    charts = [(Fraction(scale), Fraction(0), Fraction(1, 128)) for scale in scales]
    curve = overlapping_chart_budgets._chart_family_mass_curve
    raw = curve(charts, True, True)
    assert raw is not None
    scaled = [(scale * unit, floor, capacity) for scale, floor, capacity in charts]
    assert curve(scaled, True, True) == (raw[0], [unit * value for value in raw[1]], [unit * scale for scale in raw[2]])
