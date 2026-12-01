"""Check capped shared-face budgets by independent count enumeration."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from random import Random

import pytest

from tools.risk_research.robust_capped_shared import (
    minimum_capped_shared_face_robust_counts,
)


def test_capped_shared_count_jumps_match_small_exhaustive_designs():
    rng = Random(4812)
    for _ in range(180):
        size = 5
        floors = tuple(rng.randint(1, 3) for _ in range(size))
        costs = tuple(Fraction(rng.randint(1, 8), 8) for _ in range(6))
        profiles = (
            (costs[0], costs[1], costs[2], Fraction(0), Fraction(0)),
            (costs[3], Fraction(0), Fraction(0), costs[4], costs[5]),
        )
        targets = tuple(Fraction(rng.randint(2, 9), 8) for _ in profiles)
        allowance = rng.randint(0, 6)

        def feasible(counts):
            return all(
                sum(cost / n for cost, n in zip(profile, counts, strict=True)) <= target
                for profile, target in zip(profiles, targets, strict=True)
            )

        best = None
        for added in range(allowance + 1):
            for indices in combinations_with_replacement(range(size), added):
                extra = Counter(indices)
                counts = tuple(floor + extra[i] for i, floor in enumerate(floors))
                if feasible(counts):
                    best = sum(counts)
                    break
            if best is not None:
                break
        result = minimum_capped_shared_face_robust_counts(
            profiles, floors, targets, 0, sum(floors) + allowance
        )
        if best is None:
            assert result is None
        else:
            assert result is not None and sum(result) == best and feasible(result)


def test_capped_shared_private_target_near_zero_can_jump_before_inversion():
    shared = Fraction(7, 8)
    small = Fraction(1, 16)
    zero = Fraction(0)
    profiles = ((shared, small, small, zero, zero), (shared, zero, zero, small, small))
    tau = shared + Fraction(1, 2**8192)
    assert minimum_capped_shared_face_robust_counts(
        profiles, (1,) * 5, (tau, tau), 0, 6
    ) == (2, 1, 1, 1, 1)
    assert (
        minimum_capped_shared_face_robust_counts(profiles, (1,) * 5, (tau, tau), 0, 5)
        is None
    )


def test_capped_shared_joint_lower_bound_skips_all_private_plateaus(monkeypatch):
    from tools.risk_research import robust_capped_shared

    scale = 10**65
    zero, half = Fraction(0), Fraction(1, 2)
    profiles = ((Fraction(1), half, zero), (Fraction(1), zero, half))
    target = Fraction(1, scale)

    def unexpected_plateau(*args, **kwargs):
        raise AssertionError(
            "The joint continuous bound already exceeds the total cap."
        )

    with monkeypatch.context() as patch:
        patch.setattr(
            robust_capped_shared, "_capped_shared_plateau", unexpected_plateau
        )
        assert (
            minimum_capped_shared_face_robust_counts(
                profiles, (1, 1, 1), (target, target), 0, 4 * scale - 1
            )
            is None
        )
    assert minimum_capped_shared_face_robust_counts(
        profiles, (1, 1, 1), (target, target), 0, 5 * scale
    ) == (2 * scale, scale, scale)


def test_capped_shared_scan_stops_at_the_right_edge_of_its_relaxed_window(monkeypatch):
    from tools.risk_research import robust_capped_shared

    scale = 10**35 + 1
    zero = Fraction(0)
    profiles = (
        (Fraction(1), Fraction(1, 4), zero),
        (Fraction(1), zero, Fraction(3, 4)),
    )
    target = Fraction(1, scale)
    original = robust_capped_shared._capped_shared_plateau
    examined = []

    def record(base, blocks, shared, count, maximum_total):
        examined.append(count)
        return original(base, blocks, shared, count, maximum_total)

    monkeypatch.setattr(robust_capped_shared, "_capped_shared_plateau", record)
    assert (
        minimum_capped_shared_face_robust_counts(
            profiles, (1, 1, 1), (target, target), 0, 4 * scale
        )
        is None
    )
    assert examined == []
    result = minimum_capped_shared_face_robust_counts(
        profiles, (1, 1, 1), (target, target), 0, 5 * scale
    )
    assert result is not None and sum(result) == 4 * scale + 1
    assert examined == [2 * scale]


def test_many_shared_blocks_keep_a_cheap_joint_cap_certificate(monkeypatch):
    from tools.risk_research import robust_capped_shared

    size, scale = 32, 10**50
    profiles = tuple(
        (
            Fraction(1),
            *(Fraction(1, size) if i == j else Fraction(0) for j in range(size)),
        )
        for i in range(size)
    )

    def unexpected_plateau(*args, **kwargs):
        raise AssertionError("The aggregated bound already exceeds the row cap.")

    monkeypatch.setattr(
        robust_capped_shared, "_capped_shared_plateau", unexpected_plateau
    )
    assert (
        minimum_capped_shared_face_robust_counts(
            profiles, (1,) * (size + 1), (Fraction(1, scale),) * size, 0, 4 * scale - 1
        )
        is None
    )


def test_many_shared_blocks_retain_the_floor_aware_certificate(monkeypatch):
    from tools.risk_research import robust_capped_shared

    size, scale = 32, 10**50
    profiles = tuple(
        (
            Fraction(1),
            *(
                Fraction(1, 2 * size) if i == j else Fraction(0)
                for j in range(size)
                for _ in range(2)
            ),
        )
        for i in range(size)
    )

    def unexpected_plateau(*args, **kwargs):
        raise AssertionError("The floor-aware bound already exceeds the row cap.")

    monkeypatch.setattr(
        robust_capped_shared, "_capped_shared_plateau", unexpected_plateau
    )
    assert (
        minimum_capped_shared_face_robust_counts(
            profiles, (1,) * (2 * size + 1), (Fraction(1, scale),) * size, 0, 5 * scale
        )
        is None
    )


@pytest.mark.parametrize("split_private_block", (False, True))
def test_private_budget_rounding_rejects_a_wide_shared_window(
    monkeypatch, split_private_block
):
    from tools.risk_research import robust_capped_shared

    s = 10**35
    t = s - Fraction(1, 32)
    plus = Fraction(1, 2) + 1 / (8 * t)
    minus = Fraction(1, 2) - 1 / (8 * t)
    zero = Fraction(0)
    profiles: tuple[tuple[Fraction, ...], ...]
    if split_private_block:
        profiles = (
            (Fraction(1), plus, zero, zero),
            (Fraction(1), zero, minus / 4, minus / 4),
        )
    else:
        profiles = ((Fraction(1), plus, zero), (Fraction(1), zero, minus))
    floors = (1,) * len(profiles[0])

    def unexpected_plateau(*args, **kwargs):
        raise AssertionError("The private row lattice rules out the full window.")

    monkeypatch.setattr(
        robust_capped_shared, "_capped_shared_plateau", unexpected_plateau
    )
    assert (
        minimum_capped_shared_face_robust_counts(
            profiles, floors, (1 / t, 1 / t), 0, 4 * s
        )
        is None
    )


def test_singleton_private_rounding_is_recomputed_after_an_incumbent(monkeypatch):
    from tools.risk_research import robust_capped_shared

    s = 10**35
    t = s - Fraction(1, 32)
    plus, minus = (Fraction(1, 2) + k / (8 * t) for k in (1, -1))
    zero = Fraction(0)
    profiles = ((Fraction(1), plus, zero), (Fraction(1), zero, minus))
    original = robust_capped_shared._capped_shared_plateau
    examined = []

    def record(base, blocks, shared, count, maximum_total):
        examined.append(count)
        return original(base, blocks, shared, count, maximum_total)

    monkeypatch.setattr(robust_capped_shared, "_capped_shared_plateau", record)
    counts = minimum_capped_shared_face_robust_counts(
        profiles, (1, 1, 1), (1 / t, 1 / t), 0, 5 * s
    )
    assert counts == (2 * s, s + 1, s)
    assert examined == [2 * s]


def test_three_singleton_blocks_can_rule_out_all_shared_count_residues(monkeypatch):
    from tools.risk_research import robust_capped_shared

    size, scale = 3, 10**35
    t = scale - Fraction(1, 32)
    costs = tuple(Fraction(1, 3) + j / (8 * t) for j in (1, -1, 0))
    profiles = tuple(
        (Fraction(1), *(costs[j] if i == j else Fraction(0) for i in range(size)))
        for j in range(size)
    )

    def unexpected_plateau(*args, **kwargs):
        raise AssertionError("The full residue lattice already rules out the cap.")

    monkeypatch.setattr(
        robust_capped_shared, "_capped_shared_plateau", unexpected_plateau
    )
    assert (
        minimum_capped_shared_face_robust_counts(
            profiles, (1,) * (size + 1), (1 / t,) * size, 0, 4 * scale
        )
        is None
    )


def test_one_binding_profile_uses_the_direct_capped_budget_inverse(monkeypatch):
    from tools.risk_research import robust_capped_shared

    s = 10**35
    cap = 2 * s + 2
    profile = (Fraction(s**2), Fraction(s**2), Fraction(9, 4))
    target = (2 * s + Fraction(3, 2)) ** 2 / (cap - Fraction(1, 32))

    def unexpected_plateau(*args, **kwargs):
        raise AssertionError("A single binding profile has no shared coupling.")

    monkeypatch.setattr(
        robust_capped_shared, "_capped_shared_plateau", unexpected_plateau
    )
    assert (
        minimum_capped_shared_face_robust_counts(
            (profile,), (1, 1, 1), (target,), 0, cap
        )
        is None
    )
    counts = minimum_capped_shared_face_robust_counts(
        (profile,), (1, 1, 1), (target,), 0, cap + 1
    )
    assert counts is not None and sum(counts) == cap + 1


def test_weighted_residues_certify_unequal_private_budgets(monkeypatch):
    from tools.risk_research import robust_capped_shared

    s = 10**35
    target = 1 / (s - Fraction(1, 64))
    first_share = Fraction(1, 4) + Fraction(1, 16 * s)
    zero = Fraction(0)
    profiles = ((Fraction(1), first_share, zero), (Fraction(1), zero, 1 - first_share))

    def unexpected_plateau(*args, **kwargs):
        raise AssertionError("The quarter and three-quarter shares certify this cap.")

    monkeypatch.setattr(
        robust_capped_shared, "_capped_shared_plateau", unexpected_plateau
    )
    assert (
        minimum_capped_shared_face_robust_counts(
            profiles, (1, 1, 1), (target, target), 0, 4 * s
        )
        is None
    )
