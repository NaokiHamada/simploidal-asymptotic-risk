"""Independent enumeration checks for box-constrained robust budgets."""

from fractions import Fraction
from itertools import product
from random import Random

from tools.risk_research.robust_box_weights import minimum_box_weight_counts


def test_box_weight_counts_matches_exhaustive_grid() -> None:
    rng = Random(2140)
    denominator = 4
    for _ in range(200):
        size = rng.randrange(1, 5)
        cuts = [
            0,
            *sorted(rng.choices(range(denominator + 1), k=size - 1)),
            denominator,
        ]
        nominal = [end - start for start, end in zip(cuts[:-1], cuts[1:], strict=True)]
        lower_grid = [rng.randrange(mass + 1) for mass in nominal]
        upper_grid = [rng.randrange(mass, denominator + 1) for mass in nominal]
        # Every vertex has at most one coordinate off its interval bounds.
        # That coordinate is also on this grid, because the other coordinates
        # and the total mass are multiples of 1 / denominator.
        weights = [
            tuple(Fraction(mass, denominator) for mass in masses)
            for masses in product(
                *(
                    range(lo, hi + 1)
                    for lo, hi in zip(lower_grid, upper_grid, strict=True)
                )
            )
            if sum(masses) == denominator
        ]
        lower = [Fraction(mass, denominator) for mass in lower_grid]
        upper = [Fraction(mass, denominator) for mass in upper_grid]
        coefficients = [
            Fraction(rng.randrange(7), rng.randrange(1, 5)) for _ in range(size)
        ]
        floors = [rng.randrange(1, 4) for _ in range(size)]
        allowance = rng.randrange(5)
        target = Fraction(rng.randrange(9), 8)

        def risk(counts: tuple[int, ...]) -> Fraction:
            return max(
                sum(
                    (
                        weight * coefficient / count
                        for weight, coefficient, count in zip(
                            row, coefficients, counts, strict=True
                        )
                    ),
                    Fraction(),
                )
                for row in weights
            )

        feasible = [
            counts
            for counts in product(
                *(range(floor, floor + allowance + 1) for floor in floors)
            )
            if sum(counts) <= sum(floors) + allowance and risk(counts) <= target
        ]
        result = minimum_box_weight_counts(
            coefficients, floors, lower, upper, target, allowance
        )
        if feasible:
            assert result is not None and risk(result) <= target
            assert sum(result) == min(map(sum, feasible))
        else:
            assert result is None


def test_box_weight_floors_return_before_enumerating_thresholds():
    assert minimum_box_weight_counts([1], [10], [0], [1], Fraction(1, 10), 10**80) == (
        10,
    )
    assert minimum_box_weight_counts([1], [10], [0], [1], Fraction(1, 10), 0) == (10,)
    assert minimum_box_weight_counts([1], [1], [0], [1], 0, 10**80) is None
    assert minimum_box_weight_counts([0], [1], [0], [1], 0, 10**80) == (1,)


def test_point_mass_intervals_ignore_large_costs_on_zero_weight_cells():
    assert minimum_box_weight_counts(
        [2, 10**12], [1, 1], [0, 0], [1, 0], 1, 10**12
    ) == (2, 1)
    assert minimum_box_weight_counts(
        [3, 10**12, 5], [1, 1, 2], [0, 0, 0], [1, 0, 1], 1, 5
    ) == (3, 1, 5)
    assert (
        minimum_box_weight_counts([3, 10**12, 5], [1, 1, 2], [0, 0, 0], [1, 0, 1], 1, 4)
        is None
    )


def test_box_weight_budget_finds_shallow_optimum_with_a_generous_allowance():
    scale = 10**12
    caps = (Fraction(1), Fraction(1, 4 * scale), Fraction(1, 4 * scale))
    assert minimum_box_weight_counts(
        [2, scale, scale], [1, 1, 1], [0, 0, 0], caps, Fraction(5, 4), scale
    ) == (3, 1, 1)


def test_fixed_box_weights_invert_the_single_effective_risk_profile():
    scale = 10**100
    assert minimum_box_weight_counts(
        [scale, 2 * scale], [1, 1], [1, 0], [1, 1], 1, scale - 1
    ) == (scale, 1)
    assert (
        minimum_box_weight_counts(
            [scale, 2 * scale], [1, 1], [1, 0], [1, 1], 1, scale - 2
        )
        is None
    )
    assert minimum_box_weight_counts(
        [1, 3], [1, 1], [0, 0], [Fraction(1, 4), Fraction(3, 4)], 1, 2
    ) == (1, 3)


def test_identical_box_intervals_use_the_closed_form_for_large_budgets():
    base = 10**80
    size = 4
    costs, floors = [3] * size, [2] * size
    lower, upper = [Fraction(1, 5)] * size, [Fraction(1, 2)] * size
    threshold = 3 * (Fraction(1, base + 1) + Fraction(3, 5 * base * (base + 1)))
    allowance = size * (base - 2) + 2
    counts = minimum_box_weight_counts(
        costs, floors, lower, upper, threshold, allowance
    )
    assert counts == (base + 1, base + 1, base, base)
    assert (
        minimum_box_weight_counts(costs, floors, lower, upper, threshold, allowance - 1)
        is None
    )


def test_box_budget_projects_away_faces_with_zero_risk_or_zero_weight():
    scale = 10**100
    costs, floors = [2 * scale, 0, scale**2], [1, 1, 8]
    lower, upper = [0, 0, 0], [Fraction(1, 2), Fraction(1), Fraction(0)]
    assert minimum_box_weight_counts(costs, floors, lower, upper, 1, scale - 1) == (
        scale,
        1,
        8,
    )
    assert minimum_box_weight_counts(costs, floors, lower, upper, 1, scale - 2) is None
    assert minimum_box_weight_counts(
        [1, 0, 1], [1, 1, 1], [0, 1, 0], [1, 1, 1], 0, 0
    ) == (1, 1, 1)


def test_sum_to_one_tightens_an_implicitly_fixed_interval():
    scale = 10**80
    original = minimum_box_weight_counts(
        [2 * scale, 2 * scale],
        [1, 1],
        [0, Fraction(1, 2)],
        [1, Fraction(1, 2)],
        1,
        4 * scale - 2,
    )
    assert original == (2 * scale, 2 * scale)


def test_two_point_box_uses_the_extreme_probability_constraints():
    scale = 10**40
    bounds = (Fraction(1, 2), Fraction(3, 4))
    assert minimum_box_weight_counts(
        [1, 1], [1, 1], [0, 0], bounds, Fraction(1, scale), 2 * scale - 2
    ) == (scale, scale)
    assert (
        minimum_box_weight_counts(
            [1, 1], [1, 1], [0, 0], bounds, Fraction(1, scale), 2 * scale - 3
        )
        is None
    )


def test_box_sum_of_mandatory_counts_can_exceed_the_allowance():
    scale = 10**60
    caps = (Fraction(1), Fraction(1), Fraction(1, 2))
    assert (
        minimum_box_weight_counts(
            [1, 1, 1], [1, 1, 1], [0, 0, 0], caps, Fraction(1, scale), 2 * scale - 3
        )
        is None
    )


def test_uniform_admissible_weights_certify_equal_counts_without_enumeration():
    scale = 10**80
    bounds = (Fraction(1, 2), Fraction(1, 2), Fraction(3, 4))
    target = Fraction(1, scale)
    assert (
        minimum_box_weight_counts(
            [1, 1, 1], [1, 1, 1], [0, 0, 0], bounds, target, 3 * (scale - 1)
        )
        == (scale,) * 3
    )
    assert (
        minimum_box_weight_counts(
            [1, 1, 1], [1, 1, 1], [0, 0, 0], bounds, target, 3 * (scale - 1) - 1
        )
        is None
    )


def test_heterogeneous_boxes_can_use_a_floor_respecting_balanced_certificate():
    scale = 10**12
    bounds = (Fraction(1, 3), Fraction(1, 3), Fraction(3, 4))
    target = (2 * Fraction(1, scale) + Fraction(1, scale + 1)) / 3
    result = minimum_box_weight_counts(
        [1, 1, 1], [1, 1, 1], [0, 0, 0], bounds, target, 3 * scale - 2
    )
    assert result == (scale, scale, scale + 1)

    caps = (Fraction(1, 3), Fraction(5, 12), Fraction(5, 12))
    assert minimum_box_weight_counts(
        [1, 1, 1], [2, 1, 1], [0, 0, 0], caps, Fraction(11, 12), 1
    ) == (2, 1, 1)


def test_mandatory_point_floor_combines_with_a_uniform_complement_bound():
    scale = 10**30
    caps = (Fraction(1, 2), Fraction(3, 4), Fraction(1))
    target = Fraction(1, scale) - Fraction(1, 4 * scale * (scale + 1))
    assert minimum_box_weight_counts(
        [1, 1, 1], [1, 1, 1], [0, 0, 0], caps, target, 3 * scale - 1
    ) == (scale, scale + 1, scale + 1)
    assert (
        minimum_box_weight_counts(
            [1, 1, 1], [1, 1, 1], [0, 0, 0], caps, target, 3 * scale - 2
        )
        is None
    )


def test_box_uniform_lower_bound_inverts_the_integer_risk():
    size = 3
    scale = 10**50
    caps = (Fraction(3, 8), Fraction(3, 8), Fraction(1, 2))
    target = Fraction(size, size * scale + 1)
    assert minimum_box_weight_counts(
        [1] * size, [1] * size, [0] * size, caps, target, size * scale - 1
    ) == (scale, scale + 1, scale + 1)
    assert (
        minimum_box_weight_counts(
            [1] * size, [1] * size, [0] * size, caps, target, size * scale - 2
        )
        is None
    )


def test_box_rejects_a_uniform_tie_when_every_balanced_assignment_fails():
    scale = 10**50
    caps = (Fraction(1, 2), Fraction(1, 2), Fraction(3, 4))
    target = (2 * Fraction(1, scale) + Fraction(1, scale + 1)) / 3
    counts = minimum_box_weight_counts(
        [1, 1, 1], [1, 1, 1], [0, 0, 0], caps, target, 3 * scale - 1
    )
    assert counts is not None and sorted(counts) == [scale, scale + 1, scale + 1]
    assert (
        minimum_box_weight_counts(
            [1, 1, 1], [1, 1, 1], [0, 0, 0], caps, target, 3 * scale - 2
        )
        is None
    )


def test_box_certifies_a_floor_constrained_uniform_witness():
    scale = 10**40
    bound = (Fraction(1, 2),) * 3
    result = minimum_box_weight_counts(
        [1, 1, 1],
        [2 * scale, 1, 1],
        [0, 0, 0],
        bound,
        Fraction(1, scale),
        2 * scale - 2,
    )
    assert result == (2 * scale, scale, scale)


def test_box_combines_all_pair_bounds_when_the_uniform_total_is_too_small():
    scale = 10**40
    caps = (Fraction(1, 2), Fraction(1, 2), Fraction(3, 4))
    target = Fraction(1, scale) - Fraction(1, 4 * scale * (scale + 1))
    plan = minimum_box_weight_counts(
        [1] * 3, [1] * 3, [0] * 3, caps, target, 3 * scale - 1
    )
    assert plan is not None and sorted(plan) == [scale, scale + 1, scale + 1]
    assert (
        minimum_box_weight_counts(
            [1] * 3, [1] * 3, [0] * 3, caps, target, 3 * scale - 2
        )
        is None
    )


def test_identical_intervals_keep_the_closed_form_when_floors_differ():
    scale = 10**60
    caps = (Fraction(2, 5),) * 3
    goal = Fraction(1, scale + 1) + Fraction(3, 4 * scale * (scale + 1))
    plan = minimum_box_weight_counts(
        [1] * 3, [scale, 1, 1], [0] * 3, caps, goal, 2 * scale
    )
    assert plan is not None and plan[0] >= scale
    assert sorted(plan) == [scale, scale + 1, scale + 1]
    assert minimum_box_weight_counts(
        [1] * 3,
        [2 * scale, 1, 1],
        [0] * 3,
        (Fraction(1, 2),) * 3,
        Fraction(1, scale),
        2 * scale - 2,
    ) == (2 * scale, scale, scale)


def test_proportional_weights_certify_unequal_point_costs_without_enumeration(
    monkeypatch,
):
    from tools.risk_research import robust_box_weights

    scale = 10**40

    def unexpected_thresholds(*args, **kwargs):
        raise AssertionError("The proportional profile gives the exact total.")

    monkeypatch.setattr(
        robust_box_weights, "_minimum_threshold_budget", unexpected_thresholds
    )
    args = (
        [1, 2, 3],
        [1, 1, 1],
        [0, 0, 0],
        (Fraction(1, 2), Fraction(1, 2), Fraction(3, 4)),
        Fraction(1, scale),
    )
    assert minimum_box_weight_counts(*args, 6 * scale - 4) is None
    assert minimum_box_weight_counts(*args, 6 * scale - 3) == (
        scale,
        2 * scale,
        3 * scale,
    )


def test_box_optimizes_tied_floor_water_level_rows(monkeypatch):
    from tools.risk_research import robust_box_weights

    n = 10**40
    target = (Fraction(1, 2 * n) + Fraction(1, n) + Fraction(1, n + 1)) / 3

    def unexpected_thresholds(*args, **kwargs):
        raise AssertionError("The floor-constrained uniform optimum is attained.")

    monkeypatch.setattr(
        robust_box_weights, "_minimum_threshold_budget", unexpected_thresholds
    )
    assert minimum_box_weight_counts(
        [1, 1, 1],
        [2 * n, 1, 1],
        [Fraction(1, 3), Fraction(1, 6), Fraction(1, 3)],
        [Fraction(1, 3), Fraction(1, 3), Fraction(1, 2)],
        target,
        4 * n,
    ) == (2 * n, n, n + 1)


def test_contained_symmetric_box_certifies_a_heterogeneous_cap(monkeypatch):
    from tools.risk_research import robust_box_weights

    n = 10**40
    target = Fraction(1, n + 1) + Fraction(3, 4 * n * (n + 1))
    caps = [Fraction(2, 5), Fraction(2, 5), Fraction(1, 2)]

    def unexpected_thresholds(*args, **kwargs):
        raise AssertionError("The symmetric sub-box gives the exact total.")

    monkeypatch.setattr(
        robust_box_weights, "_minimum_threshold_budget", unexpected_thresholds
    )
    assert (
        minimum_box_weight_counts([1] * 3, [1] * 3, [0] * 3, caps, target, 3 * n - 2)
        is None
    )
    result = minimum_box_weight_counts(
        [1] * 3, [1] * 3, [0] * 3, caps, target, 3 * n - 1
    )
    assert result is not None and sorted(result) == [n, n + 1, n + 1]
