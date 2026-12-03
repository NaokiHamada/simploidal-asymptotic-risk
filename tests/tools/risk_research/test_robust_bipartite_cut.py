"""Compare bipartite target cuts against direct bounded allocation enumeration."""

from fractions import Fraction
from itertools import product
from math import ceil
from random import Random

from tools.risk_research.robust_bipartite_cut import (
    minimum_bipartite_edge_target_counts,
    minimum_weighted_bipartite_target_counts,
)


def test_bipartite_cut_matches_exact_enumeration():
    rng = Random(1534)
    for _ in range(100):
        size = rng.randrange(2, 6)
        split = rng.randrange(1, size)
        edges = tuple((u, v) for u in range(split) for v in range(split, size) if rng.randrange(3) == 0)
        target = Fraction(rng.randrange(3, 8), 8)
        active = {vertex for edge in edges for vertex in edge}
        upper = size + len(active) * (ceil(1 / target) - 1)

        def feasible(counts, edges=edges, target=target):
            return all(Fraction(1, 2 * counts[u]) + Fraction(1, 2 * counts[v]) <= target for u, v in edges)

        choices = [range(1, upper - size + 2) if v in active else (1,) for v in range(size)]
        expected = min(sum(counts) for counts in product(*choices) if sum(counts) <= upper and feasible(counts))
        result = minimum_bipartite_edge_target_counts(size, edges, target)
        assert sum(result) == expected
        assert feasible(result)


def test_star_optimum_can_use_more_than_the_uniform_count_on_its_center():
    edges = tuple((0, leaf) for leaf in range(1, 8))
    assert minimum_bipartite_edge_target_counts(9, edges, Fraction(3, 5)) == (5,) + (1,) * 8
    assert minimum_bipartite_edge_target_counts(4, (), Fraction(1, 2)) == (1, 1, 1, 1)


def test_bipartite_soft_cover_has_sharp_global_hardening_thresholds():
    from tools.risk_research.robust_bipartite_cut import _Cut

    def optima(size, hard, soft, penalty):
        scale = penalty.denominator
        far = 2 * size * scale + 1
        left = range(2, size + 2)
        right = range(size + 2, 2 * size + 2)
        arcs = [(0, u, scale) for u in left] + [(v, 1, scale) for v in right]
        arcs.extend((left[u], right[v], far) for u, v in hard)
        arcs.extend((left[u], right[v], penalty.numerator) for u, v in soft)
        graph = _Cut(2 * size + 2)
        for arc in arcs:
            graph.add(*arc)
        source = graph.source_side()
        cut_value = Fraction(sum(c for u, v, c in arcs if u in source and v not in source), scale)
        brute = min(
            sum(bits) + penalty * sum(not (bits[u] or bits[size + v]) for u, v in soft)
            for bits in product((0, 1), repeat=2 * size)
            if all(bits[u] or bits[size + v] for u, v in hard)
        )
        assert cut_value == brute
        return cut_value

    square = tuple(product(range(2), repeat=2))
    assert optima(2, (), square, Fraction(1, 3)) == Fraction(4, 3)
    assert optima(2, (), square, Fraction(1, 2)) == optima(2, square, (), Fraction(0)) == 2

    hard_rows = tuple((0, v) for v in range(3))
    soft_rows = tuple((u, v) for u in (1, 2) for v in range(3))
    assert optima(3, hard_rows, soft_rows, Fraction(1, 4)) == Fraction(5, 2)
    assert optima(3, hard_rows, soft_rows, Fraction(1, 3)) == optima(
        3, hard_rows + soft_rows, (), Fraction(0)
    ) == 3


def test_weighted_cut_handles_unequal_profiles_parallel_support_and_floors():
    profiles = [{0: Fraction(3, 4), leaf: Fraction(1, 4)} for leaf in range(1, 8)]
    profiles.extend(({1: Fraction(1)}, {0: Fraction(2, 3), 2: Fraction(1, 3)}))
    result = minimum_weighted_bipartite_target_counts(profiles, [1] * 9, Fraction(1, 2))
    assert sum(result) == 13
    assert all(sum(coefficient / result[v] for v, coefficient in profile.items()) <= Fraction(1, 2) for profile in profiles)
    assert minimum_weighted_bipartite_target_counts([{}], [1, 2, 3], Fraction(1, 2)) == (1, 2, 3)


def test_split_cut_keeps_terminal_implications_and_the_canonical_tie():
    from tools.risk_research.robust_bipartite_cut import _Cut

    arcs = (
        (0, 2, 30), (0, 2, 10), (2, 3, 40), (2, 1, 5), (3, 1, 7),
        (0, 4, 2), (4, 1, 40), (0, 5, 3), (5, 1, 3),
        (0, 1, 40), (1, 0, 3),
    )
    original, split = _Cut(7), _Cut(7)
    for arc in arcs:
        original.add(*arc)
        split.add(*arc)
    assert split.component_source_side() == original.source_side() == {0, 2, 3}


def test_split_cut_keeps_the_source_when_all_thresholds_are_fixed():
    from tools.risk_research.robust_bipartite_cut import _Cut

    assert minimum_bipartite_edge_target_counts(2, [(0, 1)], Fraction(1)) == (1, 1)
    terminals = _Cut(2)
    assert terminals.component_source_side() == {0}
    terminals.add(0, 1, 40)
    assert terminals.component_source_side() == {0}


def test_disconnected_weighted_cuts_preserve_the_exact_global_witness(monkeypatch):
    from tools.risk_research.robust_bipartite_cut import _Cut

    rng = Random(2883)
    groups = ((0, 3, 6, 9), (1, 4, 7, 10), (2, 5, 8, 11))
    for _ in range(64):
        profiles: list[dict[int, Fraction]] = []
        for group in groups:
            left = rng.randrange(1, len(group))
            for i in group[:left]:
                for j in group[left:]:
                    profiles.extend(
                        {i: Fraction(rng.randrange(1, 20), 5), j: Fraction(rng.randrange(1, 20), 5)}
                        for _ in range(rng.randrange(3))
                    )
        profiles.append({12: Fraction(rng.randrange(1, 20), 5)})
        rng.shuffle(profiles)
        floors = [rng.randrange(1, 4) for _ in range(13)]
        target = Fraction(rng.randrange(3, 8), 5)
        actual = minimum_weighted_bipartite_target_counts(profiles, floors, target)
        with monkeypatch.context() as context:
            context.setattr(_Cut, "component_source_side", _Cut.source_side)
            expected = minimum_weighted_bipartite_target_counts(profiles, floors, target)
        assert actual == expected
        assert all(sum(c / actual[i] for i, c in row.items()) <= target for row in profiles)


def test_split_threshold_cuts_scan_fewer_residual_arcs(monkeypatch):
    from tools.risk_research.robust_bipartite_cut import _Cut

    width = 64
    edges = [(start + i, start + (i + step) % width) for start in (0, width) for i in range(width) for step in (1, 3)]
    original = _Cut.source_side
    scanned = 0

    class CountedRow(dict[int, int]):
        def items(self):
            nonlocal scanned
            for item in super().items():
                scanned += 1
                yield item

    def counted(network):
        network.residual = [CountedRow(row) for row in network.residual]
        return original(network)

    monkeypatch.setattr(_Cut, "source_side", counted)
    actual = minimum_bipartite_edge_target_counts(2 * width, edges, Fraction(7, 20))
    split_scans = scanned
    scanned = 0
    monkeypatch.setattr(_Cut, "component_source_side", counted)
    assert minimum_bipartite_edge_target_counts(2 * width, edges, Fraction(7, 20)) == actual
    assert 0 < split_scans * 4 < scanned * 3


def test_weighted_cut_matches_exact_small_bipartite_allocations():
    rng = Random(701)
    for _ in range(140):
        size = rng.randrange(2, 6)
        split = rng.randrange(1, size)
        target = Fraction(rng.randrange(4, 9), 8)
        minima = [rng.randrange(1, 3) for _ in range(size)]
        profiles = []
        for u in range(split):
            for v in range(split, size):
                if rng.randrange(3) == 0:
                    profiles.append({u: Fraction(rng.randrange(1, 5), 8), v: Fraction(rng.randrange(1, 5), 8)})
        profiles.append({rng.randrange(size): Fraction(rng.randrange(1, 9), 8)})
        cap = max(ceil(sum(profile.values()) / target) for profile in profiles)
        upper = sum(max(floor, cap) for floor in minima)

        def feasible(counts, profiles=profiles, target=target):
            return all(sum(c / counts[v] for v, c in profile.items()) <= target for profile in profiles)

        choices = [range(floor, upper - sum(minima) + floor + 1) for floor in minima]
        expected = min(sum(counts) for counts in product(*choices) if sum(counts) <= upper and feasible(counts))
        result = minimum_weighted_bipartite_target_counts(profiles, minima, target)
        assert sum(result) == expected
        assert feasible(result)


def test_breakpoints_skip_arbitrarily_wide_constant_requirements():
    scale = 10**60
    epsilon = Fraction(1, scale**3)
    profiles = [{0: 1 - epsilon, leaf: epsilon} for leaf in (1, 2, 3)]
    assert minimum_weighted_bipartite_target_counts(profiles, [1] * 4, Fraction(1, scale)) == (scale + 1, 1, 1, 1)



def test_bipartite_chart_blocks_certify_a_cycle_with_two_faces_per_block():
    from tools.risk_research.robust_bipartite_cut import minimum_bipartite_chart_block_subtotals

    half = Fraction(1, 2)
    costs = [[half, half]] * 4
    floors = [[1, 1]] * 4
    charts = [{i: half, (i + 1) % 4: half} for i in range(4)]
    target = Fraction(7, 8)
    assert minimum_bipartite_chart_block_subtotals(costs, floors, charts, target, 7) is None
    assert minimum_bipartite_chart_block_subtotals(costs, floors, charts, target, 8) is None
    assert minimum_bipartite_chart_block_subtotals(costs, floors, charts, target, 9) is None
    result = minimum_bipartite_chart_block_subtotals(costs, floors, charts, target, 10)
    assert result in ((3, 2, 3, 2), (2, 3, 2, 3))


def test_bipartite_chart_blocks_keep_parallel_charts_and_an_isolated_unary_floor():
    from tools.risk_research.robust_bipartite_cut import minimum_bipartite_chart_block_subtotals

    one = Fraction(1)
    costs = [[one], [one], [one, one]]
    floors = [[1], [1], [1, 1]]
    charts = [{0: one, 1: Fraction(2)}, {0: Fraction(2), 1: one}, {2: one}]
    assert minimum_bipartite_chart_block_subtotals(costs, floors, charts, one, 7) is None
    assert minimum_bipartite_chart_block_subtotals(costs, floors, charts, one, 10) == (3, 3, 4)


def test_bipartite_chart_blocks_skip_long_subtotal_plateaus():
    from tools.risk_research.robust_bipartite_cut import minimum_bipartite_chart_block_subtotals

    size = 10**30
    small = Fraction(1, size**3)
    costs = [[Fraction(1, 4), Fraction(1, 4)], [Fraction(1)], [Fraction(1)], [Fraction(1)]]
    floors = [[size // 2, size // 2], [1], [1], [1]]
    charts = [{0: 1 - small, i: small} for i in (1, 2, 3)]
    # The wide block's floor risk is exactly 1/size, and its first
    # extra row lowers that risk enough to keep all leaves at their floors.
    target = Fraction(1, size)
    assert minimum_bipartite_chart_block_subtotals(costs, floors, charts, target, size + 3) is None
    assert minimum_bipartite_chart_block_subtotals(costs, floors, charts, target, 4 * size) == (size + 1, 1, 1, 1)



def test_bipartite_chart_blocks_check_all_caps_before_enumerating_plateaus(monkeypatch):
    from tools.risk_research.robust_bipartite_cut import _RiskBlock, minimum_bipartite_chart_block_subtotals

    def unexpected(*args):
        raise AssertionError("The infeasible chart at the caps rules out every design.")

    monkeypatch.setattr(_RiskBlock, "budget", unexpected)
    one = Fraction(1)
    charts = [{0: one, 1: one}, {2: Fraction(10), 3: one}]
    assert minimum_bipartite_chart_block_subtotals([[one]] * 4, [[1]] * 4, charts, Fraction(1, 100_000), 400_004) is None


def test_proportional_chart_columns_recover_wide_blocks_and_keep_unused_floors():
    from tools.risk_research.robust_bipartite_cut import minimum_proportional_bipartite_chart_counts

    quarter = Fraction(1, 4)
    profiles = []
    for i in range(4):
        first, second = 2 * i, 2 * ((i + 1) % 4)
        profiles.append({first + 1: quarter, first: quarter, second: quarter, second + 1: quarter})
    profiles[0][8] = Fraction(0)
    floors = [1] * 8 + [3]
    target = Fraction(7, 8)
    assert minimum_proportional_bipartite_chart_counts(profiles, floors, target, 12) is None
    counts = minimum_proportional_bipartite_chart_counts(profiles, floors, target, 13)
    assert counts is not None and counts[8] == 3 and sum(counts) == 13
    assert all(sum(cost / counts[face] for face, cost in profile.items()) <= target for profile in profiles)


def test_proportional_chart_counts_handle_equal_and_unequal_edge_scale_ratios():
    from tools.risk_research.robust_bipartite_cut import minimum_proportional_bipartite_chart_counts

    one, two, three = map(Fraction, (1, 2, 3))
    profiles = [{0: two, 1: one}, {0: 2 * three, 1: three}, {2: one, 3: two}, {2: two, 3: one}]
    floors = [1] * 4
    assert minimum_proportional_bipartite_chart_counts(profiles, floors, one, 23) is None
    counts = minimum_proportional_bipartite_chart_counts(profiles, floors, one, 24)
    assert counts is not None and counts[0] + counts[1] == 18 and counts[2:] == (3, 3)
    assert all(sum(cost / counts[face] for face, cost in profile.items()) <= one for profile in profiles)


def test_proportional_chart_columns_keep_all_floors_when_the_risk_is_zero():
    from tools.risk_research.robust_bipartite_cut import minimum_proportional_bipartite_chart_counts

    assert minimum_proportional_bipartite_chart_counts([{}], [3, 2], Fraction(1), 5) == (3, 2)
    assert minimum_proportional_bipartite_chart_counts([{}], [3, 2], Fraction(1), 4) is None



def test_one_row_chart_block_cover_skips_threshold_enumeration(monkeypatch):
    from tools.risk_research import robust_bipartite_cut

    def unexpected(*args):
        raise AssertionError("A minimum cover already certifies the exact block budget.")

    monkeypatch.setattr(robust_bipartite_cut, "_minimum_threshold_cut", unexpected)
    half = Fraction(1, 2)
    costs = [[half, half]] * 8
    floors = [[1, 1]] * 8
    charts = [{i: half, j: half} for i in range(3) for j in range(3, 8)]
    solve = robust_bipartite_cut.minimum_bipartite_chart_block_subtotals
    assert solve(costs, floors, charts, Fraction(7, 8), 18) is None
    assert solve(costs, floors, charts, Fraction(7, 8), 10**100) == (3, 3, 3, 2, 2, 2, 2, 2)



def test_one_row_chart_block_cover_skips_matching_at_the_floor_cap(monkeypatch):
    from tools.risk_research import robust_bipartite_cut

    def unexpected(*args):
        raise AssertionError("The floor allocation is the only design within the cap.")

    monkeypatch.setattr(robust_bipartite_cut, "_one_row_chart_block_cover", unexpected)
    one = Fraction(1)
    solve = robust_bipartite_cut.minimum_bipartite_chart_block_subtotals
    assert solve([[one], [one]], [[1], [1]], [{0: one, 1: one}], Fraction(3, 2), 2) is None
    assert solve([[one], [one]], [[1], [1]], [{0: one, 1: one}], Fraction(2), 2) == (1, 1)



def test_asymmetric_chart_cut_keeps_different_thresholds_at_one_block(monkeypatch):
    from tools.risk_research import robust_bipartite_cut

    cut = robust_bipartite_cut._minimum_threshold_cut

    def with_one_arc_per_chart(labels, left, requirements):
        requirements = list(requirements)
        assert labels[0] == expected_labels
        assert len(requirements) == 4
        return cut(labels, left, requirements)

    monkeypatch.setattr(robust_bipartite_cut, "_minimum_threshold_cut", with_one_arc_per_chart)
    one = Fraction(1)
    charts = [{0: one, 1: Fraction(3)}, *({0: one, j: Fraction(11, 4)} for j in (2, 3, 4))]
    solve = robust_bipartite_cut.minimum_bipartite_chart_block_subtotals
    expected_labels = [1, 2, 4]
    assert solve([[one]] * 5, [[1]] * 5, charts, Fraction(13, 4), 10) == (2, 2, 1, 1, 1)
    expected_labels = [1, 2]
    assert solve([[one]] * 5, [[1]] * 5, charts, Fraction(13, 4), 7) == (2, 2, 1, 1, 1)
    assert solve([[one]] * 5, [[1]] * 5, charts, Fraction(13, 4), 6) is None
