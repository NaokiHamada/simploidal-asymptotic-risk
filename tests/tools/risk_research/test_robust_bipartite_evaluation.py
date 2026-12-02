"""Check the graph-based robust designs against exact enumeration."""

from fractions import Fraction
from itertools import combinations, product
from random import Random

import pytest

from tools.risk_research.robust_bipartite_evaluation import (
    _matching_cover,
    minimum_bipartite_evaluation_counts,
)


def test_bipartite_robust_counts_match_exhaustive_vertex_subsets():
    rng = Random(7201)
    for _ in range(180):
        size = rng.randrange(2, 10)
        middle = rng.randrange(1, size)
        edges = tuple((u, v) for u in range(middle) for v in range(middle, size) if rng.randrange(3) == 0)
        result = minimum_bipartite_evaluation_counts(size, edges)
        expected = next(
            k
            for k in range(size + 1)
            if any(all(u in cover or v in cover for u, v in edges) for cover in combinations(range(size), k))
        )
        assert sum(result) == size + expected
        assert all(Fraction(1, 2 * result[u]) + Fraction(1, 2 * result[v]) <= Fraction(3, 4) for u, v in edges)


def test_bipartite_robust_counts_handle_even_cycles_duplicates_and_isolates():
    assert sum(minimum_bipartite_evaluation_counts(5, ((0, 1), (1, 2), (2, 3), (3, 0), (0, 1)))) == 7
    with pytest.raises(ValueError, match="bipartite"):
        minimum_bipartite_evaluation_counts(3, ((0, 1), (1, 2), (2, 0)))
    with pytest.raises(ValueError, match="distinct"):
        minimum_bipartite_evaluation_counts(3, ((0, 0),))


def test_batched_matching_repairs_a_long_alternating_path():
    width = 2000
    left = list(range(width))
    neighbors = [[v + width, v + width + 1] if v + 1 < width else [width] for v in left]
    neighbors += [[] for _ in left]
    mate = [-1] * (2 * width)
    cover = _matching_cover(left, neighbors, mate)
    assert cover == set(left)
    assert all(right >= 0 and mate[right] == left for left, right in enumerate(mate))



def test_two_row_cover_uses_the_bipartite_double_of_an_odd_graph():
    from tools.risk_research.robust_bipartite_evaluation import minimum_two_row_cover_increments

    solve = minimum_two_row_cover_increments
    assert solve(4, [(0, 1), (1, 2), (2, 0)]) == (1, 1, 1, 0)
    assert solve(5, [(0, i) for i in range(1, 5)]) == (2, 0, 0, 0, 0)



def test_half_integral_cover_budget_checks_primal_feasibility_and_matching():
    from tools.risk_research.robust_bipartite_evaluation import verify_half_integral_cover_budget

    demands = {(0, 1): 3, (0, 2): 3, (1, 2): 3}
    matching = [(0, 1), (1, 2), (2, 0)]
    assert verify_half_integral_cover_budget([3, 3, 3, 0], demands, matching)
    assert not verify_half_integral_cover_budget([2, 3, 4], demands, matching)
    assert not verify_half_integral_cover_budget([4, 3, 3], demands, matching)
    assert not verify_half_integral_cover_budget([3, 3, 3], demands, [(0, 1), (0, 2), (2, 0)])
    assert not verify_half_integral_cover_budget([3, 3, 3], demands, [(0, 1), (1, 1), (2, 0)])


def test_half_integral_cover_assignment_certifies_large_mixed_demands():
    from tools.risk_research.robust_bipartite_evaluation import minimum_half_integral_row_cover, verify_half_integral_cover_budget

    base = 10**80
    demands = {(0, 1): base + 17, (0, 2): base + 21, (1, 2): base + 19}
    counts, matching = minimum_half_integral_row_cover(3, demands)
    assert counts == (base + 19, base + 15, base + 23)
    assert verify_half_integral_cover_budget(counts, demands, matching)


def test_half_integral_cover_assignment_skips_isolated_blocks():
    from tools.risk_research.robust_bipartite_evaluation import minimum_half_integral_row_cover

    counts, matching = minimum_half_integral_row_cover(400, {(37, 182): 17})
    assert sum(counts) == 34
    assert all(count == 0 for i, count in enumerate(counts) if i not in (37, 182))
    assert set(matching) == {(37, 182), (182, 37)}


def test_half_integral_cover_assignment_uses_separate_connected_components():
    from tools.risk_research.robust_bipartite_evaluation import minimum_half_integral_row_cover, verify_half_integral_cover_budget

    demands = {
        edge: demand
        for i in range(0, 360, 3)
        for edge, demand in (((i, i + 1), 17), ((i, i + 2), 21), ((i + 1, i + 2), 19))
    }
    counts, matching = minimum_half_integral_row_cover(360, demands)
    assert counts == (19, 15, 23) * 120
    assert verify_half_integral_cover_budget(counts, demands, matching)


def test_half_integral_cover_uses_the_tree_recurrence_on_a_long_path():
    from tools.risk_research.robust_bipartite_evaluation import minimum_half_integral_row_cover, verify_half_integral_cover_budget

    demands = {(i, i + 1): 17 for i in range(399)}
    counts, matching = minimum_half_integral_row_cover(400, demands, work_limit=16_384)
    assert sum(counts) == 6_800
    assert all(value % 2 == 0 for value in counts)
    assert verify_half_integral_cover_budget(counts, demands, matching)


def test_cycle_row_cover_finds_the_exact_integer_and_scaled_real_optima():
    from tools.risk_research.robust_bipartite_evaluation import minimum_cycle_row_cover

    demands = (17, 19, 21)
    integer = minimum_cycle_row_cover(demands)
    twice_real = minimum_cycle_row_cover(tuple(2 * d for d in demands))
    assert sum(integer) == 29
    assert sum(twice_real) == 57
    assert all(integer[i] + integer[(i + 1) % 3] >= demand for i, demand in enumerate(demands))


def test_cycle_row_cover_handles_a_large_demand_on_a_long_odd_cycle():
    from tools.risk_research.robust_bipartite_evaluation import minimum_cycle_row_cover

    width, demand = 101, 10**22 + 1
    increments = minimum_cycle_row_cover((demand,) * width, work_limit=8 * width)
    assert sum(increments) == (width * demand + 1) // 2
    assert all(increments[i] + increments[(i + 1) % width] >= demand for i in range(width))
    with pytest.raises(ArithmeticError, match="cycle cover exceeds"):
        minimum_cycle_row_cover((demand,) * width, work_limit=width)


def test_cycle_row_cover_fixes_a_most_negative_tight_label_to_zero():
    from collections import deque

    from tools.risk_research.robust_bipartite_evaluation import minimum_cycle_row_cover

    counts = minimum_cycle_row_cover(deque((9, 1, 1)), work_limit=24)
    assert sum(counts) == 9
    assert counts[2] == 0
    assert counts[0] >= 1 and counts[1] >= 1


@pytest.mark.parametrize(
    ("demands", "total"),
    [((7, 10, 7, 10), 20), ((10, 1, 1, 10, 1, 1), 20)],
)
def test_even_cycle_row_cover_handles_perfect_and_partial_matching_certificates(demands, total):
    from tools.risk_research.robust_bipartite_evaluation import minimum_cycle_row_cover

    counts = minimum_cycle_row_cover(demands, work_limit=16 * len(demands))
    assert sum(counts) == total
    assert all(counts[i] + counts[(i + 1) % len(demands)] >= demand for i, demand in enumerate(demands))


def test_cycle_attachment_cost_recovers_both_integer_marginal_thresholds():
    from tools.risk_research.robust_bipartite_evaluation import cycle_attachment_cost

    assert cycle_attachment_cost((5, 1, 3)) == (1, 3, 4)
    assert cycle_attachment_cost((2, 2, 2)) == (2, 1, 1)
    assert cycle_attachment_cost((0, 2, 0, 0)) == (2, 0, 0)
    with pytest.raises(ArithmeticError, match="cycle attachment exceeds"):
        cycle_attachment_cost((5, 1, 3), work_limit=71)


def test_cactus_cover_composes_bridges_and_cycles_with_distinct_attachments():
    from tools.risk_research.robust_bipartite_evaluation import minimum_cactus_cover_from_blocks

    blocks = [(0, 1, 2), (1, 3), (3, 4, 5), (0, 6)]
    demands = {(0, 1): 3, (1, 2): 3, (0, 2): 3, (1, 3): 2, (3, 4): 2, (4, 5): 3, (3, 5): 2, (0, 6): 1}
    counts = minimum_cactus_cover_from_blocks(7, demands, blocks)
    assert sum(counts) == 9
    assert all(counts[i] + counts[j] >= demand for (i, j), demand in demands.items())
    with pytest.raises(ValueError, match="share only"):
        minimum_cactus_cover_from_blocks(7, demands, [*blocks, (2, 4)])


def test_cactus_cover_optimum_is_independent_of_the_attachment_order():
    from tools.risk_research.robust_bipartite_evaluation import minimum_cactus_cover_from_blocks

    demands = {(0, 1): 3, (1, 2): 2, (2, 3): 3, (0, 3): 0, (2, 4): 1, (2, 5): 2, (4, 5): 3, (2, 6): 3}
    optimum = min(
        sum(rows)
        for rows in product(range(4), repeat=7)
        if all(rows[i] + rows[j] >= demand for (i, j), demand in demands.items())
    )
    orders = (
        [(0, 1, 2, 3), (2, 4, 5), (2, 6)],
        [(6, 2), (2, 1, 0, 3), (2, 5, 4)],
    )
    for blocks in orders:
        counts = minimum_cactus_cover_from_blocks(7, demands, blocks)
        assert all(counts[i] + counts[j] >= demand for (i, j), demand in demands.items())
        assert sum(counts) == optimum


def test_many_sibling_leaf_demands_are_reduced_in_one_batch():
    from tools.risk_research.robust_bipartite_evaluation import minimum_cycle_row_cover, peel_chart_demand_leaves

    width, demand = 303, 10**5
    triangle = {(0, 1): demand + 1, (1, 2): demand + 5, (0, 2): demand + 3}
    demands = {**triangle, **{(0, i): i + 17 for i in range(3, width)}}
    remaining, shifts = peel_chart_demand_leaves(width, demands, work_limit=1500)
    assert shifts[0] == width + 16
    assert not any(shifts[1:])
    assert remaining == {
        (i, j): amount - shifts[i] - shifts[j] for (i, j), amount in triangle.items()
    }
    counts = minimum_cycle_row_cover(tuple(remaining[edge] for edge in triangle))
    restored = tuple(shifts[i] + (counts[i] if i < 3 else 0) for i in range(width))
    assert sum(restored) == (3 * demand + 10) // 2
    assert all(restored[i] + restored[j] >= value for (i, j), value in demands.items())


@pytest.mark.parametrize(("demand", "first", "second"), [(10, 4, 6), (11, 4, 7)])
def test_leaf_peeling_drains_an_edge_covered_by_shifts_at_both_endpoints(demand, first, second):
    from tools.risk_research.robust_bipartite_evaluation import peel_chart_demand_leaves

    remaining, shifts = peel_chart_demand_leaves(4, {(0, 1): demand, (0, 2): first, (1, 3): second})
    assert remaining == {}
    assert shifts == (first, second, 0, 0)


def test_leaf_peeling_handles_leaves_exposed_one_at_a_time_at_a_hub():
    from tools.risk_research.robust_bipartite_evaluation import (
        minimum_half_integral_row_cover,
        peel_chart_demand_leaves,
    )

    triangles = 1100
    size = 2 * triangles + 5
    clique = (0, size - 4, size - 3, size - 2)
    demand = triangles + 5
    clique_demands = {edge: demand for edge in combinations(clique, 2)}
    demands = {(0, size - 1): 1, **clique_demands}
    for i in range(1, triangles + 1):
        a, b = 2 * i - 1, 2 * i
        demands.update({(0, a): i, (0, b): i + 2, (a, b): 1})

    remaining, shifts = peel_chart_demand_leaves(size, demands, work_limit=120_000)
    assert remaining == {(i, j): demand - shifts[i] - shifts[j] for i, j in clique_demands}
    assert shifts == (triangles + 1, *((0, 1) * triangles), 0, 0, 0, 0)

    doubled, _ = minimum_half_integral_row_cover(size, remaining)
    triangle_sum = (3 * demand + 1) // 2
    assert (sum(doubled) + 1) // 2 == triangle_sum
    restored = list(shifts)
    for i, count in zip(clique[1:], (demand // 2, (demand + 1) // 2, (demand + 1) // 2), strict=True):
        restored[i] += count
    assert sum(restored) == 2 * triangles + 1 + triangle_sum
    assert all(restored[i] + restored[j] >= value for (i, j), value in demands.items())


def test_theta_row_cover_accounts_for_both_common_endpoint_counts():
    from tools.risk_research.robust_bipartite_evaluation import minimum_theta_row_cover

    assert minimum_theta_row_cover(((1, 1),) * 3) == (1, 1, ((0,),) * 3)
    demand = 10**70
    assert minimum_theta_row_cover(((demand, demand),) * 3) == (demand, demand, ((0,),) * 3)
    left, right, interiors = minimum_theta_row_cover(((5,), (2, 2), (1, 3, 4)))
    assert left + right >= 5
    assert interiors[0] == ()
    assert left + right + sum(map(sum, interiors)) == 8


def test_theta_row_cover_checks_integers_beside_a_half_integral_envelope_crossing():
    from tools.risk_research.robust_bipartite_evaluation import minimum_theta_row_cover

    scale = 10**180
    paths = ((2 * scale + 1,), (2 * scale, 2 * scale))
    left, right, interiors = minimum_theta_row_cover(paths, work_limit=300)
    assert (left, right, interiors) == (scale, scale + 1, ((), (scale,)))
    assert left + right + sum(map(sum, interiors)) == 3 * scale + 1


def test_root_and_forest_cover_solves_a_fan_with_large_demands():
    from tools.risk_research.robust_bipartite_evaluation import minimum_row_cover_with_forest_without_root

    width, demand = 17, 10**50
    demands = {(0, i): demand + 1 for i in range(1, width)}
    demands.update({(i, i + 1): demand for i in range(1, width - 1)})
    assert minimum_row_cover_with_forest_without_root(width, demands, 0, work_limit=19_000) == (
        demand // 2 + 1,
        *((demand // 2,) * (width - 1)),
    )
    with pytest.raises(ValueError, match="forest without the root"):
        minimum_row_cover_with_forest_without_root(4, {(1, 2): 1, (1, 3): 1, (2, 3): 1}, 0)
    assert minimum_row_cover_with_forest_without_root(4, {(1, 2): 1, (1, 3): 1, (2, 3): 0}, 0) == (0, 1, 0, 0)


def test_integer_root_cover_can_leave_an_even_cycle():
    from tools.risk_research.robust_bipartite_evaluation import minimum_row_cover_with_bipartite_remainder

    scale = 10**20
    edges = [(0, i) for i in range(1, 5)] + [(1, 2), (2, 3), (3, 4), (1, 4)]
    demands = dict.fromkeys(edges, 2 * scale + 1)
    counts = minimum_row_cover_with_bipartite_remainder(5, demands, 0)
    assert counts[0] == scale + 1
    assert sum(counts) == 5 * scale + 3
    assert all(counts[i] + counts[j] >= demand for (i, j), demand in demands.items())
    with pytest.raises(ValueError, match="must be bipartite"):
        minimum_row_cover_with_bipartite_remainder(5, {**demands, (1, 3): 1}, 0)


def test_bipartite_remainder_budgets_tree_components_at_the_linear_rate():
    from tools.risk_research.robust_bipartite_evaluation import minimum_row_cover_with_bipartite_remainder

    edges = [(0, 1), (0, 5), (1, 2), (2, 3), (3, 4), (1, 4)]
    edges.extend((i, i + 1) for i in range(5, 44))
    demands = dict.fromkeys(edges, 1)
    counts = minimum_row_cover_with_bipartite_remainder(45, demands, 0)
    assert sum(counts) == 22
    assert all(counts[i] + counts[j] >= 1 for i, j in edges)


def test_bipartite_remainder_charges_the_graph_after_subtracting_root_floors():
    from tools.risk_research.robust_bipartite_evaluation import minimum_row_cover_with_bipartite_remainder

    demands = {(i, i + 1): 1 for i in range(1, 40)}
    demands.update({(1, 40): 1, (0, 1): 3})
    counts = minimum_row_cover_with_bipartite_remainder(41, demands, 0, work_limit=3300)
    # The root edge and 19 disjoint unit edges give the matching lower bound.
    assert sum(counts) == 22
    assert all(counts[i] + counts[j] >= demand for (i, j), demand in demands.items())
    with pytest.raises(ArithmeticError, match="exact root-and-bipartite cover exceeds its work limit"):
        minimum_row_cover_with_bipartite_remainder(41, demands, 0, work_limit=1500)


def test_bipartite_remainder_rounds_a_real_optimum_independently_of_demand_magnitude():
    from tools.risk_research.robust_bipartite_evaluation import minimum_row_cover_with_bipartite_remainder

    scale = 10**180
    edges = [(0, i) for i in range(1, 5)] + [(1, 2), (2, 3), (3, 4), (1, 4)]
    demands = dict.fromkeys(edges, 2 * scale + 1)
    counts = minimum_row_cover_with_bipartite_remainder(5, demands, 0, work_limit=300)
    assert counts[0] == scale + 1
    assert sum(counts) == 5 * scale + 3
    assert all(counts[i] + counts[j] >= demand for (i, j), demand in demands.items())


def test_bipartite_remainder_does_not_charge_an_assignment_for_isolates():
    from tools.risk_research.robust_bipartite_evaluation import minimum_row_cover_with_bipartite_remainder

    scale = 10**180
    demands = {(0, 1): 2 * scale + 1, (0, 2): 2 * scale + 1, (1, 2): 2 * scale + 1}
    counts = minimum_row_cover_with_bipartite_remainder(45, demands, 0, work_limit=400)
    assert sum(counts) == 3 * scale + 2
    assert all(counts[i] + counts[j] >= demand for (i, j), demand in demands.items())
    assert not any(counts[3:])


def test_bipartite_remainder_vertices_checks_both_crossing_parities():
    from tools.risk_research.robust_bipartite_evaluation import bipartite_remainder_vertices

    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (0, 3), (0, 4)]
    assert bipartite_remainder_vertices(6, edges) == (0, 3, 4)
    assert bipartite_remainder_vertices(6, edges[:-1]) == tuple(range(6))
    assert bipartite_remainder_vertices(8, [*edges, (5, 6), (6, 7), (5, 7)]) == ()


def test_vertex_cover_with_bipartite_remainder_accepts_an_empty_tight_graph():
    from tools.risk_research.robust_bipartite_evaluation import minimum_vertex_cover_with_bipartite_remainder

    assert minimum_vertex_cover_with_bipartite_remainder(0, (), (), work_limit=0) == ()
    with pytest.raises(ValueError, match="edges must join"):
        minimum_vertex_cover_with_bipartite_remainder(0, [(0, 1)], ())
    with pytest.raises(ValueError, match="removed vertices"):
        minimum_vertex_cover_with_bipartite_remainder(0, (), (0,))

def test_vertex_cover_with_bipartite_remainder_branches_on_two_vertices():
    from tools.risk_research.robust_bipartite_evaluation import minimum_vertex_cover_with_bipartite_remainder

    edges = [(0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5), (2, 3)]
    cover = minimum_vertex_cover_with_bipartite_remainder(6, edges, (2, 3))
    assert len(cover) == 4
    assert all(i in cover or j in cover for i, j in edges)
    with pytest.raises(ValueError, match="must be bipartite"):
        minimum_vertex_cover_with_bipartite_remainder(6, edges, (2,))
    with pytest.raises(ArithmeticError, match="work limit"):
        minimum_vertex_cover_with_bipartite_remainder(6, edges, (2, 3), work_limit=30)


def test_vertex_cover_with_bipartite_remainder_budgets_isolated_vertices_linearly():
    from tools.risk_research.robust_bipartite_evaluation import minimum_vertex_cover_with_bipartite_remainder

    edges = [(0, 1), (0, 2), (1, 2)]
    cover = minimum_vertex_cover_with_bipartite_remainder(200, edges, (0,))
    assert len(cover) == 2
    assert all(i in cover or j in cover for i, j in edges)


def test_vertex_cover_with_bipartite_remainder_meters_disjoint_augmentations_as_a_batch():
    from tools.risk_research.robust_bipartite_evaluation import minimum_vertex_cover_with_bipartite_remainder

    edges = [(0, 1), (0, 2), (1, 2)] + [(i, i + 1) for i in range(3, 201, 2)]
    cover = minimum_vertex_cover_with_bipartite_remainder(201, edges, (0,))
    assert len(cover) == 101
    assert all(i in cover or j in cover for i, j in edges)


def test_find_two_vertices_meeting_all_odd_cycles_without_a_triangle():
    from tools.risk_research.robust_bipartite_evaluation import bipartite_deletion_up_to_two, bipartite_remainder_vertices

    assert bipartite_deletion_up_to_two(0, (), work_limit=0) == ()
    assert bipartite_remainder_vertices(0, ()) == ()
    first = [(i, (i + 1) % 5) for i in range(5)]
    second = [(i + 5, (i + 1) % 5 + 5) for i in range(5)]
    assert bipartite_deletion_up_to_two(10, first[:-1]) == ()
    assert len(bipartite_deletion_up_to_two(10, first) or ()) == 1
    edges = [*first, *second, (0, 5)]
    result = bipartite_deletion_up_to_two(10, edges)
    assert result is not None and len(result) == 2 and result[0] < 5 <= result[1]
    assert bipartite_deletion_up_to_two(5, list(combinations(range(5), 2))) is None
    with pytest.raises(ArithmeticError, match="work limit"):
        bipartite_deletion_up_to_two(10, edges, work_limit=10 + 2 * len(edges))


def test_two_vertex_deletion_search_tests_a_degree_two_cycle_only_once():
    from tools.risk_research.robust_bipartite_evaluation import bipartite_deletion_up_to_two

    edges = [(base + i, base + (i + 1) % 11) for base in (0, 11, 22) for i in range(11)]
    assert bipartite_deletion_up_to_two(33, edges, work_limit=2 * (33 + 2 * len(edges))) is None
