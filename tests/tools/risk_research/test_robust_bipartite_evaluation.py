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
