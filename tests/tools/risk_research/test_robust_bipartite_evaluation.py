"""Check the graph-based robust designs against exact enumeration."""

from fractions import Fraction
from itertools import combinations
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
