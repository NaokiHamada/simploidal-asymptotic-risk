"""Check the graph-based robust designs against exact enumeration."""

from fractions import Fraction
from itertools import combinations
from random import Random

import pytest

from tools.risk_research.robust_bipartite_evaluation import (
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
