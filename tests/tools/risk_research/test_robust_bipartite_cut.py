"""Compare bipartite target cuts against direct bounded allocation enumeration."""

from fractions import Fraction
from itertools import product
from math import ceil
from random import Random

from tools.risk_research.robust_bipartite_cut import (
    minimum_bipartite_edge_target_counts,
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
