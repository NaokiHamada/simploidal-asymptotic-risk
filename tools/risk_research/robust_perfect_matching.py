"""Exact equal-edge robust counts on a bipartite graph with a perfect matching."""

from collections.abc import Iterable
from fractions import Fraction
from math import ceil

from tools.risk_research.robust_bipartite_evaluation import (
    _augment_or_cover,
    _left_vertices,
)


def minimum_matched_evaluation_counts(size: int, edges: Iterable[tuple[int, int]], target: Fraction) -> tuple[int, ...]:
    """Return counts when nonisolated vertices have a bipartite perfect matching."""
    if type(size) is not int or size < 1:
        raise ValueError("the number of vertices must be a positive integer")
    if not isinstance(target, Fraction) or target <= 0:
        raise ValueError("target must be a positive fraction")
    adjacency: list[set[int]] = [set() for _ in range(size)]
    for u, v in edges:
        if type(u) is not int or type(v) is not int or not 0 <= u < size or not 0 <= v < size or u == v:
            raise ValueError("edges must join two distinct vertex indices")
        adjacency[u].add(v)
        adjacency[v].add(u)
    neighbors = [sorted(group) for group in adjacency]
    left = [vertex for vertex in _left_vertices(neighbors) if neighbors[vertex]]
    mate = [-1] * size
    while _augment_or_cover(left, neighbors, mate) is None:
        pass
    if any(neighbors[v] and mate[v] < 0 for v in range(size)):
        raise ValueError("the nonisolated vertices must have a perfect matching")

    budget = max(2, ceil(2 / target))
    smaller, larger = budget // 2, (budget + 1) // 2
    if Fraction(1, 2 * smaller) + Fraction(1, 2 * larger) > target:
        smaller = larger
    left_set = set(left)
    return tuple(1 if not group else smaller if v in left_set else larger for v, group in enumerate(neighbors))
