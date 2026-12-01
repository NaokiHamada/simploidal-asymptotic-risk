"""Minimum vertex-cover witnesses for bipartite robust evaluation profiles."""

from collections import deque
from collections.abc import Iterable, Sequence


def _left_vertices(neighbors: Sequence[Sequence[int]]) -> list[int]:
    sides = [0] * len(neighbors)
    for seed in range(len(neighbors)):
        if sides[seed]:
            continue
        sides[seed] = 1
        queue = deque([seed])
        while queue:
            vertex = queue.popleft()
            for other in neighbors[vertex]:
                if sides[other] == sides[vertex]:
                    raise ValueError("the evaluation support graph must be bipartite")
                if not sides[other]:
                    sides[other] = -sides[vertex]
                    queue.append(other)
    return [vertex for vertex, side in enumerate(sides) if side == 1]


def _augment_or_cover(left: Sequence[int], neighbors: Sequence[Sequence[int]], mate: list[int]) -> set[int] | None:
    reached_left = {vertex for vertex in left if mate[vertex] < 0}
    parent_right: dict[int, int] = {}
    queue = deque(vertex for vertex in left if mate[vertex] < 0)
    while queue:
        vertex = queue.popleft()
        for other in neighbors[vertex]:
            if other == mate[vertex] or other in parent_right:
                continue
            parent_right[other] = vertex
            if mate[other] < 0:
                while other >= 0:
                    parent = parent_right[other]
                    before = mate[parent]
                    mate[parent] = other
                    mate[other] = parent
                    other = before
                return None
            reached_left.add(mate[other])
            queue.append(mate[other])
    return (set(left) - reached_left) | set(parent_right)


def minimum_bipartite_evaluation_counts(size: int, edges: Iterable[tuple[int, int]]) -> tuple[int, ...]:
    """Return robust counts for equal two-vertex profiles and targets in [3/4, 1)."""
    if type(size) is not int or size < 1:
        raise ValueError("the number of vertices must be a positive integer")
    adjacent: list[set[int]] = [set() for _ in range(size)]
    for u, v in edges:
        if type(u) is not int or type(v) is not int or not 0 <= u < size or not 0 <= v < size or u == v:
            raise ValueError("edges must join two distinct vertex indices")
        adjacent[u].add(v)
        adjacent[v].add(u)
    neighbors = [sorted(group) for group in adjacent]
    left = _left_vertices(neighbors)
    mate = [-1] * size
    while True:
        cover = _augment_or_cover(left, neighbors, mate)
        if cover is not None:
            return tuple(1 + (vertex in cover) for vertex in range(size))
