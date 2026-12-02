"""Minimum vertex-cover witnesses for bipartite robust evaluation profiles."""

from collections import deque
from collections.abc import Iterable, Iterator, Mapping, Sequence


class _NonBipartiteSupport(ValueError):
    """A support graph contains an odd cycle."""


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
                    raise _NonBipartiteSupport("the evaluation support graph must be bipartite")
                if not sides[other]:
                    sides[other] = -sides[vertex]
                    queue.append(other)
    return [vertex for vertex, side in enumerate(sides) if side == 1]


def _alternating_layers(
    roots: Sequence[int], neighbors: Sequence[Sequence[int]], mate: Sequence[int]
) -> tuple[list[int], int | None, set[int]]:
    distance = [-1] * len(neighbors)
    for vertex in roots:
        distance[vertex] = 0
    reached_right: set[int] = set()
    queue = deque(roots)
    terminal = None
    while queue:
        vertex = queue.popleft()
        depth = distance[vertex]
        if terminal is not None and depth > terminal:
            break
        for other in neighbors[vertex]:
            if other == mate[vertex]:
                continue
            reached_right.add(other)
            linked = mate[other]
            if linked < 0:
                terminal = depth
            elif terminal is None and distance[linked] < 0:
                distance[linked] = depth + 1
                queue.append(linked)
    return distance, terminal, reached_right


def _augment_layer(root: int, terminal: int, distance: list[int], remaining: Sequence[Iterator[int]], mate: list[int]) -> None:
    left_path = [root]
    right_path: list[int] = []
    while left_path:
        vertex = left_path[-1]
        depth = distance[vertex]
        for other in remaining[vertex]:
            linked = mate[other]
            if linked < 0 and depth == terminal:
                right_path.append(other)
                for u, v in zip(left_path, right_path, strict=True):
                    mate[u], mate[v] = v, u
                    distance[u] = -1
                return
            if depth < terminal and linked >= 0 and distance[linked] == depth + 1:
                left_path.append(linked)
                right_path.append(other)
                break
        else:
            distance[vertex] = -1
            left_path.pop()
            if right_path:
                right_path.pop()


def _matching_cover(left: Sequence[int], neighbors: Sequence[Sequence[int]], mate: list[int]) -> set[int]:
    """Augment vertex-disjoint shortest paths in batches, then extract a cover."""
    while True:
        roots = [vertex for vertex in left if mate[vertex] < 0]
        distance, terminal, reached_right = _alternating_layers(roots, neighbors, mate)
        if terminal is None:
            return {vertex for vertex in left if distance[vertex] < 0} | reached_right
        remaining = [iter(adjacent) for adjacent in neighbors]
        for vertex in roots:
            _augment_layer(vertex, terminal, distance, remaining, mate)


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
    cover = _matching_cover(left, neighbors, mate)
    return tuple(1 + (vertex in cover) for vertex in range(size))



def minimum_two_row_cover_increments(size: int, edges: Iterable[tuple[int, int]]) -> tuple[int, ...]:
    """Minimize integer increments subject to a sum of at least two on each edge."""
    if type(size) is not int or size < 1:
        raise ValueError("the number of vertices must be a positive integer")

    def double_edges() -> Iterator[tuple[int, int]]:
        for u, v in edges:
            if type(u) is not int or type(v) is not int or not 0 <= u < size or not 0 <= v < size or u == v:
                raise ValueError("edges must join two distinct vertex indices")
            yield u, size + v
            yield v, size + u

    counts = minimum_bipartite_evaluation_counts(2 * size, double_edges())
    return tuple(counts[i] + counts[size + i] - 2 for i in range(size))



def verify_half_integral_cover_budget(
    increments_twice: Sequence[int],
    demands: Mapping[tuple[int, int], int],
    matching: Iterable[tuple[int, int]],
) -> bool:
    """Check a feasible half-integral budget and a tight matching lower bound.

    Demands use ascending original vertex pairs. Matching pairs list the
    original index of the left copy first and the right copy second.
    """
    size = len(increments_twice)
    if any(type(n) is not int or n < 0 for n in increments_twice):
        return False
    for (u, v), demand in demands.items():
        if type(u) is not int or type(v) is not int or not 0 <= u < v < size:
            return False
        if type(demand) is not int or demand < 0 or increments_twice[u] + increments_twice[v] < 2 * demand:
            return False
    used_left: set[int] = set()
    used_right: set[int] = set()
    weight = 0
    for u, v in matching:
        if type(u) is not int or type(v) is not int or u in used_left or v in used_right:
            return False
        edge = (min(u, v), max(u, v))
        if edge not in demands:
            return False
        used_left.add(u)
        used_right.add(v)
        weight += demands[edge]
    return weight == sum(increments_twice)
