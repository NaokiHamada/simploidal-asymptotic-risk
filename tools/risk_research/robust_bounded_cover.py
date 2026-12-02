"""Bounded exact vertex covers for robust edge-profile budgets."""

from collections.abc import Iterable, Iterator, Mapping, Sequence

from tools.risk_research.robust_bipartite_evaluation import (
    _NonBipartiteSupport,
    minimum_bipartite_evaluation_counts,
    verify_half_integral_cover_budget,
)

_Edge = tuple[int, int]


def _without(edges: Sequence[_Edge], vertices: set[int]) -> tuple[_Edge, ...]:
    return tuple((u, v) for u, v in edges if u not in vertices and v not in vertices)


def _maximal_matching_vertices(edges: Sequence[_Edge]) -> set[int]:
    covered: set[int] = set()
    for u, v in edges:
        if u not in covered and v not in covered:
            covered.update((u, v))
    return covered


def _adjacency(edges: Sequence[_Edge]) -> dict[int, set[int]]:
    neighbors: dict[int, set[int]] = {}
    for u, v in edges:
        neighbors.setdefault(u, set()).add(v)
        neighbors.setdefault(v, set()).add(u)
    return neighbors


def _edge_components(edges: Sequence[_Edge]) -> Iterator[tuple[_Edge, ...]]:
    neighbors = _adjacency(edges)
    unseen = set(neighbors)
    for seed in neighbors:
        if seed not in unseen:
            continue
        unseen.remove(seed)
        pending = [seed]
        connected = []
        while pending:
            v = pending.pop()
            for other in neighbors[v]:
                if v < other:
                    connected.append((v, other))
                if other in unseen:
                    unseen.remove(other)
                    pending.append(other)
        yield tuple(sorted(connected))


def _bounded_cover(edges: tuple[_Edge, ...], budget: int) -> set[int] | None:
    stack: list[tuple[tuple[_Edge, ...], set[int]]] = [(edges, set())]
    while stack:
        remaining, selected = stack.pop()
        while remaining:
            available = budget - len(selected)
            if available <= 0:
                break
            neighbors = _adjacency(remaining)
            vertex = max(neighbors, key=lambda item: (len(neighbors[item]), -item))
            forced = len(neighbors[vertex]) > available
            if not forced:
                leaf = next((adjacent for adjacent in neighbors.values() if len(adjacent) == 1), None)
                if leaf is not None:
                    vertex = next(iter(leaf))
                    forced = True
            if forced:
                selected.add(vertex)
                remaining = _without(remaining, {vertex})
                continue
            matching = _maximal_matching_vertices(remaining)
            if len(matching) // 2 > available:
                break
            need = neighbors[vertex]
            if len(need) <= available:
                stack.append((_without(remaining, need), selected | need))
            selected.add(vertex)
            remaining = _without(remaining, {vertex})
        if not remaining:
            return selected
    return None


def minimum_bounded_evaluation_counts(size: int, edges: Iterable[_Edge]) -> tuple[int, ...]:
    """Solve the robust equal-edge evaluation problem on an arbitrary small graph."""
    if type(size) is not int or size < 1:
        raise ValueError("the number of vertices must be a positive integer")
    pairs = set()
    for u, v in edges:
        if type(u) is not int or type(v) is not int or not 0 <= u < size or not 0 <= v < size or u == v:
            raise ValueError("edges must join two distinct vertex indices")
        pairs.add((min(u, v), max(u, v)))
    graph = tuple(sorted(pairs))

    selected: set[int] = set()
    for component in _edge_components(graph):
        selected.update(_minimum_cover(component))
    return tuple(1 + (vertex in selected) for vertex in range(size))


def _minimum_cover(graph: tuple[_Edge, ...]) -> set[int]:
    best = _maximal_matching_vertices(graph)
    lower, upper = len(best) // 2, len(best)
    while lower < upper:
        middle = (lower + upper) // 2
        candidate = _bounded_cover(graph, middle)
        if candidate is None:
            lower = middle + 1
        else:
            best = candidate
            upper = len(candidate)
    return best



def minimum_rounded_cover_increments(
    increments_twice: Sequence[int],
    demands: Mapping[_Edge, int],
    matching: Iterable[_Edge],
) -> tuple[int, ...]:
    """Round a certified half-integral optimum using an exact tight-edge cover."""
    if not verify_half_integral_cover_budget(increments_twice, demands, matching):
        raise ValueError("increments and matching must certify the half-integral optimum")
    lower = tuple(n // 2 for n in increments_twice)
    tight_edges = [
        (u, v)
        for (u, v), demand in demands.items()
        if increments_twice[u] % 2 and increments_twice[v] % 2
        and increments_twice[u] + increments_twice[v] == 2 * demand
    ]
    cover = _minimum_rounding_cover(tight_edges)
    return tuple(n + (i in cover) for i, n in enumerate(lower))


def _minimum_rounding_cover(edges: Sequence[_Edge]) -> set[int]:
    selected: set[int] = set()
    for component in _edge_components(edges):
        vertices = sorted({vertex for edge in component for vertex in edge})
        positions = {vertex: i for i, vertex in enumerate(vertices)}
        local = ((positions[u], positions[v]) for u, v in component)
        try:
            cover = minimum_bipartite_evaluation_counts(len(vertices), local)
        except _NonBipartiteSupport:
            selected.update(_minimum_cover(component))
        else:
            selected.update(vertex for vertex, count in zip(vertices, cover, strict=True) if count > 1)
    return selected
