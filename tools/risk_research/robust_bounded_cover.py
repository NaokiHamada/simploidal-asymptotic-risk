"""Bounded exact vertex covers for robust edge-profile budgets."""

from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from fractions import Fraction
from math import ceil, floor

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


def minimum_chart_cell_rounding(
    subtotals: Sequence[Fraction],
    endpoint_risks: Sequence[tuple[Fraction, Fraction]],
    chart_scales: Sequence[Mapping[int, Fraction]],
    target: Fraction,
) -> tuple[int, ...]:
    """Return the least feasible rounding of a supplied real subtotal vector."""
    if not subtotals or any(not isinstance(s, Fraction) or s < 1 for s in subtotals):
        raise ValueError("subtotals must be fractions at least one")
    if not isinstance(target, Fraction) or target <= 0:
        raise ValueError("target must be a positive fraction")
    if len(endpoint_risks) != len(subtotals):
        raise ValueError("supply one risk pair per subtotal")

    lower = [floor(s) for s in subtotals]
    upper = [ceil(s) for s in subtotals]
    real_risks = []
    for s, lo, hi, (first, second) in zip(subtotals, lower, upper, endpoint_risks, strict=True):
        if not isinstance(first, Fraction) or not isinstance(second, Fraction) or not 0 <= second <= first:
            raise ValueError("endpoint risks must be nonnegative, nonincreasing fractions")
        if lo == hi and first != second:
            raise ValueError("an integral subtotal has only one risk")
        real_risks.append(first + (s - lo) * (second - first))

    forced: set[int] = set()
    edges: list[_Edge] = []
    for chart in chart_scales:
        if any(
            type(i) is not int or not 0 <= i < len(subtotals) or not isinstance(a, Fraction) or a < 0
            for i, a in chart.items()
        ):
            raise ValueError("charts must map valid block indices to nonnegative fractions")
        row = [(i, a) for i, a in chart.items() if a]
        if len(row) > 2:
            raise ValueError("a chart can use at most two blocks")
        if sum(a * real_risks[i] for i, a in row) > target:
            raise ValueError("the supplied real subtotals must meet every chart target")
        if sum(a * endpoint_risks[i][0] for i, a in row) <= target:
            continue
        if len(row) == 1:
            forced.add(row[0][0])
            continue
        (i, a), (j, b) = row
        need_i = a * endpoint_risks[i][0] + b * endpoint_risks[j][1] > target
        need_j = a * endpoint_risks[i][1] + b * endpoint_risks[j][0] > target
        if need_i or need_j:
            if need_i:
                forced.add(i)
            if need_j:
                forced.add(j)
        else:
            edges.append((i, j))

    remaining = [(i, j) for i, j in edges if i not in forced and j not in forced]
    forced.update(_minimum_rounding_cover(remaining))
    return tuple(hi if i in forced else lo for i, (lo, hi) in enumerate(zip(lower, upper, strict=True)))



def rounding_single_hit_set(
    size: int, feasible: Callable[[frozenset[int]], bool]
) -> tuple[tuple[int, ...] | None, tuple[int, ...] | None]:
    """Return an exact nontrivial hit set or a minimal feasible exception.

    The evaluator must be monotone and the empty and full subsets must
    respectively be infeasible and feasible. The second item, when
    present, is a feasible set disjoint from every eligible singleton.
    """
    if type(size) is not int or size < 1:
        raise ValueError("the number of rounding choices must be a positive integer")
    all_choices = frozenset(range(size))
    if feasible(frozenset()) or not feasible(all_choices):
        raise ValueError("require an infeasible empty set and a feasible full set")
    eligible = frozenset(i for i in range(size) if feasible(frozenset((i,))))
    witness = all_choices - eligible
    if not feasible(witness):
        return tuple(sorted(eligible)), None
    for i in sorted(witness):
        smaller = witness - {i}
        if feasible(smaller):
            witness = smaller
    return None, tuple(sorted(witness))


def maximal_infeasible_rounding_cut(
    size: int,
    failed: Iterable[int],
    feasible: Callable[[frozenset[int]], bool],
    *,
    charge: Callable[[int], None] | None = None,
) -> tuple[int, ...]:
    """Extend a failed subset and return the complement as a valid hit."""
    if type(size) is not int or size < 1:
        raise ValueError("the number of rounding choices must be a positive integer")
    starting = tuple(failed)
    if any(type(i) is not int or not 0 <= i < size for i in starting):
        raise ValueError("require a valid infeasible subset")
    blocked = frozenset(starting)
    if feasible(blocked):
        raise ValueError("require a valid infeasible subset")
    for i in range(size):
        if i not in blocked:
            if charge is not None:
                charge(len(blocked) + 1)
            larger = blocked | {i}
            if not feasible(larger):
                blocked = larger
    return tuple(i for i in range(size) if i not in blocked)



def _minimum_rounding_hit(
    cuts: Sequence[frozenset[int]], allowance: int, charge: Callable[[int], None]
) -> frozenset[int] | None:
    pending: list[tuple[int, Iterator[frozenset[int]]]] = [(0, iter((frozenset(),)))]
    seen: set[frozenset[int]] = set()
    ordered = sorted(cuts, key=len)
    best = None
    while pending:
        depth, children = pending[-1]
        chosen = next(children, None) if depth <= allowance else None
        if chosen is None:
            pending.pop()
            continue
        charge(1)
        if chosen in seen:
            continue
        seen.add(chosen)
        for cut in ordered:
            charge(len(cut))
            if chosen.isdisjoint(cut):
                if depth < allowance:
                    pending.append((depth + 1, _rounding_hit_children(chosen, cut, charge)))
                break
        else:
            best = chosen
            allowance = depth - 1
    return best


def _rounding_hit_children(
    chosen: frozenset[int], cut: frozenset[int], charge: Callable[[int], None]
) -> Iterator[frozenset[int]]:
    for i in cut:
        charge(len(chosen) + 1)
        yield chosen | {i}
