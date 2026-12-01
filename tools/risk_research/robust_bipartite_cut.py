"""A minimum-cut reference for robust bipartite edge-profile counts."""

from bisect import bisect_left
from collections import deque
from collections.abc import Iterable, Iterator, Mapping, Sequence
from fractions import Fraction
from itertools import accumulate
from math import ceil

from tools.risk_research.robust_bipartite_evaluation import _left_vertices


class _Cut:
    def __init__(self, nodes: int) -> None:
        self.residual: list[dict[int, int]] = [{} for _ in range(nodes)]

    def add(self, first: int, second: int, value: int) -> None:
        if first != second:
            self.residual[first][second] = self.residual[first].get(second, 0) + value
            self.residual[second].setdefault(first, 0)

    def source_side(self) -> set[int]:
        while True:
            parent: dict[int, int] = {0: -1}
            queue = deque([0])
            while queue and 1 not in parent:
                first = queue.popleft()
                for second, capacity in self.residual[first].items():
                    if capacity and second not in parent:
                        parent[second] = first
                        queue.append(second)
            if 1 not in parent:
                return set(parent)
            path = []
            vertex = 1
            while vertex:
                first = parent[vertex]
                path.append((first, vertex))
                vertex = first
            amount = min(self.residual[u][v] for u, v in path)
            for u, v in path:
                self.residual[u][v] -= amount
                self.residual[v][u] += amount


_Link = tuple[int, Fraction, Fraction]


def _required_count(count: int, first: Fraction, second: Fraction, target: Fraction) -> int:
    return ceil(second / (target - first / count))


def _label_interval(
    profiles: Sequence[Sequence[_Link]], minima: Sequence[int], target: Fraction
) -> tuple[list[int], list[int]]:
    floors = [
        max(minimum, max((1 + first // target for _, first, _ in links), default=1))
        for minimum, links in zip(minima, profiles, strict=True)
    ]
    uniform = [
        max(floor, max((ceil((first + second) / target) for _, first, second in links), default=1))
        for floor, links in zip(floors, profiles, strict=True)
    ]
    slack = sum(uniform) - sum(floors)
    caps = [
        min(
            floor + slack,
            max(floor, max((_required_count(floors[u], second, first, target) for u, first, second in links), default=1)),
        )
        for floor, links in zip(floors, profiles, strict=True)
    ]
    return floors, caps


def _plateau_starts(
    low: int, high: int, other_low: int, other_high: int, first: Fraction, second: Fraction, target: Fraction
) -> Iterator[int]:
    count = low
    while count < high:
        required = min(other_high + 1, _required_count(count, first, second, target))
        if required <= other_low:
            return
        residual = target - second / (required - 1)
        if residual <= 0:
            return
        count = max(count + 1, ceil(first / residual))
        if count <= high:
            yield count


def _count_labels(
    profiles: Sequence[Sequence[_Link]], floors: Sequence[int], caps: Sequence[int], target: Fraction
) -> list[list[int]]:
    labels = []
    for u, links in enumerate(profiles):
        breaks = {floors[u]}
        for v, first, second in links:
            for count in _plateau_starts(floors[u], caps[u], floors[v], caps[v], first, second, target):
                breaks.add(count)
        labels.append(sorted(breaks))
    return labels


def _add_threshold_chains(
    network: _Cut, labels: Sequence[Sequence[int]], offsets: Sequence[int], left: set[int], barrier: int
) -> None:
    for v, (counts, start) in enumerate(zip(labels, offsets, strict=True)):
        for i, count in enumerate(counts[1:]):
            node = start + i
            cost = count - counts[i]
            if v in left:
                network.add(node, 1, cost)
                if i:
                    network.add(node, node - 1, barrier)
            else:
                network.add(0, node, cost)
                if i:
                    network.add(node - 1, node, barrier)


def minimum_bipartite_edge_target_counts(size: int, edges: Iterable[tuple[int, int]], target: Fraction) -> tuple[int, ...]:
    """Return minimum-total feasible unit-floor counts for equal-edge profiles."""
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
    half = Fraction(1, 2)
    profiles = [[(u, half, half) for u in sorted(group)] for group in adjacency]
    return _minimum_weighted_cut_counts(profiles, [1] * size, target)


def _minimum_weighted_cut_counts(
    profiles: Sequence[Sequence[_Link]], minima: Sequence[int], target: Fraction
) -> tuple[int, ...]:
    neighbors = [[other for other, _, _ in links] for links in profiles]
    left = set(_left_vertices(neighbors))
    floors, caps = _label_interval(profiles, minima, target)
    labels = _count_labels(profiles, floors, caps, target)
    offsets = list(accumulate((len(counts) - 1 for counts in labels), initial=2))
    network = _Cut(offsets[-1])
    barrier = 1 + sum(counts[-1] - counts[0] for counts in labels)
    _add_threshold_chains(network, labels, offsets[:-1], left, barrier)

    for u in sorted(left):
        for v, first, second in profiles[u]:
            for i, count in enumerate(labels[u]):
                needed = bisect_left(labels[v], _required_count(count, first, second, target))
                if not needed:
                    continue
                consequence = offsets[u] + i if i < len(labels[u]) - 1 else 1
                premise = offsets[v] + needed - 1 if needed < len(labels[v]) else 0
                network.add(premise, consequence, barrier)
    side = network.source_side()
    return tuple(
        counts[sum((node in side) == (v in left) for node in range(offsets[v], offsets[v + 1]))]
        for v, counts in enumerate(labels)
    )


def minimum_weighted_bipartite_target_counts(
    coefficient_profiles: Sequence[Mapping[int, Fraction]], floors: Sequence[int], target: Fraction
) -> tuple[int, ...]:
    """Return exact minimum-total counts for bipartite profiles supported on at most two faces."""
    if not floors or any(type(floor) is not int or floor < 1 for floor in floors):
        raise ValueError("the floors must be positive integers")
    if not isinstance(target, Fraction) or target <= 0:
        raise ValueError("target must be a positive fraction")
    profiles: list[list[_Link]] = [[] for _ in floors]
    minima = list(floors)
    for profile in coefficient_profiles:
        if any(
            type(v) is not int or not 0 <= v < len(floors) or not isinstance(c, Fraction) or c < 0 for v, c in profile.items()
        ):
            raise ValueError("profiles must map valid face indices to nonnegative fractions")
        support = [(v, c) for v, c in profile.items() if c]
        if len(support) > 2:
            raise ValueError("positive coefficients may occur on at most two faces of each profile")
        if len(support) == 1:
            v, cost = support[0]
            minima[v] = max(minima[v], ceil(cost / target))
        elif len(support) == 2:
            (u, first), (v, second) = support
            profiles[u].append((v, first, second))
            profiles[v].append((u, second, first))
    return _minimum_weighted_cut_counts(profiles, minima, target)
