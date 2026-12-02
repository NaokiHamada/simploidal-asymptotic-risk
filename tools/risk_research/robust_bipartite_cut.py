"""A minimum-cut reference for robust bipartite edge-profile counts."""

from bisect import bisect_left
from collections import deque
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from fractions import Fraction
from functools import lru_cache
from itertools import accumulate
from math import ceil

from tools.risk_research.finite_marginals import minimum_marginal_allocation
from tools.risk_research.robust_bipartite_evaluation import _left_vertices, minimum_bipartite_evaluation_counts
from tools.risk_research.unrestricted_chart_families import _RiskBlock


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

    def component_source_side(self) -> set[int]:
        """Solve the initial threshold network with separate copies of its terminals."""
        size = len(self.residual)
        if size <= 3:
            return self.source_side()

        components: list[list[int]] = []
        owners = [-1] * size
        for seed in range(2, size):
            if owners[seed] >= 0:
                continue
            group = [seed]
            owners[seed] = len(components)
            for node in group:
                # Each entry is an initial arc or its reverse, so the
                # dictionary keys give the underlying undirected edges.
                for other in self.residual[node]:
                    if other >= 2 and owners[other] < 0:
                        owners[other] = owners[node]
                        group.append(other)
            if len(group) == size - 2:
                return self.source_side()
            components.append(group)

        indices = [0, 1] + [0] * (size - 2)
        for group in components:
            for i, node in enumerate(group, 2):
                indices[node] = i

        terminals: list[tuple[dict[int, int], dict[int, int]]] = [({}, {}) for _ in components]
        for terminal in (0, 1):
            for other, capacity in self.residual[terminal].items():
                # A direct terminal arc is constant across cuts. Keep
                # it in exactly one component, including if prohibitive.
                component = owners[other] if other >= 2 else 0
                terminals[component][terminal][indices[other]] = capacity

        side = {0}
        for group, links in zip(components, terminals, strict=True):
            part = _Cut(len(group) + 2)
            part.residual = [*links, *({indices[v]: capacity for v, capacity in self.residual[u].items()} for u in group)]
            side.update(group[i - 2] for i in part.source_side() if i >= 2)
        return side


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
    requirements = (
        (u, i, v, _required_count(count, first, second, target))
        for u in sorted(left)
        for v, first, second in profiles[u]
        for i, count in enumerate(labels[u])
    )
    return _minimum_threshold_cut(labels, left, requirements)


def _minimum_threshold_cut(
    labels: Sequence[Sequence[int]], left: set[int], requirements: Iterable[tuple[int, int, int, int]]
) -> tuple[int, ...]:
    offsets = list(accumulate((len(counts) - 1 for counts in labels), initial=2))
    network = _Cut(offsets[-1])
    barrier = 1 + sum(counts[-1] - counts[0] for counts in labels)
    _add_threshold_chains(network, labels, offsets[:-1], left, barrier)

    for u, i, v, required in requirements:
        needed = bisect_left(labels[v], required)
        if not needed:
            continue
        consequence = offsets[u] + i if i < len(labels[u]) - 1 else 1
        premise = offsets[v] + needed - 1 if needed < len(labels[v]) else 0
        network.add(premise, consequence, barrier)
    side = network.component_source_side()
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



def minimum_bipartite_chart_block_subtotals(
    coefficients: Sequence[Sequence[Fraction]],
    floors: Sequence[Sequence[int]],
    chart_scales: Sequence[Mapping[int, Fraction]],
    target: Fraction,
    total_cap: int,
) -> tuple[int, ...] | None:
    """Return least capped subtotals for unrestricted, proportional bipartite chart blocks.

    The input blocks already partition the active faces. Each block has a
    strictly positive coefficient direction. Each chart contains at most two
    positive scales indexed by block. Deduct any unused fitting floors from
    the total cap before calling. An infeasible cap returns None.
    """
    if not isinstance(target, Fraction) or target <= 0:
        raise ValueError("target must be a positive fraction")
    if type(total_cap) is not int or total_cap < 0:
        raise ValueError("the total cap must be a nonnegative integer")
    if not floors or len(coefficients) != len(floors):
        raise ValueError("supply one coefficient direction per block")
    blocks = []
    for costs, minima in zip(coefficients, floors, strict=True):
        if (
            not minima or len(costs) != len(minima)
            or any(type(floor) is not int or floor < 1 for floor in minima)
            or any(not isinstance(cost, Fraction) or cost <= 0 for cost in costs)
        ):
            raise ValueError("blocks need positive integer floors and positive fractional coefficients")
        blocks.append(_RiskBlock(tuple(costs), list(minima)))

    links: list[list[_Link]] = [[] for _ in blocks]
    unary = [Fraction(0)] * len(blocks)
    for chart in chart_scales:
        if any(
            type(i) is not int or not 0 <= i < len(blocks) or not isinstance(scale, Fraction) or scale < 0
            for i, scale in chart.items()
        ):
            raise ValueError("charts must map valid block indices to nonnegative fractions")
        support = [(i, scale) for i, scale in chart.items() if scale]
        if len(support) > 2:
            raise ValueError("a chart can use at most two blocks")
        if len(support) == 1:
            i, scale = support[0]
            unary[i] = max(unary[i], scale)
        elif len(support) == 2:
            (i, first), (j, second) = support
            links[i].append((j, first, second))
            links[j].append((i, second, first))
    left = set(_left_vertices([[j for j, _, _ in row] for row in links]))
    minima_totals = [sum(block.floors) for block in blocks]
    slack = total_cap - sum(minima_totals)
    if slack < 0:
        return None
    for i, scale in enumerate(unary):
        if scale:
            minima_totals[i] = blocks[i].budget(target / scale, minima_totals[i] + slack)
    slack = total_cap - sum(minima_totals)
    if slack < 0:
        return None
    caps = [floor + slack for floor in minima_totals]
    return _minimum_block_cut_totals(blocks, links, minima_totals, caps, left, target, total_cap)


def _one_row_chart_block_cover(
    links: Sequence[Sequence[_Link]],
    floors: Sequence[int],
    left: set[int],
    score: Callable[[int, int], Fraction],
    target: Fraction,
) -> tuple[int, ...] | None:
    edges = []
    for i in left:
        for j, a, b in links[i]:
            first, second = a * score(i, floors[i]), b * score(j, floors[j])
            if first + second <= target:
                continue
            if a * score(i, floors[i] + 1) + second > target or first + b * score(j, floors[j] + 1) > target:
                return None
            edges.append((i, j))
    increments = minimum_bipartite_evaluation_counts(len(floors), edges)
    return tuple(floor + count - 1 for floor, count in zip(floors, increments, strict=True))


def _asymmetric_chart_block_cut(
    links: Sequence[Sequence[_Link]],
    floors: Sequence[int],
    caps: Sequence[int],
    left: set[int],
    score: Callable[[int, int], Fraction],
    required: Callable[[int, int, Fraction, Fraction, int], int],
    target: Fraction,
) -> tuple[int, ...] | None:
    levels = [{floor} for floor in floors]
    alternatives = []
    for i in left:
        for j, a, b in links[i]:
            first, second = a * score(i, floors[i]), b * score(j, floors[j])
            if first + second <= target:
                continue
            first_one = a * score(i, floors[i] + 1) + second <= target
            second_one = first + b * score(j, floors[j] + 1) <= target
            if not (first_one or second_one):
                return None
            first_level = floors[i] + 1 if first_one else required(j, i, b, a, floors[j])
            second_level = floors[j] + 1 if second_one else required(i, j, a, b, floors[i])
            if first_level <= caps[i]:
                levels[i].add(first_level)
            if second_level <= caps[j]:
                levels[j].add(second_level)
            alternatives.append((i, first_level, j, second_level))
    labels = [sorted(values) for values in levels]
    requirements = (
        (i, bisect_left(labels[i], first_level) - 1, j, second_level)
        for i, first_level, j, second_level in alternatives
    )
    return _minimum_threshold_cut(labels, left, requirements)


def _minimum_block_cut_totals(
    blocks: Sequence[_RiskBlock],
    links: Sequence[Sequence[_Link]],
    floors: Sequence[int],
    caps: Sequence[int],
    left: set[int],
    target: Fraction,
    total_cap: int,
) -> tuple[int, ...] | None:
    @lru_cache(maxsize=4096)
    def score(i: int, count: int) -> Fraction:
        return blocks[i].score(count)

    def required(i: int, j: int, first: Fraction, second: Fraction, count: int) -> int:
        residual = (target - first * score(i, count)) / second
        if residual <= 0:
            return caps[j] + 1
        return max(floors[j], blocks[j].budget(residual, caps[j]))

    if total_cap == sum(floors):
        if any(a * score(i, floors[i]) + b * score(j, floors[j]) > target for i in left for j, a, b in links[i]):
            return None
        return tuple(floors)

    cover = _one_row_chart_block_cover(links, floors, left, score, target)
    if cover is not None:
        return cover if sum(cover) <= total_cap else None

    cap_scores = {i: score(i, caps[i]) for i, row in enumerate(links) if row}
    if any(
        first * cap_scores[i] + second * cap_scores[j] > target
        for i in left
        for j, first, second in links[i]
    ):
        return None

    asymmetric = _asymmetric_chart_block_cut(links, floors, caps, left, score, required, target)
    if asymmetric is not None:
        return asymmetric if sum(asymmetric) <= total_cap else None

    labels = []
    for i, row in enumerate(links):
        breaks = {floors[i]}
        for j, first, second in row:
            total = floors[i]
            while total < caps[i]:
                need = required(i, j, first, second, total)
                if need == floors[j]:
                    break
                total = required(j, i, second, first, need - 1)
                if total <= caps[i]:
                    breaks.add(total)
        labels.append(sorted(breaks))

    requirements = (
        (i, k, j, required(i, j, first, second, count))
        for i in sorted(left)
        for j, first, second in links[i]
        for k, count in enumerate(labels[i])
    )
    result = _minimum_threshold_cut(labels, left, requirements)
    return result if sum(result) <= total_cap else None



def minimum_proportional_bipartite_chart_counts(
    coefficient_profiles: Sequence[Mapping[int, Fraction]],
    floors: Sequence[int],
    target: Fraction,
    total_cap: int,
) -> tuple[int, ...] | None:
    """Recover proportional blocks and certify the least allocation within the cap.

    Chart probabilities are unrestricted. Each chart must meet the target
    with the returned per-face counts. The recovered chart support graph
    must be bipartite, and each chart may meet at most two recovered blocks.
    """
    if not floors or any(type(floor) is not int or floor < 1 for floor in floors):
        raise ValueError("the floors must be positive integers")
    if not isinstance(target, Fraction) or target <= 0:
        raise ValueError("target must be a positive fraction")
    if type(total_cap) is not int or total_cap < 0:
        raise ValueError("the total cap must be a nonnegative integer")

    columns: list[list[tuple[int, Fraction]]] = [[] for _ in floors]
    for chart, coefficients in enumerate(coefficient_profiles):
        for face, cost in coefficients.items():
            if type(face) is not int or not 0 <= face < len(floors) or not isinstance(cost, Fraction) or cost < 0:
                raise ValueError("profiles must map valid face indices to nonnegative fractions")
            if cost:
                columns[face].append((chart, cost))

    groups: dict[tuple[tuple[int, Fraction], ...], list[tuple[int, Fraction]]] = {}
    unused = 0
    for face, column in enumerate(columns):
        if not column:
            unused += floors[face]
            continue
        pivot = column[0][1]
        direction = tuple((chart, cost / pivot) for chart, cost in column)
        groups.setdefault(direction, []).append((face, pivot))
    if not groups:
        return tuple(floors) if unused <= total_cap else None
    if unused > total_cap:
        return None

    block_faces, block_costs, block_floors = [], [], []
    chart_scales: list[dict[int, Fraction]] = [{} for _ in coefficient_profiles]
    for block, (direction, group) in enumerate(groups.items()):
        block_faces.append([face for face, _ in group])
        block_costs.append([cost for _, cost in group])
        block_floors.append([floors[face] for face, _ in group])
        for chart, scale in direction:
            chart_scales[chart][block] = scale

    subtotals = minimum_bipartite_chart_block_subtotals(block_costs, block_floors, chart_scales, target, total_cap - unused)
    if subtotals is None:
        return None
    counts = list(floors)
    for faces, costs, minima, total in zip(block_faces, block_costs, block_floors, subtotals, strict=True):
        for face, count in zip(faces, minimum_marginal_allocation(costs, minima, total), strict=True):
            counts[face] = count
    return tuple(counts)
