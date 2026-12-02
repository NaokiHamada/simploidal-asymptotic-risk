"""Minimum vertex-cover witnesses for bipartite robust evaluation profiles."""

from collections import deque
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from heapq import heapify, heappop, heappush
from itertools import combinations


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


def bipartite_remainder_vertices(size: int, edges: Iterable[tuple[int, int]]) -> tuple[int, ...]:
    """Return every vertex whose deletion makes the undirected graph bipartite."""
    candidates, _ = _bipartite_remainder_scan(_bipartite_remainder_adjacency(size, edges))
    return candidates


def bipartite_deletion_up_to_two(
    size: int, edges: Sequence[tuple[int, int]], *, work_limit: int = 65_536
) -> tuple[int, ...] | None:
    """Return a smallest deletion set of size at most two, if one exists."""
    if type(size) is not int or size < 0:
        raise ValueError("the number of vertices must be a nonnegative integer")
    if type(work_limit) is not int or work_limit < 0:
        raise ValueError("the work allowance must be a nonnegative integer")
    scan_work = size + 2 * len(edges)
    work = work_limit - scan_work
    if work < 0:
        raise ArithmeticError("the exact two-vertex deletion search exceeds its work limit")
    neighbors = _bipartite_remainder_adjacency(size, edges)
    candidates, odd_cycle = _bipartite_remainder_scan(neighbors)
    if not odd_cycle:
        return ()
    if candidates:
        return candidates[:1]
    # Every cycle that contains one vertex in a degree-two run contains the run.
    end = len(odd_cycle)
    if len(neighbors[odd_cycle[0]]) == 2:
        while end > 1 and len(neighbors[odd_cycle[end - 1]]) == 2:
            end -= 1
    representatives = [
        v for i, v in enumerate(odd_cycle[:end])
        if i == 0 or len(neighbors[v]) != 2 or len(neighbors[odd_cycle[i - 1]]) != 2
    ]
    for first in representatives:
        work -= scan_work
        if work < 0:
            raise ArithmeticError("the exact two-vertex deletion search exceeds its work limit")
        remainder = [() if i == first else tuple(v for v in row if v != first) for i, row in enumerate(neighbors)]
        others, _ = _bipartite_remainder_scan(remainder)
        if others:
            return tuple(sorted((first, others[0])))
    return None


def _bipartite_remainder_adjacency(size: int, edges: Iterable[tuple[int, int]]) -> list[set[int]]:
    if type(size) is not int or size < 0:
        raise ValueError("the number of vertices must be a nonnegative integer")
    neighbors: list[set[int]] = [set() for _ in range(size)]
    for u, v in edges:
        if type(u) is not int or type(v) is not int or not 0 <= u < size or not 0 <= v < size or u == v:
            raise ValueError("edges must join two distinct vertex indices")
        neighbors[u].add(v)
        neighbors[v].add(u)
    return neighbors


def _bipartite_remainder_scan(neighbors: Sequence[Iterable[int]]) -> tuple[tuple[int, ...], tuple[int, ...]]:
    size = len(neighbors)
    parent, depth = [-1] * size, [-1] * size
    order: list[int] = []
    across = [[0] * size, [0] * size]
    ending_at_parent = [[0] * size, [0] * size]
    odd_at_ancestor = [0] * size
    shortest_odd: tuple[int, int, int] | None = None
    for seed in range(size):
        if depth[seed] < 0:
            cycle = _count_fundamental_cycles(
                neighbors, seed, parent, depth, order, across, ending_at_parent, odd_at_ancestor
            )
            if cycle is not None and (shortest_odd is None or cycle[0] < shortest_odd[0]):
                shortest_odd = cycle
    total_odd = sum(odd_at_ancestor)
    mixed_children = [False] * size
    for child in reversed(order):
        vertex = parent[child]
        if vertex < 0:
            continue
        even = across[0][child] - ending_at_parent[0][child]
        odd = across[1][child] - ending_at_parent[1][child]
        if even and odd:
            mixed_children[vertex] = True
        across[0][vertex] += across[0][child]
        across[1][vertex] += across[1][child]
    candidates = tuple(
        vertex
        for vertex in range(size)
        if not mixed_children[vertex] and across[1][vertex] + odd_at_ancestor[vertex] == total_odd
    )
    if shortest_odd is None:
        return candidates, ()
    _, ancestor, vertex = shortest_odd
    cycle_vertices = [vertex]
    while vertex != ancestor:
        vertex = parent[vertex]
        cycle_vertices.append(vertex)
    return candidates, tuple(cycle_vertices)


def _count_fundamental_cycles(
    neighbors: Sequence[Iterable[int]],
    seed: int,
    parent: list[int],
    depth: list[int],
    order: list[int],
    across: list[list[int]],
    ending_at_parent: list[list[int]],
    odd_at_ancestor: list[int],
) -> tuple[int, int, int] | None:
    depth[seed] = 0
    order.append(seed)
    stack = [(seed, iter(neighbors[seed]))]
    shortest_odd: tuple[int, int, int] | None = None
    while stack:
        vertex, adjacent = stack[-1]
        other = next(adjacent, None)
        if other is None:
            stack.pop()
        elif depth[other] < 0:
            parent[other] = vertex
            depth[other] = len(stack)
            order.append(other)
            stack.append((other, iter(neighbors[other])))
        elif other != parent[vertex] and depth[other] < depth[vertex]:
            length = depth[vertex] - depth[other] + 1
            parity = length % 2
            across[parity][vertex] += 1
            across[parity][other] -= 1
            first_child = stack[depth[other] + 1][0]
            ending_at_parent[parity][first_child] += 1
            odd_at_ancestor[other] += parity
            if parity and (shortest_odd is None or length < shortest_odd[0]):
                shortest_odd = length, other, vertex
    return shortest_odd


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


def _matching_cover(
    left: Sequence[int],
    neighbors: Sequence[Sequence[int]],
    mate: list[int],
    charge: Callable[[int], None] | None = None,
) -> set[int]:
    """Augment vertex-disjoint shortest paths in batches, then extract a cover."""
    batch_work = len(neighbors) + sum(map(len, neighbors)) if charge is not None else 0
    while True:
        if charge is not None:
            charge(batch_work)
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


def minimum_vertex_cover_with_bipartite_remainder(
    size: int,
    edges: Iterable[tuple[int, int]],
    removed: Sequence[int],
    *,
    work_limit: int = 65_536,
) -> tuple[int, ...]:
    """Find a minimum vertex cover given a set whose removal leaves a bipartite graph."""
    if type(size) is not int or size < 0:
        raise ValueError("the number of vertices must be a nonnegative integer")
    if type(work_limit) is not int or work_limit < 0:
        raise ValueError("the work allowance must be a nonnegative integer")
    message = "the exact bipartite remainder cover exceeds its work limit"
    work = work_limit - size - len(removed)
    if work < 0:
        raise ArithmeticError(message)
    if any(type(vertex) is not int or not 0 <= vertex < size for vertex in removed):
        raise ValueError("removed vertices must belong to the graph")
    roots = set(removed)
    across: list[set[int]] = [set() for _ in range(size)]
    remainder: list[set[int]] = [set() for _ in range(size)]
    inside: set[tuple[int, int]] = set()
    for u, v in edges:
        work -= 1
        if work < 0:
            raise ArithmeticError(message)
        if type(u) is not int or type(v) is not int or not 0 <= u < size or not 0 <= v < size or u == v:
            raise ValueError("edges must join two distinct vertex indices")
        if u in roots and v in roots:
            inside.add((min(u, v), max(u, v)))
        elif u in roots:
            across[u].add(v)
        elif v in roots:
            across[v].add(u)
        else:
            remainder[u].add(v)
            remainder[v].add(u)
    if size == 0:
        return ()
    active = sorted({vertex for edge in inside for vertex in edge} | {v for v in roots if across[v]})
    if len(active) >= work.bit_length():
        raise ArithmeticError(message)
    degree_sum = sum(map(len, remainder))
    trial_work = 4 * size + len(inside) + sum(map(len, across)) + degree_sum
    if (1 << len(active)) * trial_work > work:
        raise ArithmeticError(message)
    left = _left_vertices([tuple(row) for row in remainder])

    def charge(units: int) -> None:
        nonlocal work
        work -= units
        if work < 0:
            raise ArithmeticError(message)

    best = set(range(size))
    for count in range(len(active) + 1):
        for chosen in combinations(active, count):
            charge(trial_work)
            fixed = set(chosen)
            if any(u not in fixed and v not in fixed for u, v in inside):
                continue
            fixed.update(vertex for root in active if root not in fixed for vertex in across[root])
            if len(fixed) >= len(best):
                continue
            subgraph = [() if u in fixed else tuple(v for v in row if v not in fixed) for u, row in enumerate(remainder)]
            cover = _matching_cover(left, subgraph, [-1] * size, charge)
            candidate = fixed | cover
            if len(candidate) < len(best):
                best = candidate
    return tuple(sorted(best))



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

def _adjacency(edges: Sequence[tuple[int, int]]) -> dict[int, set[int]]:
    neighbors: dict[int, set[int]] = {}
    for u, v in edges:
        neighbors.setdefault(u, set()).add(v)
        neighbors.setdefault(v, set()).add(u)
    return neighbors


def _edge_components(edges: Sequence[tuple[int, int]]) -> Iterator[tuple[tuple[int, int], ...]]:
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


def minimum_half_integral_row_cover(
    size: int, demands: Mapping[tuple[int, int], int], *, work_limit: int = 65_536
) -> tuple[tuple[int, ...], tuple[tuple[int, int], ...]]:
    """Return doubled half-integral increments and a matching certificate.

    Complete the bipartite double with zero-weight edges and solve an
    integer assignment problem. The work allowance is independent of the
    magnitudes of the edge demands. Exhausting it raises ArithmeticError.
    """
    if type(size) is not int or size < 1:
        raise ValueError("the number of vertices must be a positive integer")
    if type(work_limit) is not int or work_limit < 0:
        raise ValueError("the work allowance must be a nonnegative integer")
    if size + 2 * len(demands) > work_limit:
        raise ArithmeticError("the exact doubled assignment exceeds its work limit")
    positive: list[tuple[int, int]] = []
    for (u, v), demand in demands.items():
        if type(u) is not int or type(v) is not int or not 0 <= u < v < size:
            raise ValueError("demands must join ascending distinct vertex indices")
        if type(demand) is not int or demand < 0:
            raise ValueError("edge demands must be nonnegative integers")
        if demand:
            positive.append((u, v))
    if not positive:
        return (0,) * size, ()

    increments_twice = [0] * size
    matching: list[tuple[int, int]] = []
    work = size + 2 * len(demands)
    for component in _edge_components(positive):
        active = sorted({vertex for edge in component for vertex in edge})
        width = len(active)
        tree = len(component) == width - 1
        work += 8 * width if tree else width * (width + 1)**2
        if work > work_limit:
            raise ArithmeticError("the exact doubled assignment exceeds its work limit")
        if tree:
            integer, edges = _tree_row_cover_certificate(component, demands, active[0])
            for vertex, value in integer.items():
                increments_twice[vertex] = 2 * value
        else:
            largest = max(demands[edge] for edge in component)
            labels, edges = _doubled_assignment_certificate(active, demands, largest)
            for vertex, value in zip(active, labels, strict=True):
                increments_twice[vertex] = value
        matching.extend(edges)
    result, certificate = tuple(increments_twice), tuple(matching)
    assert verify_half_integral_cover_budget(result, demands, certificate)
    return result, certificate


def _tree_row_cover_certificate(
    component: Sequence[tuple[int, int]], demands: Mapping[tuple[int, int], int], root: int
) -> tuple[dict[int, int], tuple[tuple[int, int], ...]]:
    neighbors = _adjacency(component)
    parent = {root: -1}
    order = [root]
    for vertex in order:
        for child in neighbors[vertex]:
            if child != parent[vertex]:
                parent[child] = vertex
                order.append(child)
    counts: dict[int, int] = {}
    choices: dict[int, int] = {}
    for vertex in reversed(order):
        best = 0
        for child in neighbors[vertex]:
            if child == parent[vertex]:
                continue
            edge = (min(vertex, child), max(vertex, child))
            increase = demands[edge] - counts[child]
            if increase > best:
                best = increase
                choices[vertex] = child
        counts[vertex] = best

    matching: list[tuple[int, int]] = []
    blocked: set[int] = set()
    for vertex in order:
        if vertex not in blocked and vertex in choices:
            child = choices[vertex]
            blocked.add(child)
            matching.extend(((vertex, child), (child, vertex)))
    return counts, tuple(matching)


def _doubled_assignment_certificate(
    active: Sequence[int], demands: Mapping[tuple[int, int], int], largest: int
) -> tuple[tuple[int, ...], tuple[tuple[int, int], ...]]:
    width = len(active)

    def weight(row: int, column: int) -> int:
        i, j = active[row - 1], active[column - 1]
        return demands.get((min(i, j), max(i, j)), 0)

    left, right, mate = _minimum_doubled_assignment(width, lambda row, column: largest - weight(row, column))
    increments_twice = tuple(largest - left[i] - right[i] for i in range(1, width + 1))
    matching = tuple(
        (active[row - 1], active[column - 1])
        for column, row in enumerate(mate[1:], start=1)
        if weight(row, column)
    )
    return increments_twice, matching


def _minimum_doubled_assignment(
    width: int, cost: Callable[[int, int], int]
) -> tuple[list[int], list[int], list[int]]:
    # The dummy column is the unmatched root of each augmenting search.
    left, right, mate = [0] * (width + 1), [0] * (width + 1), [0] * (width + 1)
    for root in range(1, width + 1):
        mate[0] = root
        predecessor = [0] * (width + 1)
        slack: list[int | None] = [None] * (width + 1)
        reached = [False] * (width + 1)
        column = 0
        while mate[column]:
            reached[column] = True
            row = mate[column]
            delta = None
            next_column = 0
            for j in range(1, width + 1):
                if reached[j]:
                    continue
                reduced = cost(row, j) - left[row] - right[j]
                value = slack[j]
                if value is None or reduced < value:
                    value = slack[j] = reduced
                    predecessor[j] = column
                if delta is None or value < delta:
                    delta, next_column = value, j
            assert delta is not None
            for j, value in enumerate(slack):
                if reached[j]:
                    left[mate[j]] += delta
                    right[j] -= delta
                elif value is not None:
                    slack[j] = value - delta
            column = next_column
        while column:
            previous = predecessor[column]
            mate[column] = mate[previous]
            column = previous
    return left, right, mate


def peel_chart_demand_leaves(
    size: int, demands: Mapping[tuple[int, int], int], *, work_limit: int = 65_536
) -> tuple[dict[tuple[int, int], int], tuple[int, ...]]:
    """Return the remaining positive demands and the row shifts for restoring the cover."""
    if type(size) is not int or size < 1:
        raise ValueError("the number of vertices must be a positive integer")
    if type(work_limit) is not int or work_limit < 0:
        raise ValueError("the work allowance must be a nonnegative integer")
    message = "the chart leaf reduction exceeds its work limit"
    work = work_limit - size - 2 * len(demands)
    if work < 0:
        raise ArithmeticError(message)
    generations: dict[tuple[int, int], int] = {}
    for (i, j), demand in demands.items():
        if type(i) is not int or type(j) is not int or not 0 <= i < j < size:
            raise ValueError("demands must join ascending distinct vertex indices")
        if type(demand) is not int or demand < 0:
            raise ValueError("edge demands must be nonnegative integers")
        if demand:
            generations[i, j] = 0

    neighbors = _adjacency(tuple(generations))
    shifts = [0] * size
    alarms: list[list[tuple[int, tuple[int, int], int]]] = [[] for _ in range(size)]
    for edge in generations:
        threshold = (demands[edge] + 1) // 2
        for vertex in edge:
            alarms[vertex].append((threshold, edge, 0))
    for heap in alarms:
        heapify(heap)

    pending: deque[int] = deque()
    batches: dict[int, int] = {}

    def register_leaf(leaf: int) -> None:
        parent = next(iter(neighbors[leaf]))
        edge = (min(parent, leaf), max(parent, leaf))
        residual = demands[edge] - shifts[parent] - shifts[leaf]
        if parent not in batches:
            pending.append(parent)
        batches[parent] = max(batches.get(parent, 0), residual)

    for vertex, adjacent in neighbors.items():
        if len(adjacent) == 1:
            register_leaf(vertex)

    while pending:
        parent = pending.popleft()
        amount = batches.pop(parent)
        # Only an isolated edge can lose its leaf by a shift at the leaf.
        if not neighbors[parent]:
            continue
        work -= 1
        if work < 0:
            raise ArithmeticError(message)
        shifts[parent] += amount
        exposed: list[int] = []
        heap = alarms[parent]
        while heap and heap[0][0] <= shifts[parent]:
            work -= 1
            if work < 0:
                raise ArithmeticError(message)
            _, edge, generation = heappop(heap)
            if generations.get(edge) != generation:
                continue
            i, j = edge
            residual = demands[edge] - shifts[i] - shifts[j]
            if residual > 0:
                work -= 2
                if work < 0:
                    raise ArithmeticError(message)
                generations[edge] = generation + 1
                step = (residual + 1) // 2
                for vertex in edge:
                    heappush(alarms[vertex], (shifts[vertex] + step, edge, generation + 1))
                continue
            del generations[edge]
            neighbors[i].remove(j)
            neighbors[j].remove(i)
            for vertex in edge:
                if len(neighbors[vertex]) == 1:
                    exposed.append(vertex)
        for leaf in exposed:
            if len(neighbors[leaf]) == 1:
                register_leaf(leaf)

    remaining = {(i, j): demands[i, j] - shifts[i] - shifts[j] for i, j in generations}
    return remaining, tuple(shifts)


def minimum_cycle_row_cover(demands: Sequence[int], *, work_limit: int = 65_536) -> tuple[int, ...]:
    """Minimize integer counts on a cycle with consecutive pair demands.

    Entry i constrains the sum of vertices i and i+1, with the last
    edge wrapping to the first vertex. Exhausting the work allowance
    raises ArithmeticError.
    """
    width = len(demands)
    if width < 3:
        raise ValueError("a simple cycle needs at least three demands")
    if type(work_limit) is not int or work_limit < 0:
        raise ValueError("the work allowance must be a nonnegative integer")
    if width > work_limit:
        raise ArithmeticError("the exact cycle cover exceeds its work limit")
    weights = tuple(demands)
    if any(type(demand) is not int or demand < 0 for demand in weights):
        raise ValueError("cycle demands must be nonnegative integers")

    search_work = 8 if width % 2 else 16
    if width * search_work > work_limit:
        raise ArithmeticError("the exact cycle cover exceeds its work limit")
    if width % 2:
        return _odd_cycle_row_cover(weights)
    return _even_cycle_row_cover(weights)


def _cycle_path_cover(weights: tuple[int, ...], first: int) -> list[int]:
    width = len(weights)
    floors = [first, max(0, weights[0] - first), *([0] * (width - 3)), max(0, weights[-1] - first)]
    counts = floors.copy()
    child = 0
    for i in range(width - 2, 0, -1):
        child = max(0, weights[i] - floors[i] - floors[i + 1] - child)
        counts[i] += child
    return counts


def _odd_cycle_row_cover(weights: tuple[int, ...]) -> tuple[int, ...]:
    tight_twice = [sum(weight if i % 2 == 0 else -weight for i, weight in enumerate(weights))]
    for weight in weights[:-1]:
        tight_twice.append(2 * weight - tight_twice[-1])
    root = min(range(len(weights)), key=tight_twice.__getitem__)
    if tight_twice[root] < 0:
        cycle = weights[root:] + weights[:root]
        counts = _cycle_path_cover(cycle, 0)
        return tuple(counts[(i - root) % len(weights)] for i in range(len(weights)))
    return tuple(value // 2 + (value % 2 if i % 2 == 0 else 0) for i, value in enumerate(tight_twice))


def _maximum_path_matching(weights: tuple[int, ...]) -> tuple[int, list[int]]:
    prefix = [0, 0]
    for weight in weights:
        prefix.append(max(prefix[-1], prefix[-2] + weight))
    selected: list[int] = []
    end = len(weights)
    while end > 0:
        if prefix[end + 1] > prefix[end]:
            selected.append(end - 1)
            end -= 2
        else:
            end -= 1
    return prefix[-1], selected


def _even_cycle_row_cover(weights: tuple[int, ...]) -> tuple[int, ...]:
    width = len(weights)
    skip_last, selected = _maximum_path_matching(weights[:-1])
    take_last, inside = _maximum_path_matching(weights[1:-2])
    if take_last + weights[-1] > skip_last:
        selected = [width - 1, *(i + 1 for i in inside)]

    if 2 * len(selected) < width:
        covered = {vertex for edge in selected for vertex in (edge, (edge + 1) % width)}
        root = next(i for i in range(width) if i not in covered)
        counts = _cycle_path_cover(weights[root:] + weights[:root], 0)
    else:
        root = selected[0] % 2
        cycle = weights[root:] + weights[:root]
        matched, other = cycle[::2], cycle[1::2]
        size = width // 2
        first = [0] * size
        for i in range(2 * size):
            j = i % size
            first[(j + 1) % size] = max(0, first[j] + other[j] - matched[j])
        counts = [value for a, x in zip(matched, first, strict=True) for value in (x, a - x)]
    return tuple(counts[(i - root) % width] for i in range(width))


def cycle_attachment_cost(
    demands: Sequence[int], *, work_limit: int = 65_536
) -> tuple[int, int, int]:
    """Return the exact conditional integer cost of a cycle attached at vertex zero.

    If the result is (base, first_end, second_end), the least total on the
    other vertices at root count t is base + max(0, first_end - t)
    + max(0, second_end - t). Demands follow the cycle in vertex order.
    """
    width = len(demands)
    if width < 3:
        raise ValueError("a simple cycle needs at least three demands")
    if type(work_limit) is not int or work_limit < 0:
        raise ValueError("the work allowance must be a nonnegative integer")
    if 24 * width > work_limit:
        raise ArithmeticError("the exact cycle attachment exceeds its work limit")
    weights = tuple(demands)
    if any(type(demand) is not int or demand < 0 for demand in weights):
        raise ValueError("cycle demands must be nonnegative integers")

    base = _maximum_path_matching(weights[1:-1])[0]
    one = max(
        weights[0] + _maximum_path_matching(weights[2:-1])[0],
        weights[-1] + _maximum_path_matching(weights[1:-2])[0],
    )
    two = weights[0] + weights[-1] + _maximum_path_matching(weights[2:-2])[0]
    second_end = max(0, one - base, (two - base + 1) // 2)
    first_end = max(base, one, two) - base - second_end
    return base, first_end, second_end


def minimum_cactus_cover_from_blocks(
    size: int,
    demands: Mapping[tuple[int, int], int],
    blocks: Sequence[Sequence[int]],
    *,
    work_limit: int = 65_536,
) -> tuple[int, ...]:
    """Find exact counts given the rooted blocks of a cactus graph.

    List each bridge or cycle in vertex order starting at its attachment.
    List a block before any blocks attached at its new vertices. A new
    component may start at any vertex. The demands must cover precisely
    the listed bridge and cycle edges.
    """
    if type(size) is not int or size < 1:
        raise ValueError("the number of vertices must be a positive integer")
    if type(work_limit) is not int or work_limit < 0:
        raise ValueError("the work allowance must be a nonnegative integer")
    if size + len(blocks) + len(demands) > work_limit:
        raise ArithmeticError("the exact cactus cover exceeds its work limit")

    if any(type(i) is not int or type(j) is not int or not 0 <= i < j < size for i, j in demands):
        raise ValueError("demands must join ascending distinct vertex indices")
    seen: set[int] = set()
    covered: set[tuple[int, int]] = set()
    entries: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
    remaining = work_limit - size - len(demands)
    for block in blocks:
        width = len(block)
        remaining -= 32 * width
        if remaining < 0:
            raise ArithmeticError("the exact cactus cover exceeds its work limit")
        order = tuple(block)
        if width < 2 or any(type(vertex) is not int or not 0 <= vertex < size for vertex in order):
            raise ValueError("each block needs at least two valid vertex indices")
        if len(set(order)) != width or any(vertex in seen for vertex in order[1:]):
            raise ValueError("a rooted block can share only its first vertex with preceding blocks")
        seen.update(order)
        path_end = order[1:] if width == 2 else (*order[1:], order[0])
        edges = tuple((min(i, j), max(i, j)) for i, j in zip(order[:len(path_end)], path_end, strict=True))
        if any(edge in covered or edge not in demands for edge in edges):
            raise ValueError("each block edge must have exactly one supplied demand")
        values = tuple(demands[edge] for edge in edges)
        if any(type(demand) is not int or demand < 0 for demand in values):
            raise ValueError("edge demands must be nonnegative integers")
        covered.update(edges)
        entries.append((order, values))
    if len(covered) != len(demands):
        raise ValueError("the block order must cover every supplied demand")

    floors = [0] * size
    reduced: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
    for order, weights in reversed(entries):
        adjusted: tuple[int, ...]
        root = order[0]
        if len(order) == 2:
            adjusted = (max(0, weights[0] - floors[order[1]]),)
            end = adjusted[0]
        else:
            local_floor = (0, *(floors[i] for i in order[1:]))
            adjusted = tuple(
                max(0, demand - local_floor[i] - local_floor[(i + 1) % len(order)])
                for i, demand in enumerate(weights)
            )
            _, _, end = cycle_attachment_cost(adjusted, work_limit=24 * len(order))
        floors[root] = max(floors[root], end)
        reduced.append((order, adjusted))

    counts = floors.copy()
    for order, weights in reversed(reduced):
        root = order[0]
        if len(order) == 2:
            counts[order[1]] += max(0, weights[0] - counts[root])
        else:
            above = _cycle_path_cover(weights, counts[root])
            for i, value in zip(order[1:], above[1:], strict=True):
                counts[i] += value
    return tuple(counts)


def minimum_theta_row_cover(
    paths: Sequence[Sequence[int]], *, work_limit: int = 65_536
) -> tuple[int, int, tuple[tuple[int, ...], ...]]:
    """Find an exact integer cover for paths with two common endpoints.

    Each input is the sequence of edge demands from the left endpoint to
    the right endpoint. The interiors of the paths must be disjoint.
    Return both endpoint counts and the interior counts of each path.
    """
    if type(work_limit) is not int or work_limit < 0:
        raise ValueError("the work allowance must be a nonnegative integer")
    if not paths:
        raise ValueError("supply at least one path")
    if len(paths) > work_limit:
        raise ArithmeticError("the exact shared-path cover exceeds its work limit")
    edges = sum(map(len, paths))
    if len(paths) + 16 * edges > work_limit:
        raise ArithmeticError("the exact shared-path cover exceeds its work limit")
    weights = tuple(tuple(path) for path in paths)
    if any(not path for path in weights):
        raise ValueError("each path needs at least one edge")
    if any(type(demand) is not int or demand < 0 for path in weights for demand in path):
        raise ValueError("edge demands must be nonnegative integers")

    lower, upper = 0, max(path[0] for path in weights)
    breakpoint_steps = (2 * len(paths) + 1).bit_length() + 5
    steps = min(upper.bit_length(), breakpoint_steps)
    if len(paths) + 16 * edges + 6 * len(paths) * (1 + 2 * steps) > work_limit:
        raise ArithmeticError("the exact shared-path cover exceeds its work limit")
    direct = max((path[0] for path in weights if len(path) == 1), default=0)
    profiles = tuple(_theta_path_terms(path) for path in weights if len(path) > 1)

    def minimum(left: int) -> tuple[int, int]:
        right = max(0, direct - left)
        total = left
        for profile in profiles:
            without_right, with_right = _theta_path_hinges(profile, left)
            total += without_right
            right = max(right, with_right - without_right)
        return total + right, right

    if breakpoint_steps < upper.bit_length():
        left = _theta_breakpoint_minimum(profiles, direct, upper, minimum)
    else:
        while lower < upper:
            middle = (lower + upper) // 2
            if minimum(middle)[0] <= minimum(middle + 1)[0]:
                upper = middle
            else:
                lower = middle + 1
        left = lower
    _, right = minimum(left)
    interiors = tuple(_theta_path_interior(path, left, right) for path in weights)
    return left, right, interiors


def _theta_path_hinges(profile: tuple[int, int, int, int | None], left: int) -> tuple[int, int]:
    constant, a, b, both = profile
    return max(constant, a - left), b if both is None else max(b, both - left)


def _theta_breakpoint_minimum(
    profiles: Sequence[tuple[int, int, int, int | None]],
    direct: int,
    upper: int,
    minimum: Callable[[int], tuple[int, int]],
) -> int:
    knots = [0, upper]
    for constant, a, b, both in profiles:
        if 0 < a - constant < upper:
            knots.append(a - constant)
        if both is not None and 0 < both - b < upper:
            knots.append(both - b)
    order = sorted(knots)
    low, high = 0, len(order) - 1
    while low < high:
        middle = (low + high) // 2
        left = order[middle]
        if minimum(left)[0] <= minimum(left + 1)[0]:
            high = middle
        else:
            low = middle + 1
    if low == 0:
        return 0

    start, stop = order[low - 1], order[low]
    # Each threshold is affine on this interval. For each slope, only
    # its largest value at the start can contribute to the envelope.
    heights = {0: 0, -1: direct - start}
    for profile in profiles:
        base, shifted = _theta_path_hinges(profile, start)
        next_base, next_shifted = _theta_path_hinges(profile, start + 1)
        height = shifted - base
        slope = next_shifted - next_base - height
        heights[slope] = max(height, heights.get(slope, height))
    candidates = {start, stop}
    for (slope_a, height_a), (slope_b, height_b) in combinations(heights.items(), 2):
        cross = (height_b - height_a) // (slope_a - slope_b)
        candidates.update(start + offset for offset in (cross, cross + 1) if 0 < offset < stop - start)
    return min(candidates, key=lambda left: (minimum(left)[0], left))


def _theta_path_terms(weights: tuple[int, ...]) -> tuple[int, int, int, int | None]:
    if len(weights) == 2:
        return 0, weights[0], weights[1], None
    return (
        _maximum_path_matching(weights[1:-1])[0],
        weights[0] + _maximum_path_matching(weights[2:-1])[0],
        weights[-1] + _maximum_path_matching(weights[1:-2])[0],
        weights[0] + weights[-1] + _maximum_path_matching(weights[2:-2])[0],
    )


def _theta_path_interior(weights: tuple[int, ...], left: int, right: int) -> tuple[int, ...]:
    if len(weights) == 1:
        return ()
    first, last = max(0, weights[0] - left), max(0, weights[-1] - right)
    if len(weights) == 2:
        return (max(first, last),)
    adjusted = (first, *weights[1:-1], last)
    return tuple(_cycle_path_cover(adjusted, 0)[1:])


def minimum_row_cover_with_forest_without_root(
    size: int, demands: Mapping[tuple[int, int], int], root: int, *, work_limit: int = 65_536
) -> tuple[int, ...]:
    """Find an exact integer cover when deleting the specified root leaves a forest.

    Edges with zero demand can be omitted when determining the forest.
    A search over the root's count needs only linear work per evaluation.
    """
    message = "the exact root-and-forest cover exceeds its work limit"
    neighbors, incident = _demands_without_root(size, demands, root, work_limit, message)
    upper = max(incident)
    if 3 * size + 4 * len(demands) + 3 * size * (1 + 2 * upper.bit_length()) > work_limit:
        raise ArithmeticError(message)
    forest = _ordered_forest_edges(neighbors, root)

    def evaluate(count: int) -> list[int]:
        counts = [max(0, demand - count) for demand in incident]
        counts[root] = count
        for parent, child, demand in forest:
            counts[parent] = max(counts[parent], demand - counts[child])
        return counts

    return _minimum_root_counts(upper, evaluate)


def minimum_row_cover_with_bipartite_remainder(
    size: int, demands: Mapping[tuple[int, int], int], root: int, *, work_limit: int = 65_536
) -> tuple[int, ...]:
    """Find an exact integer cover when deleting the specified root leaves a bipartite graph."""
    message = "the exact root-and-bipartite cover exceeds its work limit"
    neighbors, incident = _demands_without_root(size, demands, root, work_limit, message)
    left = set(_left_vertices([[vertex for vertex, _ in row] for row in neighbors]))
    edges = [(u, v, demand) for u, row in enumerate(neighbors) for v, demand in row if u < v]
    positive = [(u, v) for u, v, _ in edges]
    matching_work = _row_cover_assignment_work(size, len(edges), positive)
    upper = max(incident)
    evaluations = 1 + 2 * upper.bit_length()
    evaluation_overhead = 3 * size + len(edges)
    # Use the unreduced graph to choose a cheap rounding path. The search
    # itself can remove edges after subtracting the root floors.
    search_work = evaluations * (evaluation_overhead + matching_work)
    positive.extend((min(i, root), max(i, root)) for i, demand in enumerate(incident) if demand)
    whole_matching_work = _row_cover_assignment_work(size, len(demands), positive)
    rounding_work = 3 * size + whole_matching_work
    remaining_work = work_limit - 3 * size - 4 * len(demands)
    if rounding_work <= remaining_work and rounding_work < search_work:
        doubled, _ = minimum_half_integral_row_cover(size, demands, work_limit=whole_matching_work)
        odd_left = sum(value % 2 for i, value in enumerate(doubled) if i != root and i in left)
        odd_right = sum(value % 2 for i, value in enumerate(doubled) if i != root and i not in left)
        raise_left = odd_left <= odd_right
        return tuple((value + (i == root or (i in left) == raise_left)) // 2 for i, value in enumerate(doubled))

    def evaluate(count: int) -> list[int]:
        nonlocal remaining_work
        if evaluation_overhead > remaining_work:
            raise ArithmeticError(message)
        remaining_work -= evaluation_overhead
        floors = [max(0, demand - count) for demand in incident]
        residual = {(u, v): reduced for u, v, demand in edges if (reduced := demand - floors[u] - floors[v]) > 0}
        residual_work = _row_cover_assignment_work(size, len(residual), tuple(residual))
        if residual_work > remaining_work:
            raise ArithmeticError(message)
        remaining_work -= residual_work
        doubled, _ = minimum_half_integral_row_cover(size, residual, work_limit=residual_work)
        # Round one side up and the other down. Both choices are
        # feasible and their average objective is the real minimum.
        counts = [
            floor + (value + (i in left)) // 2
            for i, (floor, value) in enumerate(zip(floors, doubled, strict=True))
        ]
        counts[root] = count
        return counts

    return _minimum_root_counts(upper, evaluate)


def _row_cover_assignment_work(size: int, terms: int, positive: Sequence[tuple[int, int]]) -> int:
    work = size + 2 * terms
    for component in _edge_components(positive):
        width = len({vertex for edge in component for vertex in edge})
        work += 8 * width if len(component) == width - 1 else width * (width + 1) ** 2
    return work


def _demands_without_root(
    size: int, demands: Mapping[tuple[int, int], int], root: int, work_limit: int, message: str
) -> tuple[list[list[tuple[int, int]]], list[int]]:
    if type(size) is not int or size < 1 or type(root) is not int or not 0 <= root < size:
        raise ValueError("the root must be a vertex in a nonempty graph")
    if type(work_limit) is not int or work_limit < 0:
        raise ValueError("the work allowance must be a nonnegative integer")
    if 3 * size + 4 * len(demands) > work_limit:
        raise ArithmeticError(message)
    neighbors: list[list[tuple[int, int]]] = [[] for _ in range(size)]
    incident = [0] * size
    for (u, v), demand in demands.items():
        if type(u) is not int or type(v) is not int or not 0 <= u < v < size:
            raise ValueError("demands must join ascending distinct vertex indices")
        if type(demand) is not int or demand < 0:
            raise ValueError("edge demands must be nonnegative integers")
        if not demand:
            continue
        if root in (u, v):
            incident[v if u == root else u] = demand
        else:
            neighbors[u].append((v, demand))
            neighbors[v].append((u, demand))
    return neighbors, incident


def _minimum_root_counts(upper: int, evaluate: Callable[[int], list[int]]) -> tuple[int, ...]:
    lower = 0
    while lower < upper:
        middle = (lower + upper) // 2
        if sum(evaluate(middle)) <= sum(evaluate(middle + 1)):
            upper = middle
        else:
            lower = middle + 1
    return tuple(evaluate(lower))


def _ordered_forest_edges(
    neighbors: Sequence[Sequence[tuple[int, int]]], root: int
) -> list[tuple[int, int, int]]:
    parent = [-2] * len(neighbors)
    parent[root] = -1
    forest: list[tuple[int, int, int]] = []
    for seed in range(len(neighbors)):
        if parent[seed] != -2:
            continue
        parent[seed] = -1
        order = [seed]
        for vertex in order:
            for child, demand in neighbors[vertex]:
                if child == parent[vertex]:
                    continue
                if parent[child] != -2:
                    raise ValueError("positive-demand edges must form a forest without the root")
                parent[child] = vertex
                forest.append((vertex, child, demand))
                order.append(child)
    forest.reverse()
    return forest
