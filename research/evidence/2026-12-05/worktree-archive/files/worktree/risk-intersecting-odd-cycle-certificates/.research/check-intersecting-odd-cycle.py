from collections import deque
from itertools import combinations, product


def find_odd_cycle(neighbors, deleted, order):
    depth = {}
    parent = {}
    for seed in order:
        if seed in deleted or seed in depth:
            continue
        depth[seed] = 0
        pending = deque([seed])
        while pending:
            current = pending.popleft()
            for other in neighbors[current]:
                if other in deleted:
                    continue
                if other not in depth:
                    depth[other] = depth[current] + 1
                    parent[other] = current
                    pending.append(other)
                elif (depth[current] - depth[other]) % 2 == 0:
                    assert depth[current] == depth[other]
                    left, right = [current], [other]
                    while left[-1] != right[-1]:
                        left.append(parent[left[-1]])
                        right.append(parent[right[-1]])
                    cycle = left + right[-2::-1]
                    assert len(set(cycle)) == len(cycle) and len(cycle) % 2
                    assert all(
                        j in neighbors[i] for i, j in zip(cycle, cycle[1:] + cycle[:1])
                    )
                    return set(cycle)
    return None


def tiny_bipartite(vertices, edges, excluded):
    alive = tuple(v for v in vertices if v not in excluded)
    for assignment in product((0, 1), repeat=len(alive)):
        color = dict(zip(alive, assignment))
        if all(color[i] != color[j] for i, j in edges if i in color and j in color):
            return True
    return False


def decide(neighbors, initial, candidates, maximum, order):
    found = [initial]
    for _ in range(maximum):
        if not candidates:
            break
        chosen = min(candidates)
        cycle = find_odd_cycle(neighbors, {chosen}, order)
        if cycle is None:
            return chosen
        assert chosen not in cycle
        found.append(cycle)
        candidates = candidates & cycle
    assert not candidates
    return None


counts = [0, 0]
for n in range(3, 6):
    vertices = tuple(range(n))
    pairs = tuple(combinations(vertices, 2))
    for mask in range(2 ** len(pairs)):
        edges = tuple(pair for k, pair in enumerate(pairs) if (mask >> k) & 1)
        neighbors = {v: set() for v in vertices}
        for i, j in edges:
            neighbors[i].add(j)
            neighbors[j].add(i)
        oracle = {v for v in vertices if tiny_bipartite(vertices, edges, {v})}
        for first in vertices:
            initial = find_odd_cycle(neighbors, {first}, vertices)
            if initial is None:
                assert first in oracle
                continue
            assert first not in oracle
            if len(initial) == 3:
                chosen = decide(neighbors, initial, initial, 3, vertices)
                assert (chosen in oracle) if oracle else (chosen is None)
                counts[0] += 1
            adjacent = next(
                ((u, v) for u, v in combinations(neighbors[first], 2) if v in neighbors[u]),
                None,
            )
            if adjacent is not None:
                remaining = initial.intersection(adjacent)
                chosen = decide(neighbors, initial, remaining, 2, vertices)
                assert (chosen in oracle) if oracle else (chosen is None)
                counts[1] += 1

rim = tuple((i, (i + 1) % 5) for i in range(5))
wheel = rim + tuple((5, i) for i in range(5))
edges = wheel + ((5, 6), (5, 7), (7, 8)) + tuple(
    edge for i in range(9, 21, 2) for edge in ((7, i), (i, i + 1))
)
assert len(edges) == 25
vertices = tuple(range(21))
neighbors = {v: set() for v in vertices}
for i, j in edges:
    neighbors[i].add(j)
    neighbors[j].add(i)
pairs = ((5, 6), (7, 8)) + tuple((i, i + 1) for i in range(9, 21, 2))
assert all(sum(v in edge for edge in rim) + 2 * sum(v in edge for edge in pairs) == 2 for v in vertices)
assert sorted(vertices, key=lambda v: -len(neighbors[v]))[:3] == [7, 5, 0]
example_order = (5,) + tuple(v for v in vertices if v != 5)
assert find_odd_cycle(neighbors, {7}, example_order) == {0, 1, 5}
assert find_odd_cycle(neighbors, {7, 5}, example_order) == set(range(5))
assert find_odd_cycle(neighbors, {0, 1}, example_order) == {2, 3, 5}
assert find_odd_cycle(neighbors, {7, 5, 0}, example_order) is None
cover = {7, 5, 0, 1, 3} | set(range(9, 21, 2))
assert len(cover) == 11 and all(cover.intersection(edge) for edge in edges)
for vertex_count in range(1, 51):
    for edge_count in range(vertex_count * (vertex_count - 1) // 2 + 1):
        q = 8 * vertex_count + 6 * edge_count
        s = 32 * vertex_count + 16 * edge_count
        a = 6 * vertex_count + 2 * edge_count
        t = 8 * vertex_count + 4 * edge_count
        assert q + 3 * a <= s and q + t + 2 * a <= s and q + 2 * edge_count + 4 * a <= s
print(f"{counts[0]} first-triangle and {counts[1]} through-candidate exact decisions, W5 and all work-quote inequalities")

