from collections import deque
from fractions import Fraction as Q
from itertools import combinations
from random import Random

from check_nonbipartite_directional_parity import witnesses
from directed_oracle import direct, sets


def adjacency(n, edges):
    graph = [set() for _ in range(n)]
    for u, v in edges:
        graph[u].add(v)
        graph[v].add(u)
    return graph


def blocks(graph):
    first, low, edge_stack, result = {}, {}, [], []

    def visit(u, parent):
        first[u] = low[u] = len(first)
        for v in graph[u]:
            if v not in first:
                edge_stack.append((u, v))
                visit(v, u)
                low[u] = min(low[u], low[v])
                if low[v] >= first[u]:
                    block = []
                    while not block or block[-1] != (u, v):
                        block.append(edge_stack.pop())
                    result.append(block)
            elif v != parent and first[v] < first[u]:
                edge_stack.append((u, v))
                low[u] = min(low[u], first[v])

    for u in range(len(graph)):
        if u not in first:
            visit(u, None)
    assert not edge_stack
    return result


def colors(graph, allowed):
    color = {}
    for root in allowed:
        if root in color:
            continue
        color[root] = 0
        queue = deque([root])
        while queue:
            u = queue.popleft()
            for v in graph[u] & allowed:
                if v not in color:
                    color[v] = 1 - color[u]
                    queue.append(v)
                elif color[v] == color[u]:
                    return None
    return color


def path_parities(graph, s, t):
    n = len(graph)
    parts = blocks(graph)
    touches = [[] for _ in range(n + len(parts))]
    color = []
    for index, part in enumerate(parts, n):
        vertices = {v for edge in part for v in edge}
        color.append(colors(graph, vertices))
        for v in vertices:
            touches[v].append(index)
            touches[index].append(v)
    parent = {s: None}
    todo = deque([s])
    while todo and t not in parent:
        u = todo.popleft()
        for v in touches[u]:
            if v not in parent:
                parent[v] = u
                todo.append(v)
    if t not in parent:
        return set()
    route = [t]
    while route[-1] != s:
        route.append(parent[route[-1]])
    result = {0}
    for k in range(1, len(route) - 1, 2):
        cols = color[route[k] - n]
        options = {0, 1} if cols is None else {cols[route[k-1]] ^ cols[route[k+1]]}
        result = {a ^ b for a in result for b in options}
    return result


def odd_cycles(graph, prune):
    n = len(graph)
    found = []

    def visit(prefix):
        s, first = prefix[:2]
        if prune:
            allowed = set(range(s, n)) - set(prefix[1:-1])
            reduced = [graph[u] & allowed if u in allowed else set() for u in range(n)]
            for v in tuple(reduced[s]):
                if v <= first:
                    reduced[s].remove(v)
                    reduced[v].remove(s)
            if len(prefix) % 2 not in path_parities(reduced, prefix[-1], s):
                return
        for v in graph[prefix[-1]]:
            if v == s and len(prefix) % 2 and prefix[-1] > first:
                found.append(tuple(prefix))
            elif v > s and v not in prefix:
                visit([*prefix, v])

    for s in range(n):
        for first in graph[s]:
            if first > s:
                visit([s, first])
    assert len(set(found)) == len(found)
    return set(found)


def brute_parities(graph, s, t):
    result = set()

    def walk(prefix):
        if prefix[-1] == t:
            result.add((len(prefix) - 1) % 2)
        else:
            for u in graph[prefix[-1]] - set(prefix):
                walk([*prefix, u])

    walk([s])
    return result


def verify_transport(data, cap, fees):
    n = len(data)
    support = sorted(cap)
    graph = adjacency(n, support)
    odd = sorted(odd_cycles(graph, True))
    transversal = next(S for S in sets(range(n)) if colors(graph, set(range(n)) - set(S)) is not None)
    assert all(set(cycle) & set(transversal) for cycle in odd)
    edge_index = {pair: index for index, pair in enumerate(support)}
    arcs = dict(cap)
    arcs.update({(v, u): c for (u, v), c in cap.items()})
    branch = ([r for r, _, _, _ in data], [(u, v, cap[u, v]) for u, v in support], [])
    got = {}
    tried = 0
    for family in sets(odd, len(transversal)):
        hit = {v for cycle in family for v in cycle}
        if sum(map(len, family)) != len(hit):
            continue
        parity = {edge_index[tuple(sorted(e))] for cycle in family for e in zip(cycle, cycle[1:] + cycle[:1])}
        tried += 1
        got.update(witnesses(data, fees, branch, parity, arcs))
    modes = 0
    exact = []
    for picked in sets(fees):
        valid = direct(data, arcs, picked)
        assert valid == any(mode <= set(picked) for mode in got)
        if valid:
            exact.append(sum(fees[i] for i in picked))
        modes += 1
    assert min(exact, default=None) == min(got.values(), default=None)
    return modes, tried


def cycle_edges(cycle):
    return [tuple(sorted(pair)) for pair in zip(cycle, cycle[1:] + cycle[:1])]


if __name__ == '__main__':
    rng = Random(267)
    graph = adjacency(8, [*cycle_edges((0, 1, 2)), (0, 3), *cycle_edges((3, 4, 5, 6)), (3, 7)])
    assert path_parities(graph, 3, 7) == {1}
    assert path_parities(graph, 4, 6) == {0}
    assert path_parities(graph, 1, 7) == {0, 1}
    assert odd_cycles(graph, True) == {(0, 1, 2)}
    parity_queries = total_cycles = 0
    for case in range(170):
        n = rng.randint(2, 7)
        edges = [e for e in combinations(range(n), 2) if rng.randrange(4) <= case % 4]
        graph = adjacency(n, edges)
        answer = odd_cycles(graph, True)
        assert answer == odd_cycles(graph, False)
        total_cycles += len(answer)
        for s, t in combinations(range(n), 2):
            assert path_parities(graph, s, t) == brute_parities(graph, s, t)
            parity_queries += 1
    print(f'170 exact cycle listings ({total_cycles} odd cycles), {parity_queries} simple path parity replays')

    even_count = 34
    circles = [(0, 3 * k + 1, 3 * k + 2, 3 * k + 3) for k in range(even_count)]
    circles += [(0, 3 * even_count + 1 + 2 * k, 3 * even_count + 2 + 2 * k) for k in range(3)]
    large = adjacency(3 * even_count + 7, [e for circle in circles for e in cycle_edges(circle)])
    assert len(odd_cycles(large, True)) == 3
    replay = [verify_transport([(2, 2, 0, 0)] + [(1, 1, 0, 0)] * 4,
                              {e: 1 for c in [(0, 1, 2), (0, 3, 4)] for e in cycle_edges(c)}, {})]
    for case in range(170):
        n = rng.randint(1, 5)
        cap = {e: rng.randint(1, 2) for e in combinations(range(n), 2) if rng.randrange(3)}
        margin = [0] * n
        for (u, v), a in cap.items():
            f = rng.randrange(a + 1)
            margin[u] += f
            margin[v] += f
        data, fee = [], {}
        for u, m in enumerate(margin):
            m += rng.randrange(3)
            free, delta = rng.randrange(3), rng.randrange(3)
            data.append((m, m, free, delta))
            if delta:
                fee[u] = Q(rng.randrange(8), rng.randint(1, 6))
        replay.append(verify_transport(data, cap, fee))
    cases, parity = map(sum, zip(*replay))
    print(f'171 transport instances, {cases} exact fixed modes, {parity} disjoint odd collections; '
          f'cactus with {even_count} even cycles and 3 odd cycles listed')
