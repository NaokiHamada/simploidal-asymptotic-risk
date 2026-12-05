from collections import Counter
from heapq import heappop, heappush
from itertools import combinations_with_replacement
from random import Random

def all_paths(n, outgoing, edges, source, sink):
    def visit(u, visited, prefix):
        if u == sink:
            yield prefix
            return
        for e in outgoing[u]:
            v = edges[e][1]
            if not (visited >> v) & 1:
                yield from visit(v, visited | (1 << v), (*prefix, e))
    return list(visit(source, 1 << source, ()))

def cheapest_pair(paths, capacities, price):
    best = None
    for p, q in combinations_with_replacement(paths, 2):
        count = Counter((*p, *q))
        if any(k > capacities[e] for e, k in count.items()):
            continue
        record = (sum(price[e][k] for e, k in count.items()), p, q)
        if best is None or record < best:
            best = record
    return best

def check(n, edges):
    s, t = 0, n - 1
    cap = [edge[2] for edge in edges]
    price = [(0, edge[3], edge[4]) for edge in edges]
    outgoing = [[e for e, (u, *_rest) in enumerate(edges) if u == v] for v in range(n)]
    paths = {(u, v): all_paths(n, outgoing, edges, u, v)
             for u in range(n) for v in range(n) if u != v}
    exact = cheapest_pair(paths[s, t], cap, price)
    links = [[] for _ in range(n)]
    for (u, v), alternatives in paths.items():
        candidates = [cheapest_pair(alternatives, [1] * len(edges), price)]
        candidates.extend((price[e][2], (e,), (e,)) for e in outgoing[u] if edges[e][1] == v and cap[e] == 2)
        candidates = [p for p in candidates if p is not None]
        if candidates:
            links[u].append((v, min(candidates)))

    distance = {s: 0}
    predecessor = {}
    pending = [(0, s)]
    while pending:
        cost, u = heappop(pending)
        if cost != distance[u]:
            continue
        for v, segment in links[u]:
            candidate = cost + segment[0]
            if v not in distance or candidate < distance[v]:
                distance[v] = candidate
                predecessor[v] = u, segment
                heappush(pending, (candidate, v))
    assert distance.get(t) == (None if exact is None else exact[0]), (edges, exact, distance)
    if t not in distance:
        return False, False

    union_cap = [0] * len(edges)
    overlap = False
    v = t
    while v != s:
        u, (_cost, p, q) = predecessor[v]
        usage = Counter((*p, *q))
        for e, k in usage.items():
            overlap |= union_cap[e] > 0
            union_cap[e] = max(union_cap[e], k)
        v = u
    recovered = cheapest_pair(paths[s, t], union_cap, price)
    assert recovered and recovered[0] == exact[0], (edges, recovered, exact)
    return True, overlap

rng = Random(3042026)
feasible = overlaps = 0
for _ in range(3500):
    n = rng.randint(3, 6)
    edges = []
    for _ in range(rng.randint(2, 14)):
        u, v = rng.sample(range(n), k=2)
        upper = rng.randint(1, 2)
        p = rng.randint(0, 9)
        edges.append((u, v, upper, p, p + rng.randint(0, 12)))
    f, o = check(n, edges)
    feasible += f
    overlaps += o
print(f'3500 directed multigraphs, {feasible} feasible two-flows, {overlaps} accepted auxiliary chains with segment overlap.')
