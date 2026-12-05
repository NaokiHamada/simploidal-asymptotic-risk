from collections import deque
from itertools import product
from random import Random

rng = Random(173)


def solve(n, left, edges):
    maxima = [0] * n
    for u, v, d in edges:
        maxima[u] = max(maxima[u], d)
        maxima[v] = max(maxima[v], d)
    graph = [{}, {}]
    threshold = {}
    for v, maximum in enumerate(maxima):
        for k in range(1, maximum + 1):
            threshold[v, k] = len(graph)
            graph.append({})
    barrier = 1 + sum(maxima)
    arcs = 0

    def add(i, j, cap):
        nonlocal arcs
        graph[i][j] = graph[i].get(j, 0) + cap
        graph[j].setdefault(i, 0)
        arcs += 1

    for v, maximum in enumerate(maxima):
        for k in range(1, maximum + 1):
            node = threshold[v, k]
            if v in left:
                add(node, 1, 1)
                if k > 1:
                    add(node, threshold[v, k - 1], barrier)
            else:
                add(0, node, 1)
                if k > 1:
                    add(threshold[v, k - 1], node, barrier)
    for u, v, d in edges:
        assert u in left and v not in left
        for k in range(d):
            add(threshold[v, d - k], threshold[u, k + 1], barrier)
    a = 2 * sum(maxima) + sum(d for _, _, d in edges)
    b = sum(m for i, m in enumerate(maxima) if i not in left)
    assert arcs <= a and sum(graph[0].values()) == b
    flow, scans = 0, 0
    while True:
        parent = {0: -1}
        queue = deque([0])
        while queue and 1 not in parent:
            v = queue.popleft()
            scans += len(graph[v])
            for u, cap in graph[v].items():
                if cap and u not in parent:
                    parent[u] = v
                    queue.append(u)
        if 1 not in parent:
            break
        path = []
        v = 1
        while v:
            u = parent[v]
            path.append((u, v))
            v = u
        delta = min(graph[u][v] for u, v in path)
        for u, v in path:
            graph[u][v] -= delta
            graph[v][u] += delta
        flow += delta
    counts = [
        sum((threshold[v, k] in parent) == (v in left) for k in range(1, maximum + 1))
        for v, maximum in enumerate(maxima)
    ]
    assert all(counts[u] + counts[v] >= d for u, v, d in edges)
    assert sum(counts) == flow <= b
    assert arcs + scans <= a + 2 * a * (b + 1)
    return flow, a, b


for _ in range(240):
    l, r = rng.randrange(1, 4), rng.randrange(1, 4)
    left = set(range(l))
    edges = [(u,v,rng.randrange(1,4)) for u in left for v in range(l,l+r) if rng.randrange(3)]
    expected = min(
        sum(counts)
        for counts in product(range(4),repeat=l+r)
        if all(counts[u]+counts[v]>=d for u,v,d in edges)
    )
    assert solve(l+r, left, edges)[0] == expected
for r in range(2, 21):
    left = {4*i+j for i in range(r) for j in (0,2)}
    edges = []
    for i in range(r):
        a,b,c,d = range(4*i, 4*(i+1))
        next_d = (4*(i+1)+3) % (4*r)
        edges.extend(((a,b,2),(c,b,3),(c,d,2),(a,next_d,1),(c,next_d,1)))
    assert solve(4*r, left, edges) == (4*r, 29*r, 5*r)
print("240 exact random residual cuts and 19 weak-link ring objectives and quotes")
for r in (2, 5, 12, 20):
    left = {4*i+j for i in range(r) for j in (0,2)}
    edges = []
    for i in range(r):
        a,b,c,d = range(4*i, 4*(i+1))
        next_d = (4*(i+1)+3) % (4*r)
        edges.extend(((a,b,2),(c,b,3),(c,d,2),(a,next_d,1),(c,next_d,1)))
    for scale in (2,3,4):
        assert solve(4*r,left,[(u,v,d*scale) for u,v,d in edges]) == (
            4*r*scale, 29*r*scale, 5*r*scale
        )
assert (29*20*3) * (2*5*20*3 + 3) == 1049220
assert (29*20) * (2*5*20 + 3) == 117740
print("12 GCD-scaled ring objectives and exact quotes checked")
