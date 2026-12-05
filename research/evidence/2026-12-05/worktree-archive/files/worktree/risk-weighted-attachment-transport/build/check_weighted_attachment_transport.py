from collections import deque
from itertools import product
from random import Random


def feasible(prices, arcs, diagonal=()):
    """Exact integral transportation by residual flow."""
    n = len(prices)
    margin = list(prices)
    for root, lo, hi in diagonal:
        if lo > hi or lo > margin[root]:
            return False
        margin[root] -= lo
    source, sink = 2*n, 2*n+1
    residual = [dict() for _ in range(2*n+2)]

    def insert(u, v, cap):
        residual[u][v] = cap
        residual[v][u] = 0

    total = sum(margin)
    for u, v in arcs:
        insert(u, n+v, total)
    for root, lo, hi in diagonal:
        insert(root, n+root, hi-lo)
    for u, cap in enumerate(margin):
        insert(source, u, cap)
        insert(n+u, sink, cap)

    while total:
        parent = {source: source}
        queue = deque([source])
        while queue and sink not in parent:
            u = queue.popleft()
            for v, cap in residual[u].items():
                if cap and v not in parent:
                    parent[v] = u
                    queue.append(v)
        if sink not in parent:
            return False
        path = []
        v = sink
        while v != source:
            u = parent[v]
            path.append((u, v))
            v = u
        push = min(residual[u][v] for u, v in path)
        for u, v in path:
            residual[u][v] -= push
            residual[v][u] += push
        total -= push
    return True


def doubled(edges):
    return [(u, v) for edge in edges for u, v in (edge, edge[::-1])]


def local_amounts(private, edges, cap):
    r = len(private)
    return [t for t in range(cap+1) if feasible([*private, t], doubled(edges))]


def direct_hall(prices, arcs):
    """Independent exact full-graph oracle from transportation cut conditions."""
    n = len(prices)
    right_neighbors = [0]*n
    for u, v in arcs:
        right_neighbors[u] |= 1 << v
    for row_mask in range(1 << n):
        neighbors = left_sum = 0
        for i, weight in enumerate(prices):
            if row_mask & (1 << i):
                neighbors |= right_neighbors[i]
                left_sum += weight
        if left_sum > sum(w for i, w in enumerate(prices) if neighbors & (1 << i)):
            return False
    return True


def exact_equivalence(core, core_edges, attachments, scale=1):
    prices = list(core)
    edges = list(core_edges)
    bounds = [[0, 0] for _ in core]
    empty = False
    for root, private, private_edges in attachments:
        n = len(prices)
        k = len(private)
        prices.extend(private)

        def vertex(i):
            return root if i == k else n+i

        edges.extend((vertex(u), vertex(v)) for u, v in private_edges)
        if root is None:
            empty |= not feasible(private, doubled(private_edges))
            continue
        amounts = local_amounts(private, private_edges, core[root])
        scaled = local_amounts([p*scale for p in private], private_edges, core[root]*scale)
        if amounts:
            lo, hi = amounts[0], amounts[-1]
            assert amounts == list(range(lo, hi+1))
            assert scaled == list(range(scale*lo, scale*hi+1))
            bounds[root][0] += lo
            bounds[root][1] += hi
        else:
            assert not scaled
            empty = True
    actual = direct_hall(prices, doubled(edges))
    assert actual == feasible(prices, doubled(edges))
    diagonal = [(r, lo, min(hi, core[r])) for r, (lo, hi) in enumerate(bounds)]
    reduced = not empty and feasible(core, doubled(core_edges), diagonal)
    assert actual == reduced, (core, core_edges, attachments, actual, reduced)
    return actual


def run():
    triangle = [(0, 1), (0, 2), (1, 2)]
    assert local_amounts([3, 2], triangle, 2) == [1, 2]
    # Direct enumeration of the free internal triangle variables.
    assert {5-a-b for a, b in product(range(3), repeat=2) if 0 <= 5-a-b <= 2} == {1, 2}
    attach = [(0, [3, 2], triangle)]
    assert exact_equivalence([2, 1], [(0, 1)], attach, 3)
    assert not exact_equivalence([2, 2], [(0, 1)], attach, 3)
    assert feasible([2, 2], doubled([(0, 1)]), [(0, 0, 2)])
    assert not exact_equivalence([3], [], [(0, [1, 1], triangle)], 2)
    assert feasible([3], [], [(0, 0, 3)])
    assert local_amounts([1, 1], triangle, 1) == [0, 1]
    assert local_amounts([1, 1], [(0, 2), (1, 2)], 1) == []
    assert local_amounts([1], [(0, 1)], 1) == [1]
    assert local_amounts([1, 1], [(0, 1), (0, 2)], 1) == [0]

    rng = Random(207)
    yes = 0
    for case in range(720):
        m = rng.randint(1, 3)
        core = [rng.randint(1, 4) for _ in range(m)]
        core_edges = [(u, v) for u in range(m) for v in range(u+1, m) if rng.randrange(2)]
        attachments = []
        for _ in range(rng.randrange(3)):
            root = rng.choice([None, *range(m)])
            k = rng.randint(1, 3)
            private = [rng.randint(1, 4) for _ in range(k)]
            n = k if root is None else k+1
            edges = [(u, v) for u in range(n) for v in range(u+1, n) if rng.randrange(2)]
            attachments.append((root, private, edges))
        if case % 3 == 0:
            # Generate feasible weighted doubles from symmetric positive transports.
            core = [0]*m
            for u, v in core_edges:
                flow = rng.randint(1, 3)
                core[u] += flow
                core[v] += flow
            for root, private, edges in attachments:
                private[:] = [0]*len(private)
                for u, v in edges:
                    flow = rng.randint(1, 3)
                    private[u] += flow
                    if v == len(private):
                        core[root] += flow
                    else:
                        private[v] += flow
        yes += exact_equivalence(core, core_edges, attachments, rng.choice([2, 3, 4]))
    print(f"720 seeded Hall-vs-collapsed cases ({yes} feasible), scaled interval checks, five local patterns and both sharp diagonal-bound cases passed")


if __name__ == "__main__":
    run()
