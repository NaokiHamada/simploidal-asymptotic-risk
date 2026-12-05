from fractions import Fraction as Q
from itertools import product
from random import Random

from directed_oracle import direct, sets


def three_part_disjoint(triples, closed):
    return all(len({triples[i][axis] for i in closed}) == len(closed) for axis in range(3))


def directed_support(q, triples):
    hubs = 2 * q
    data = [(1, 1, 0, 0)] * hubs
    arcs = {}
    for leaf, (x, y, z) in enumerate(triples, hubs):
        data.append((2, 2, 0, 2))
        arcs.update({(x, leaf): 1, (q + y, leaf): 1, (leaf, z): 1, (leaf, q + y): 1})
    for k in range(hubs):
        leaf = len(data)
        data.append((1, 1, 1, 0))
        for hub in range(hubs):
            arcs[hub, leaf] = arcs[leaf, hub] = 1
    return data, arcs, hubs


def reciprocal_support(q, triples, padded):
    n = len(triples)
    residual = q + n
    hubs = 2 * residual
    column_hubs = 2 * q
    rows = set(range(column_hubs, 3 * q + n))
    added = int(padded)
    data = [(added + int(i in rows), added + int(i not in rows), 0, 0) for i in range(hubs)]
    arcs = {}
    for i, (x, y, z) in enumerate(triples):
        leaf = len(data)
        data.append((2, 2, 0, 2))
        for hub in (x, q + y, 2 * q + z, 3 * q + i):
            arcs[hub, leaf] = arcs[leaf, hub] = 1
    for k in range(residual):
        leaf = len(data)
        data.append((1, 1, 1, 0))
        for hub in range(hubs):
            arcs[hub, leaf] = arcs[leaf, hub] = 1
    if padded:
        for hub in range(hubs):
            leaf = len(data)
            data.append((1, 1, 0, 0))
            arcs[hub, leaf] = arcs[leaf, hub] = 1
    return data, arcs, hubs


def verify(q, triples):
    n = len(triples)
    simple = directed_support(q, triples)
    unpadded = reciprocal_support(q, triples, False)
    padded = reciprocal_support(q, triples, True)
    data, edges, hubs = padded
    assert 1 <= min(min(x, y) for x, y, free, paid in data)
    assert max(max(x, y) for x, y, free, paid in data) <= 2
    assert all(cap == edges[v, u] == 1 for (u, v), cap in edges.items())
    assert all(u < hubs <= v or v < hubs <= u for u, v in edges)
    found = False
    for closed in sets(range(n)):
        want = three_part_disjoint(triples, closed)
        for data, arcs, hub_count in (simple, unpadded, padded):
            opened = {hub_count + i for i in range(n)} - {hub_count + i for i in closed}
            assert direct(data, arcs, opened) == want, (q, triples, closed, hub_count)
        if want and len(closed) >= q:
            found = True
    perfect = any(three_part_disjoint(triples, closed) for closed in sets(range(n), q) if len(closed) == q)
    assert found == perfect
    return 2**n


def unit_mincost(data, edges, fees, *, block_prices=False, edge_prices=None, diagonal_prices=None):
    n = len(data)
    source, sink = 2 * n, 2 * n + 1
    size = sink + 1
    graph = [[] for i in range(size)]

    def add(u, v, cap, cost=0):
        index_u, index_v = len(graph[u]), len(graph[v])
        graph[u].append([v, index_v, cap, cost])
        graph[v].append([u, index_u, 0, -cost])

    total = sum(x for x, y, free, paid in data)
    if total != sum(y for x, y, free, paid in data):
        return None
    for i, (left, right, free, paid) in enumerate(data):
        add(source, i, left)
        add(n + i, sink, right)
        add(i, n + i, free, 0 if diagonal_prices is None else diagonal_prices.get(i, 0))
        if paid:
            if block_prices:
                blocks = fees[i]
            else:
                marginal = (fees[i],) if paid == 1 else fees[i]
                blocks = [(1, unit_fee) for unit_fee in marginal]
            assert sum(length for length, unit_fee in blocks) == paid
            for length, unit_fee in blocks:
                add(i, n + i, length, unit_fee)
    for (u, v), cap in edges.items():
        add(u, n + v, cap, 0 if edge_prices is None else edge_prices.get((u, v), 0))

    cost = 0
    while total:
        dist, pred = {source: 0}, {}
        for k in range(size - 1):
            changed = False
            for u in range(size):
                if u not in dist:
                    continue
                for j, (v, rev, cap, fee) in enumerate(graph[u]):
                    if cap and (v not in dist or dist[u] + fee < dist[v]):
                        dist[v] = dist[u] + fee
                        pred[v] = u, j
                        changed = True
            if not changed:
                break
        if sink not in dist:
            return None
        step = total
        v = sink
        while v != source:
            u, j = pred[v]
            step = min(step, graph[u][j][2])
            v = u
        v = sink
        while v != source:
            u, j = pred[v]
            rev = graph[u][j][1]
            graph[u][j][2] -= step
            graph[v][rev][2] += step
            v = u
        total -= step
        cost += step * dist[sink]
    return cost


def verify_increment_one(rng):
    hubs, leaves = 2, 3
    n = hubs + leaves
    prices = {i: Q(rng.randrange(9), rng.randint(1, 5)) for i in range(hubs, n) if rng.randrange(4)}
    diagonal = [(0, 0) if i < hubs else (rng.randrange(3), int(i in prices)) for i in range(n)]
    edges = {(u, v): rng.randrange(3) for u in range(n) for v in range(n)
             if (u < hubs) != (v < hubs)}
    left, right = [0] * n, [0] * n
    for (u, v), cap in edges.items():
        x = rng.randrange(cap + 1)
        left[u] += x
        right[v] += x
    for i, (free, paid) in enumerate(diagonal):
        x = rng.randrange(free + paid + 1)
        left[i] += x
        right[i] += x
    if rng.randrange(4) == 0:
        left[rng.randrange(n)] += 1
        right[rng.randrange(n)] += 1
    data = [(l, r, f, p) for l, r, (f, p) in zip(left, right, diagonal)]
    exact = min((sum(prices[i] for i in picked) for picked in sets(prices)
                 if direct(data, edges, picked)), default=None)
    assert unit_mincost(data, edges, prices) == exact
    return 2 ** len(prices)


def verify_complementary_gain():
    for pad in (0, 1):
        data = [(1 + pad, pad, 0, 0), (pad, 1 + pad, 0, 0),
                (1, 1, 0, 1), (1, 1, 0, 1), (1, 1, 1, 0)]
        arcs = {}
        for hub, leaf in [(0, 2), (0, 4), (1, 3), (1, 4)]:
            arcs[hub, leaf] = arcs[leaf, hub] = 1
        if pad:
            for hub in range(2):
                leaf = len(data)
                data.append((1, 1, 0, 0))
                arcs[hub, leaf] = arcs[leaf, hub] = 1
        for picked in sets((2, 3)):
            if len(picked) == 2:
                assert direct(data, arcs, picked)
                continue
            assert not direct(data, arcs, picked)
            assert any(direct([(l - (u == a), r - (u == b), f, d)
                               for u, (l, r, f, d) in enumerate(data)], arcs, picked)
                       for a in range(len(data)) if data[a][0]
                       for b in range(len(data)) if data[b][1])


if __name__ == '__main__':
    rng = Random(258)
    inputs = list((2, triples) for triples in sets(list(product(range(2), repeat=3))) if len(triples) >= 2)
    source = list(product(range(3), repeat=3))
    inputs.extend((3, rng.sample(source, rng.randint(3, 8))) for _ in range(45))
    modes = sum(verify(q, triples) for q, triples in inputs)
    unit_modes = sum(verify_increment_one(rng) for case in range(400))
    verify_complementary_gain()
    print(f'{len(inputs)} 3DM inputs, {modes} opening modes each on three exact transport encodings; '
          f'400 increment-one min-cost comparisons, {unit_modes} reference modes; '
          'complementary gain checked before and after positivity padding')
