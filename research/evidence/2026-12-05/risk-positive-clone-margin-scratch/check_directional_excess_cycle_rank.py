from fractions import Fraction as Q
from itertools import product
from random import Random

from directed_oracle import direct, sets


def forest(size, edges):
    adjacency = [[] for _ in range(size)]
    for index, (u, v, cap) in enumerate(edges):
        adjacency[u].append((v, index))
        adjacency[v].append((u, index))
    components = []
    seen = set()
    tree = set()
    where = {}
    for root in range(size):
        if root in seen:
            continue
        members = [(root, None, None)]
        seen.add(root)
        for v, parent, edge in members:
            where[v] = len(components)
            for u, index in adjacency[v]:
                if u not in seen:
                    seen.add(u)
                    tree.add(index)
                    members.append((u, v, index))
        components.append(members)
    return components, where, [i for i in range(len(edges)) if i not in tree]


def candidates(hubs, data, arcs, pairs=None):
    if sum(row for row, _, _, _ in data) != sum(col for _, col, _, _ in data):
        return
    size = len(data)
    reciprocal, excess = [], []
    if pairs is None:
        pairs = product(range(hubs), range(hubs, size))
    for u, v in pairs:
        forward, reverse = arcs.get((u, v), 0), arcs.get((v, u), 0)
        common = min(forward, reverse)
        if common:
            reciprocal.append((u, v, common))
        if forward > reverse:
            excess.append((u, v, forward - reverse))
        if reverse > forward:
            excess.append((v, u, reverse - forward))
    components, where, cotree = forest(size, reciprocal)
    initial_k = sum(max(0, r - s) for r, s, _, _ in data)
    for extra in product(*(range(min(d, data[u][0], data[v][1]) + 1) for u, v, d in excess)):
        rows = [r for r, _, _, _ in data]
        cols = [s for _, s, _, _ in data]
        for (u, v, d), x in zip(excess, extra):
            rows[u] -= x
            cols[v] -= x
        if min(*rows, *cols) < 0:
            continue
        delta = [r - s for r, s in zip(rows, cols)]
        assert sum(max(0, d) for d in delta) <= initial_k + sum(extra)
        if any(sum(delta[v] for v, _, _ in component) for component in components):
            continue
        k = [sum(max(0, delta[v]) for v, _, _ in c) for c in components]
        limits = [min(cap, k[where[u]]) for u, v, cap in reciprocal]
        for chosen in product(*(range(-limits[i], limits[i] + 1) for i in cotree)):
            remaining = delta.copy()
            y = [0] * len(reciprocal)
            for edge, amount in zip(cotree, chosen):
                u, v, cap = reciprocal[edge]
                y[edge] = amount
                remaining[u] -= amount
                remaining[v] += amount
            for component in components:
                for v, parent, e in reversed(component[1:]):
                    y[e] = remaining[v] if reciprocal[e][0] == v else -remaining[v]
                    remaining[parent] += remaining[v]
                assert remaining[component[0][0]] == 0
            if any(abs(a) > limit for a, limit in zip(y, limits)):
                continue
            r, s = rows.copy(), cols.copy()
            stripped = [(u, v, x) for (u, v, d), x in zip(excess, extra) if x]
            reduced = []
            for (u, v, cap), amount in zip(reciprocal, y):
                reduced.append((u, v, cap - abs(amount)))
                if amount < 0:
                    u, v, amount = v, u, -amount
                r[u] -= amount
                s[v] -= amount
                if amount:
                    stripped.append((u, v, amount))
            assert r == s
            if min(r) >= 0:
                yield r, reduced, stripped


def symmetric_fill(hubs, margin, edges, diagonal_caps):
    # Enumerate undirected integer loads directly, independently of the split clone max-flow oracle.
    remaining = margin.copy()
    load = [0] * len(edges)

    def visit(index):
        if index == len(edges):
            return (not any(remaining[:hubs])
                    and all(0 <= remaining[v] <= diagonal_caps[v] for v in range(hubs, len(margin))))
        u, v, cap = edges[index]
        for x in range(min(remaining[u], remaining[v], cap), -1, -1):
            remaining[u] -= x
            remaining[v] -= x
            load[index] = x
            if visit(index + 1):
                return True
            remaining[u] += x
            remaining[v] += x
        return False

    return (load, remaining) if visit(0) else None


def witness(hubs, data, arcs, paid, branch):
    margin, edges, stripped = branch
    diag_caps = [min(m, c + (d if i in paid else 0)) for i, (m, (_, _, c, d)) in enumerate(zip(margin, data))]
    result = symmetric_fill(hubs, margin, edges, diag_caps)
    if result is None:
        return False
    loads, diagonals = result
    flow = {(v, v): z for v, z in enumerate(diagonals)}
    for (u, v, cap), load in zip(edges, loads):
        flow[u, v] = flow[v, u] = load
    for u, v, load in stripped:
        flow[u, v] = flow.get((u, v), 0) + load
    assert all(0 <= x <= (diag_caps[u] if u == v else arcs.get((u, v), 0)) for (u, v), x in flow.items())
    for i, (r, s, free, extra) in enumerate(data):
        assert sum(x for (u, v), x in flow.items() if u == i) == r
        assert sum(x for (u, v), x in flow.items() if v == i) == s
    return True


def check(hubs, data, arcs, fees):
    branches = list(candidates(hubs, data, arcs))
    direct_opt = residual_opt = None
    modes = 0
    for paid in sets(fees):
        valid = direct(data, arcs, paid)
        got = any(witness(hubs, data, arcs, paid, branch) for branch in branches)
        assert valid == got, (hubs, data, arcs, paid)
        cost = sum(fees[i] for i in paid)
        if valid:
            direct_opt = cost if direct_opt is None else min(direct_opt, cost)
        if got:
            residual_opt = cost if residual_opt is None else min(residual_opt, cost)
        modes += 1
    assert direct_opt == residual_opt
    return modes, len(branches)


def cancellation_case():
    cycle = [(0, 2), (2, 1), (1, 3), (3, 0)]
    integer_entries = {edge: (2 if i == 0 else 1) for i, edge in enumerate(cycle)}
    integer_entries.update({(2, 2): 1, (3, 3): 2})
    half = dict(integer_entries)
    for u, v in cycle:
        half[u, v] -= Q(1, 2)
        half[v, u] = Q(1, 2)
    net = [half[u, v] - half[v, u] for u, v in cycle]
    assert net == [1, 0, 0, 0]
    assert half[2, 2] == integer_entries[2, 2] == 1 and half[3, 3] == integer_entries[3, 3] == 2
    assert any(x.denominator == 2 for x in half.values())
    for i in range(4):
        assert all(sum(x for uv, x in half.items() if uv[d] == i) ==
                   sum(x for uv, x in integer_entries.items() if uv[d] == i) for d in (0, 1))
    r = [1, 1, 2, 3]
    caps = [(0, 2, 1), (1, 2, 2), (1, 3, 2), (0, 3, 2)]
    assert symmetric_fill(2, r, caps, [0, 0, 1, 2]) is not None
    arcs = {e: 2 for u, v in cycle for e in ((u, v), (v, u))}
    arcs[0, 2] = 3
    full_data = [(3, 1, 0, 0), (1, 1, 0, 0), (2, 4, 0, 1), (3, 3, 0, 2)]
    return check(2, full_data, arcs, {2: Q(1, 3), 3: Q(5, 4)})


if __name__ == '__main__':
    rng = Random(262)
    modes, branches = cancellation_case()
    wide = 2**180 + 1
    w, b = check(1, [(wide, 0, 0, 0), (0, wide, 0, 0)], {(0, 1): wide, (1, 0): wide}, {})
    assert b == 1
    modes, branches = modes + w, branches + b
    w, b = check(1, [(2, 2, 0, 0), (1, 3, 0, 1), (3, 1, 0, 2)], {(0, 1): 3, (2, 0): 2}, {1: 1, 2: 2})
    assert b == 1
    modes, branches = modes + w, branches + b
    for sample in range(240):
        h, l = rng.randint(1, 3), rng.randint(1, 3)
        size = h + l
        extra_pairs = rng.sample(list(product(range(h), range(h, size))), rng.randrange(min(4, h * l) + 1))
        arcs = {}
        for u, v in product(range(h), range(h, size)):
            cap = rng.randrange(3)
            arcs[u, v] = arcs[v, u] = cap
            if (u, v) in extra_pairs:
                edge = rng.choice(((u, v), (v, u)))
                arcs[edge] += 1
        row, col = [0] * size, [0] * size
        for (u, v), cap in arcs.items():
            load = rng.randrange(cap + 1)
            row[u] += load
            col[v] += load
        data, fees = [], {}
        for i in range(size):
            free = rng.randrange(3) if i >= h else 0
            increment = rng.randrange(3) if i >= h else 0
            diag = rng.randrange(free + increment + 1)
            if increment:
                fees[i] = Q(rng.randrange(6), rng.randint(1, 6))
            data.append((row[i] + diag, col[i] + diag, free, increment))
        if sample % 4 == 0:
            u, v = rng.randrange(size), rng.randrange(size)
            data[u] = (data[u][0] + 1, *data[u][1:])
            r, s, c, d = data[v]
            data[v] = (r, s + int(sample % 8 == 0), c, d)
        a, b = check(h, data, arcs, fees)
        modes += a
        branches += b
    print(f'243 cases; {modes} exact fixed modes; {branches} valid split-net branches; '
          'half-integral cancellation and 181-bit forest margins checked')
