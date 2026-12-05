from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

from check_asymmetric_unit_increment import unit_mincost
from check_bipartite_backbone_private_openings import reciprocal, verify
from directed_oracle import direct, sets


def mode_bands(privates, edges, fees, *, exhaust=True, total_limit=2):
    assert sum(d for r, s, f, d in privates) <= total_limit
    cap = sum(c for edge, c in edges.items() if 0 in edge)
    arcs = reciprocal(edges)
    result = {}
    for mode in sets(sorted(fees)):
        data = [(r, s, f + d * (i in mode), 0) for i, (r, s, f, d) in enumerate(privates, 1)]
        plus = unit_mincost([(cap, cap, cap, 0), *data], arcs, {}, diagonal_prices={0: -1})
        if plus is None:
            if exhaust:
                assert not any(direct([(t, t, 0, 0), *data], arcs, ()) for t in range(cap + 1))
            continue
        lo, hi = cap + plus, cap - unit_mincost([(cap, cap, cap, 0), *data], arcs, {}, diagonal_prices={0: 1})
        if exhaust:
            assert [t for t in range(cap + 1) if direct([(t, t, 0, 0), *data], arcs, ())] == list(range(lo, hi + 1))
        result[mode] = lo, hi, sum(fees[i] for i in mode)
    return result


def tail_signature(prices, reverse):
    width = len(prices) - 1
    if width == 0:
        return {0: 0}
    if width == 1:
        return {0: prices[1], 1: 0} if reverse else dict(enumerate(prices))
    assert width == 2
    _, a, b = prices
    if not reverse and b >= 2 * a:
        return {0: 0, 1: min(a, b - a), 2: b}
    v, A, B, W = range(4)
    if reverse:
        edges = [(v, A, 0), (v, B, 0), (A, B, b), (A, W, a), (B, W, a)]
    else:
        first, third = Q(b, 2), a - Q(b, 2)
        edges = [(v, A, first), (v, B, first), (A, B, 0), (A, W, third), (B, W, third)]
    best = {}
    for pick in sets(edges):
        degree = [0] * 4
        fee = 0
        for x, y, p in pick:
            degree[x] += 1
            degree[y] += 1
            fee += p
        if degree[A] == degree[B] == 1 and degree[W] <= 1:
            out = degree[v]
            best[out] = min(best.get(out, fee), fee)
    assert best == dict(enumerate(prices[::-1] if reverse else prices))
    return best


def attached_costs(privates, edges, fees, *, exhaust=True):
    bands = mode_bands(privates, edges, fees, exhaust=exhaust)
    if not bands:
        return {}
    _, (a, b, unavoidable) = min(bands.items(), key=lambda kv: (kv[1][2], len(kv[0])))
    lower, upper, _ = bands[tuple(sorted(fees))]
    other = 1 if () not in bands and len(fees) == 2 else 2
    assert 0 <= a - lower <= other and 0 <= upper - b <= other
    real_cost = {t: min(p for l, r, p in bands.values() if l <= t <= r) for t in range(lower, upper + 1)}
    left = tuple(real_cost[t] - unavoidable for t in range(a, lower - 1, -1))
    right = tuple(real_cost[t] - unavoidable for t in range(b, upper + 1))
    for tail in (left, right):
        assert tail[0] == 0 and all(x <= y for x, y in zip(tail, tail[1:]))
    result = {}
    lower_nodes, upper_nodes = tail_signature(left, True), tail_signature(right, False)
    for x, y, z in product(lower_nodes, range(b - a + 1), upper_nodes):
        t = lower + x + y + z
        value = unavoidable + lower_nodes[x] + upper_nodes[z]
        result[t] = min(result.get(t, value), value)
    assert result == real_cost
    return result


if __name__ == '__main__':
    U = Q(2, 3)
    V = Q(3, 4)
    forced_one = ([(3, 3, 0, 1), (2, 2, 0, 1)], {(0, 1): 1, (0, 2): 1, (1, 2): 1}, {1: U, 2: V})
    assert attached_costs(*forced_one) == {1: U + V, 2: U}
    forced_both = ([(2, 2, 0, 1), (2, 2, 0, 1)], {(0, 1): 1, (0, 2): 1}, {1: U, 2: V})
    assert attached_costs(*forced_both) == {2: U + V}
    M = 2**162 + 9
    private = [(2 * M, 2 * M, 0, 1), (M, M, 0, 0)] * 2
    edges = {(0, 1): M, (0, 2): M, (1, 2): M, (0, 3): M, (0, 4): M, (3, 4): M}
    two_sides = (private, edges, {1: U, 3: V})
    assert attached_costs(*two_sides, exhaust=False) == {2 * M - 2: U + V, 2 * M - 1: U,
                                                        2 * M: 0, 2 * M + 1: U, 2 * M + 2: U + V}
    assert tail_signature((0, Q(7, 3), Q(8, 3)), False) == {0: 0, 1: Q(7, 3), 2: Q(8, 3)}
    rng = Random(269)
    exact = 0
    for case in range(120):
        cap = rng.randint(1, 3)
        assignments = {(0, 1): rng.randint(1, 2)}
        degrees = [cap] * 2
        attached = []
        for root in range(2):
            edges = {e: rng.randint(1, 3) for e in combinations(range(3), 2)}
            degree = [0] * 3
            for (u, v), capacity in edges.items():
                flow = rng.randint(0, capacity)
                degree[u] += flow
                degree[v] += flow
            degrees[root] += degree[0]
            data = [(r + rng.randint(0, 1), 0, 0, 1) for r in degree[1:]]
            local = [(r, r, f, d) for r, s, f, d in data]
            prices = {i: Q(rng.randrange(8), rng.randint(1, 7)) for i in (1, 2)}
            attached.append((root, local, edges, prices))
        backbone = [(r, r, 0, int(case % 3 == 0)) for r in degrees]
        fee = {i: Q(i + 2, 5) for i, (r, s, f, d) in enumerate(backbone) if d}
        exact += verify(backbone, assignments, fee, attached, attached_costs)
    print(f'120 whole-backbone cases, {exact} exact fixed modes; forced and 163-bit local mode profiles')
