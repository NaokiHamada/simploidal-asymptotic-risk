from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

from check_asymmetric_unit_increment import unit_mincost
from check_bipartite_backbone_private_openings import convolve, reciprocal, verify
from check_bipartite_backbone_two_unit_attachments import mode_bands, tail_signature
from directed_oracle import direct


def exact_messages(privates, edges, fees, *, exhaust=True):
    parts = [(d, fees[i]) for i, (r, s, c, d) in enumerate(privates, 1) if d]
    total = sum(d for d, p in parts)
    assert total <= 3 and all(d <= 2 for d, p in parts)
    bands = mode_bands(privates, edges, fees, exhaust=exhaust, total_limit=3)
    if not bands:
        return {}
    for (a, b, _), (c, d, _) in combinations(bands.values(), 2):
        assert max(a, c) <= min(b, d)
    selected, (a, b, baseline) = min(bands.items(), key=lambda kv: (kv[1][2], len(kv[0])))
    first, last, _ = bands[tuple(sorted(fees))]
    answer = {t: min(price for l, u, price in bands.values() if l <= t <= u)
              for t in range(first, last + 1)}

    def signature(tail, rev):
        assert all(p <= q for p, q in zip(tail, tail[1:])) and len(tail) <= 4
        if len(tail) <= 3:
            return tail_signature(tail, rev)
        assert not selected and total == 3
        for subset, (l, u, _) in bands.items():
            amount = sum(privates[i - 1][3] for i in subset)
            assert (a - l if rev else u - b) == amount
        fees_by_units = {0: 0}
        for d, price in parts:
            fees_by_units = convolve(fees_by_units, tail_signature((0, *([price] * d)), rev), total)
        assert fees_by_units == dict(enumerate(tail[::-1] if rev else tail))
        return fees_by_units

    left = signature(tuple(answer[t] - baseline for t in range(a, first - 1, -1)), True)
    right = signature(tuple(answer[t] - baseline for t in range(b, last + 1)), False)
    got = {}
    for l, x, r in product(left, range(b - a + 1), right):
        t = first + l + x + r
        price = baseline + left[l] + right[r]
        got[t] = min(got.get(t, price), price)
    assert got == answer
    return got


def tier_messages(privates, edges, tariffs, *, exhaust=True):
    sites = sorted(tariffs)
    maxima = tuple(max(tariffs[i]) for i in sites)
    cap = sum(c for edge, c in edges.items() if 0 in edge)
    arcs = reciprocal(edges)
    bands = {}
    checked = 0
    for levels in product(*(tariffs[i] for i in sites)):
        chosen = dict(zip(sites, levels))
        data = [(r, s, f + chosen.get(i, 0), 0) for i, (r, s, f, d) in enumerate(privates, 1)]
        input_data = [(cap, cap, cap, 0), *data]
        minroot = unit_mincost(input_data, arcs, {}, diagonal_prices={0: -1})
        if minroot is None:
            if exhaust:
                assert not any(direct([(t, t, 0, 0), *data], arcs, ()) for t in range(cap + 1))
        else:
            low = cap + minroot
            high = cap - unit_mincost(input_data, arcs, {}, diagonal_prices={0: 1})
            price = sum(tariffs[i][k] for i, k in zip(sites, levels))
            bands[levels] = low, high, price
            if exhaust:
                assert [t for t in range(cap + 1) if direct([(t, t, 0, 0), *data], arcs, ())] == list(range(low, high + 1))
        checked += 1
    if not bands:
        return {}, checked
    for (a, b, _), (c, d, _) in combinations(bands.values(), 2):
        assert max(a, c) <= min(b, d)
    selected, (a, b, baseline) = min(bands.items(), key=lambda kv: (kv[1][2], sum(kv[0])))
    low, high, _ = bands[maxima]
    correct = {t: min(p for l, u, p in bands.values() if l <= t <= u) for t in range(low, high + 1)}

    def signature(tail, reverse):
        assert all(x <= y for x, y in zip(tail, tail[1:]))
        if len(tail) <= 3:
            return tail_signature(tail, reverse)
        assert sum(selected) == 0 and sum(maxima) == 3
        for levels, (m, n, _) in bands.items():
            assert (a - m if reverse else n - b) == sum(levels)
        costs = {0: 0}
        for i, m in zip(sites, maxima):
            prices = tuple(min(p for c, p in tariffs[i].items() if c >= d) for d in range(m + 1))
            costs = convolve(costs, tail_signature(prices, reverse), 3)
        assert costs == dict(enumerate(tail[::-1] if reverse else tail))
        return costs

    left = signature(tuple(correct[t] - baseline for t in range(a, low - 1, -1)), True)
    right = signature(tuple(correct[t] - baseline for t in range(b, high + 1)), False)
    got = {}
    for x, y, z in product(left, range(b - a + 1), right):
        t, p = low + x + y + z, baseline + left[x] + right[z]
        got[t] = min(got.get(t, p), p)
    assert got == correct
    return correct, checked


if __name__ == '__main__':
    M = 2**171 + 21
    P, Q1 = Q(3, 5), Q(5, 7)
    privates = [(2 * M, 2 * M, 0, 2), (M, M, 0, 0), (2 * M, 2 * M, 0, 1), (M, M, 0, 0)]
    edges = {(0, 1): M, (0, 2): M, (1, 2): M, (0, 3): M, (0, 4): M, (3, 4): M}
    true = exact_messages(privates, edges, {1: P, 3: Q1}, exhaust=False)
    assert true == {2 * M + d: (0 if d == 0 else min(P, Q1) if abs(d) == 1 else P if abs(d) == 2 else P + Q1)
                    for d in range(-3, 4)}
    tier, levels = tier_messages(privates, edges, {1: {0: 0, 1: Q(2, 7), 2: P}, 3: {0: 0, 1: Q1}}, exhaust=False)
    assert tier == {2 * M + d: (0 if d == 0 else Q(2, 7) if abs(d) == 1 else P if abs(d) == 2 else P + Q1)
                    for d in range(-3, 4)}
    forced = ([(2, 2, 0, 1), (4, 4, 0, 2), (2, 2, 0, 0)],
              {(0, 1): 1, (0, 2): 2, (0, 3): 2, (2, 3): 2}, {1: P, 2: Q1})
    assert exact_messages(*forced) == {t: P + (0 if t == 3 else Q1) for t in range(1, 6)}
    each_one = [(4, 4, 0, 1), (2, 2, 0, 0)] * 3
    three_triangles = {edge: 2 for u, v in ((1, 2), (3, 4), (5, 6))
                       for edge in ((0, u), (0, v), (u, v))}
    fees = {1: P, 3: Q1, 5: 1}
    prefix = [0, P, P + Q1, P + Q1 + 1]
    assert exact_messages(each_one, three_triangles, fees) == {t: prefix[abs(t - 6)] for t in range(3, 10)}

    rng = Random(271)
    modes = 0
    for case in range(144):
        n = 2
        back = {(0, 1): rng.randint(1, 3)}
        margin = [rng.randrange(back[0, 1] + 1)] * n
        attached = []
        for root in range(n):
            sizes = (1, 1, 1) if (case + root) % 3 == 0 else (2, 1)
            k = len(sizes)
            arcs = {e: rng.randint(1, 3) for e in combinations(range(k + 1), 2) if rng.randrange(4)}
            degree = [0] * (k + 1)
            for (u, v), c in arcs.items():
                load = rng.randrange(c + 1)
                degree[u] += load
                degree[v] += load
            margin[root] += degree[0]
            private, fees = [], {}
            for i, (degree_i, delta) in enumerate(zip(degree[1:], sizes), 1):
                free = rng.randrange(2)
                r = degree_i + rng.randrange(free + delta + 1)
                private.append((r, r, free, delta))
                fees[i] = Q(rng.randrange(7), rng.randrange(1, 9))
            attached.append((root, private, arcs, fees))
        backbone = [(r + (i == 0 and case % 5 == 0), r + (i == 0 and case % 5 == 0), 0, 0)
                    for i, r in enumerate(margin)]
        modes += verify(backbone, back, {}, attached, exact_messages)
        p1 = Q(rng.randrange(7), rng.randrange(1, 8))
        p2 = p1 + Q(rng.randrange(7), rng.randrange(1, 8))
        pp = Q(rng.randrange(8), rng.randrange(1, 9))
        local = attached[1] if attached[0][1][0][3] == 1 else attached[0]
        _, local_data, local_edges, _ = local
        _, checks = tier_messages(local_data, local_edges, {1: {0: 0, 1: p1, 2: p2}, 2: {0: 0, 1: pp}})
        levels += checks
    print(f'144 split-three backbone cases, {modes} exact fixed modes, forced modes and 172-bit load profile')
    print(f'145 monotone tier profiles, {levels} exact mode comparisons')
