from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

from check_asymmetric_unit_increment import unit_mincost
from check_nonbipartite_directional_parity import local_signature
from directed_oracle import direct, sets


def reciprocal(edges):
    return {e: c for (u, v), c in edges.items() for e in ((u, v), (v, u))}


def port_intervals(privates, edges, fees, replay=True):
    assert len(fees) <= 1
    row = sum(c for edge, c in edges.items() if 0 in edge)
    arcs = reciprocal(edges)

    def interval(opened):
        mode = [(r, s, free + d * (i in opened), 0)
                for i, (r, s, free, d) in enumerate(privates, 1)]
        data = [(row, row, row, 0), *mode]
        lo = unit_mincost(data, arcs, {}, diagonal_prices={0: -1})
        result = None if lo is None else (row + lo, row - unit_mincost(data, arcs, {}, diagonal_prices={0: 1}))
        if replay:
            truth = [t for t in range(row + 1) if direct([(t, t, 0, 0), *mode], arcs, ())]
            expected = [] if result is None else list(range(result[0], result[1] + 1))
            assert truth == expected
        return result

    closed = interval(set())
    opened = interval(fees) if fees else closed
    if closed is not None:
        assert opened is not None
        cap = sum(d for r, s, f, d in privates)
        assert 0 <= closed[0] - opened[0] <= cap and 0 <= opened[1] - closed[1] <= cap
    return closed, opened


def low_gadget(maximum, fee):
    if maximum == 0:
        return {0: 0}
    if maximum == 1:
        return {0: fee, 1: 0}
    assert maximum == 2
    v, A, B, W = range(4)
    edges = [(v, A, 0), (v, B, 0), (A, B, fee), (A, W, fee), (B, W, fee)]
    result = {}
    for picked in sets(edges):
        degree = [0] * 4
        for a, b, c in picked:
            degree[a] += 1
            degree[b] += 1
        if degree[A] == degree[B] == 1 and degree[W] <= 1:
            value = sum(w for a, b, w in picked)
            result[degree[v]] = min(result.get(degree[v], value), value)
    return result


def messages(closed, opened, fee):
    if opened is None:
        return {}
    if closed is None:
        return {t: fee for t in range(opened[0], opened[1] + 1)}
    a, b = closed
    low, high = opened
    below, above = low_gadget(a - low, fee), local_signature(high - b, fee)
    result = {}
    for x, y, z in product(below, range(b - a + 1), above):
        t = low + x + y + z
        c = below[x] + above[z]
        result[t] = min(result.get(t, c), c)
    assert result == {t: (0 if a <= t <= b else fee) for t in range(low, high + 1)}
    return result


def convolve(one, other, limit):
    result = {}
    for a, ca in one.items():
        for b, cb in other.items():
            if a + b <= limit:
                result[a + b] = min(result.get(a + b, ca + cb), ca + cb)
    return result


def verify(backbone, back_edges, back_fee, attachments, attached_costs=None):
    downstream = [dict(local_signature(d, back_fee.get(i, 0))) for i, (r, s, f, d) in enumerate(backbone)]
    downstream = [convolve({free: 0 for free in range(f + 1)}, values, r)
                  for (r, s, f, d), values in zip(backbone, downstream)]
    data = backbone.copy()
    arcs = reciprocal(back_edges)
    fees = dict(back_fee)
    for root, privates, edges, local_fees in attachments:
        if attached_costs is None:
            closed, opened = port_intervals(privates, edges, local_fees)
            message = messages(closed, opened, sum(local_fees.values()))
        else:
            message = attached_costs(privates, edges, local_fees)
        downstream[root] = convolve(downstream[root], message, data[root][0])
        indexes = [root, *range(len(data), len(data) + len(privates))]
        data.extend(privates)
        arcs.update({(indexes[u], indexes[v]): c for (u, v), c in reciprocal(edges).items()})
        fees.update({indexes[i]: price for i, price in local_fees.items()})
    expected = min((sum(fees[i] for i in mode) for mode in sets(fees) if direct(data, arcs, mode)), default=None)
    actual = None
    for load in product(*(range(c + 1) for c in back_edges.values())):
        remainder = [r for r, s, f, d in backbone]
        for (u, v), flow in zip(back_edges, load):
            remainder[u] -= flow
            remainder[v] -= flow
        if all(r in possible for r, possible in zip(remainder, downstream)):
            price = sum(possible[r] for r, possible in zip(remainder, downstream))
            actual = price if actual is None else min(price, actual)
    assert actual == expected, (data, arcs, fees, actual, expected)
    return 2**len(fees)


def triangle(M):
    private = [(2 * M, 2 * M, 0, 2), (M, M, 0, 0)]
    edges = {(0, 1): M, (0, 2): M, (1, 2): M}
    return private, edges, {1: Q(3, 5)}


if __name__ == '__main__':
    M = 2**159 + 17
    assert port_intervals(*triangle(2)) == ((2, 2), (0, 4))
    assert port_intervals(*triangle(M), replay=False) == ((M, M), (M - 2, M + 2))
    forced = ([(3, 3, 0, 2)], {(0, 1): 1}, {1: Q(2, 3)})
    assert port_intervals(*forced) == (None, (1, 1))
    modes = sum(verify([(r, r, 0, 0)], {}, {}, [(0, *triangle(2)), (0, *forced)]) for r in range(7))
    assert messages((2, 2), (0, 4), Q(3, 5))[3] == Q(3, 5)
    modes += verify([(3, 3, 0, 0)], {}, {}, [(0, *triangle(2))])

    rng = Random(268)
    for case in range(135):
        n = rng.randint(2, 4)
        cut = n // 2
        back_edges = {(u, v): rng.randint(1, 2) for u in range(cut) for v in range(cut, n) if rng.randrange(3)}
        margin = [0] * n
        for (u, v), c in back_edges.items():
            flow = rng.randint(0, c)
            margin[u] += flow
            margin[v] += flow
        attachments = []
        for g in range(rng.randint(1, 3)):
            root, k = rng.randrange(n), rng.randint(1, 3)
            edges = {(i - 1, i): rng.randint(1, 3) for i in range(1, k + 1)}
            edges.update({e: rng.randint(1, 3) for e in combinations(range(k + 1), 2) if rng.randrange(3)})
            degree = [0] * (k + 1)
            for (u, v), c in edges.items():
                flow = rng.randint(0, c)
                degree[u] += flow
                degree[v] += flow
            margin[root] += degree[0]
            optional = rng.randrange(k + 1)
            privates, prices = [], {}
            for i, r in enumerate(degree[1:], 1):
                free = rng.randrange(3)
                d = rng.randint(1, 2) if i == optional else 0
                r += rng.randint(0, free + d)
                privates.append((r, r, free, d))
                if d:
                    prices[i] = Q(rng.randrange(9), rng.randint(1, 7))
            attachments.append((root, privates, edges, prices))
        data, fees = [], {}
        for i, r in enumerate(margin):
            f, d = rng.randrange(3), rng.randrange(3)
            r += rng.randint(0, f + d)
            if case % 5 == 0 and i == 0:
                r += 1
            data.append((r, r, f, d))
            if d:
                fees[i] = Q(rng.randrange(9), rng.randint(1, 7))
        modes += verify(data, back_edges, fees, attachments)
    print(f'143 whole-backbone instances, {modes} exact fixed modes; '
          'two-sided/forced interval and 160-bit endpoint checks passed')
