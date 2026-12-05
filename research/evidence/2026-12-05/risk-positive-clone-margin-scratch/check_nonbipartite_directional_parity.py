from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from random import Random

from check_directional_excess_cycle_rank import candidates, forest
from directed_oracle import direct, sets


def masks(size, edges):
    supported = [(u, v, e) for e, (u, v, c) in enumerate(edges) if c]
    components, _, chords = forest(size, supported)
    paths = [0] * size
    for group in components:
        for v, parent, edge in group[1:]:
            paths[v] = paths[parent] ^ (1 << edge)
    basis = [(1 << e) ^ paths[supported[e][0]] ^ paths[supported[e][1]] for e in chords]
    found = {0}
    for b in basis:
        found |= {mask ^ b for mask in found}
    assert len(found) == 2**len(chords)
    for mask in found:
        yield {record[2] for index, record in enumerate(supported) if mask & (1 << index)}


@lru_cache(None)
def local_signature(delta, fee):
    if delta == 0:
        return {0: 0}
    if delta == 1:
        return {0: 0, 1: fee}
    assert delta == 2
    v, A, B, W = range(4)
    edges = [(A, B, 0), (v, A, Q(fee, 2)), (v, B, Q(fee, 2)),
             (A, W, Q(fee, 2)), (B, W, Q(fee, 2))]
    options = {}
    for picked in sets(edges):
        d = [0] * 4
        cost = 0
        for a, b, w in picked:
            d[a] += 1
            d[b] += 1
            cost += w
        if d[A] == d[B] == 1 and d[W] <= 1:
            options[d[v]] = min(options.get(d[v], cost), cost)
    assert options == {0: 0, 1: fee, 2: fee}
    return options


def witnesses(data, prices, branch, odd, max_arcs):
    margin, edges, stripped = branch
    r = margin.copy()
    degree = [0] * len(r)
    for e in odd:
        u, v, cap = edges[e]
        assert cap >= 1
        degree[u] += 1
        degree[v] += 1
    assert all(d % 2 == 0 for d in degree)
    for i, d in enumerate(degree):
        r[i] -= d // 2
    if min(r) < 0:
        return
    original_degree = r.copy()
    chosen = [0] * len(edges)

    def visit(index):
        if index == len(edges):
            purchased = set()
            cost = 0
            for i, (z, (_, _, free, delta)) in enumerate(zip(r, data)):
                used = max(0, z - free)
                price = prices.get(i, 0)
                tag = local_signature(delta, price)
                if used not in tag:
                    return
                eligible = [tag[d] for d in tag if 0 <= z - d <= free]
                assert min(eligible) == tag[used]
                if used:
                    purchased.add(i)
                cost += tag[used]
            allocation = {(i, i): z for i, z in enumerate(r)}
            for e, (u, v, cap) in enumerate(edges):
                mean = chosen[e] + Q(int(e in odd), 2)
                allocation[u, v] = allocation[v, u] = mean
            for u, v, stripped_load in stripped:
                allocation[u, v] = allocation.get((u, v), 0) + stripped_load
            for (u, v), load in allocation.items():
                cap = data[u][2] + int(u in purchased) * data[u][3] if u == v else max_arcs.get((u, v), 0)
                assert 0 <= load <= cap
            for i, (a, b, free, delta) in enumerate(data):
                assert sum(z for (u, v), z in allocation.items() if u == i) == a
                assert sum(z for (u, v), z in allocation.items() if v == i) == b
            yield frozenset(purchased), cost
            return
        u, v, cap = edges[index]
        for q in range(min(cap - int(index in odd), r[u], r[v]) + 1):
            r[u] -= q
            r[v] -= q
            chosen[index] = q
            yield from visit(index + 1)
            r[u] += q
            r[v] += q

    yield from visit(0)
    assert r == original_degree


def verify(data, arcs, fees):
    branches = list(candidates(0, data, arcs, combinations(range(len(data)), 2)))
    obtained = {}
    parity_checks = 0
    odd_witnesses = 0
    for branch in branches:
        for odd in masks(len(data), branch[1]):
            parity_checks += 1
            for paid, cost in witnesses(data, fees, branch, odd, arcs):
                odd_witnesses += bool(odd)
                obtained[paid] = cost
    reference = {}
    checked_modes = 0
    for mode in sets(fees):
        feasible = direct(data, arcs, mode)
        assert feasible == any(want <= set(mode) for want in obtained)
        if feasible:
            reference[frozenset(mode)] = sum(fees[i] for i in mode)
        checked_modes += 1
    assert min(reference.values(), default=None) == min(obtained.values(), default=None)
    return checked_modes, len(branches), parity_checks, odd_witnesses


if __name__ == '__main__':
    # A reciprocal triangle has no integer symmetric degree-one solution. Its full odd cycle is needed.
    triangle = {(u, v): 1 for u in range(3) for v in range(3) if u != v}
    forced_odd = verify([(1, 1, 0, 0)] * 3, triangle, {})
    assert forced_odd == (1, 1, 2, 1)
    # With degree two, one paid mode can supply one unit to resolve the parity in a different instance.
    odd_with_pay = verify([(2, 2, 0, 2), (1, 1, 0, 1), (2, 2, 0, 0)], triangle,
                          {0: Q(2, 3), 1: Q(1, 3)})
    wide = 2**181 + 9
    forest_wide = verify([(wide, 0, 0, 0), (0, wide, 0, 0)], {(0, 1): wide, (1, 0): wide}, {})
    assert forest_wide == (1, 1, 1, 0)
    singleton_wide = verify([(wide + 2, wide + 2, wide, 2)], {}, {0: Q(5, 17)})
    results = [forced_odd, odd_with_pay, forest_wide, singleton_wide]
    rng = Random(266)
    for case in range(210):
        n = rng.randint(3, 4)
        all_edges = list(combinations(range(n), 2))
        more = rng.sample(all_edges, rng.randint(0, min(3, len(all_edges))))
        arcs = {}
        for u, v in all_edges:
            cap = rng.randint(0, 2)
            arcs[u, v] = arcs[v, u] = cap
            if (u, v) in more:
                e = rng.choice(((u, v), (v, u)))
                arcs[e] += 1
        row, col = [0] * n, [0] * n
        for (u, v), cap in arcs.items():
            x = rng.randint(0, cap)
            row[u] += x
            col[v] += x
        data, fees = [], {}
        for i, (a, b) in enumerate(zip(row, col)):
            free, delta = rng.randrange(3), rng.randrange(3)
            z = rng.randint(0, free + delta)
            data.append((a + z, b + z, free, delta))
            if delta:
                fees[i] = Q(rng.randint(0, 8), rng.randint(1, 6))
        if case % 4 == 0:
            u, v = rng.randrange(n), rng.randrange(n)
            r, s, f, d = data[u]
            data[u] = r + 1, s, f, d
            r, s, f, d = data[v]
            data[v] = r, s + int(case % 8 == 0), f, d
        results.append(verify(data, arcs, fees))
    a, b, c, d = map(sum, zip(*results))
    print(f'{len(results)} cases, {a} exact original modes, {b} split-net branches, {c} parity branches, '
          f'{d} valid witnesses using a nonempty parity set')
