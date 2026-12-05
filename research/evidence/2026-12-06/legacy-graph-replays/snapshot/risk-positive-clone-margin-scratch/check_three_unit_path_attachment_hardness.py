from fractions import Fraction as Q
from itertools import product
from random import Random

from directed_oracle import direct, sets


def move_openings(data, arcs, fees):
    size = len(data)
    changed = [(r, s, free, 0) for r, s, free, increment in data]
    graph = dict(arcs)
    copied, fees_at_tips = {}, {}
    for root, price in fees.items():
        increment = data[root][3]
        assert increment > 0
        u, v = len(changed), len(changed) + 1
        changed.extend(((increment, increment, 0, 0), (increment, increment, 0, increment)))
        graph[root, u] = graph[u, root] = graph[u, v] = graph[v, u] = increment
        copied[root] = u, v
        fees_at_tips[v] = price
    assert all(d == 0 for r, s, f, d in changed[:size])
    return changed, graph, copied, fees_at_tips


def verify_modes(data, arcs, fees):
    new, new_arcs, map_vertices, new_fees = move_openings(data, arcs, fees)
    cost, new_cost, modes = [], [], 0
    for opened in sets(fees):
        translated = [map_vertices[u][1] for u in opened]
        yes = direct(data, arcs, opened)
        yes_after = direct(new, new_arcs, translated)
        assert yes == yes_after
        if yes:
            cost.append(sum(fees[u] for u in opened))
            new_cost.append(sum(new_fees[v] for v in translated))
        modes += 1
    assert min(cost, default=None) == min(new_cost, default=None)
    return modes


def feasible_witness(data, arcs, paid, flow):
    for (u, v), load in flow.items():
        limit = data[u][2] + (data[u][3] if u in paid else 0) if u == v else arcs.get((u, v), 0)
        assert 0 <= load <= limit
        assert load == int(load)
    for i, (r, s, f, d) in enumerate(data):
        assert sum(a for (u, v), a in flow.items() if u == i) == r
        assert sum(a for (u, v), a in flow.items() if v == i) == s


def verify_witness(data, arcs, fees, picked, flow):
    feasible_witness(data, arcs, picked, flow)
    new, new_arcs, copied, _ = move_openings(data, arcs, fees)
    changed_flow = dict(flow)
    for root, (u, v) in copied.items():
        r, s, f, increment = data[root]
        diagonal = flow[root, root]
        t = max(0, diagonal - f)
        changed_flow[root, root] = diagonal - t
        changed_flow[root, u] = changed_flow[u, root] = changed_flow[v, v] = t
        changed_flow[u, v] = changed_flow[v, u] = increment - t
    new_paid = {copied[root][1] for root in picked}
    feasible_witness(new, new_arcs, new_paid, changed_flow)
    back = {e: a for e, a in changed_flow.items() if max(e) < len(data)}
    for root, (u, v) in copied.items():
        t = changed_flow[v, v]
        assert changed_flow[root, u] == changed_flow[u, root] == t
        back[root, root] += t
    assert back == flow


def three_dimensional(q, triples):
    assert all({s[k] for s in triples} == set(range(q)) for k in range(3))
    n = len(triples)
    data = [(1, 1, 0, 0)] * (3 * q) + [(3, 3, 0, 3)] * n
    arcs = {}
    fees = {}
    for i, triple in enumerate(triples, 3 * q):
        fees[i] = 1
        for e, label in enumerate(triple):
            hub = e * q + label
            arcs[i, hub] = arcs[hub, i] = 1
    changed, new_arcs, copied, target_fees = move_openings(data, arcs, fees)
    assert {changed[tip][3] for tip in target_fees} == {3}
    assert direct(changed, new_arcs, target_fees)
    best = n
    for closed in sets(range(n)):
        disjoint = all(len({triples[i][axis] for i in closed}) == len(closed) for axis in range(3))
        opened = set(fees) - {3 * q + i for i in closed}
        got = direct(changed, new_arcs, [copied[i][1] for i in opened])
        assert got == disjoint
        if got:
            best = min(best, len(opened))
    perfect = any(len(C) == q and all(len({triples[i][k] for i in C}) == q for k in range(3))
                  for C in sets(range(n), q))
    assert (best <= n - q) == perfect
    return verify_modes(data, arcs, fees)


if __name__ == '__main__':
    rng = Random(270)
    wide = 2**163 + 19
    modes = 0
    for r in (2, 3, 4, 5, wide, wide + 2, wide + 3):
        f = 2 if r < wide else wide
        source = [(r, r, f, 3)]
        price = {0: Q(4, 7)}
        modes += verify_modes(source, {}, price)
        verify_witness(source, {}, price, {0}, {(0, 0): r})
    for case in range(220):
        n = rng.randint(2, 6)
        shore = n // 2
        arcs, flow = {}, {}
        r, s = [0] * n, [0] * n
        for u in range(shore):
            for v in range(shore, n):
                if rng.randrange(3):
                    cap = rng.randint(1, 3)
                    x = rng.randint(0, cap)
                    arcs[u, v] = arcs[v, u] = cap
                    flow[u, v] = flow[v, u] = x
                    for w in (u, v):
                        r[w] += x
                        s[w] += x
        data, fees, paid = [], {}, set()
        for i, (a, b) in enumerate(zip(r, s)):
            f, d = rng.randrange(4), rng.randrange(4)
            if d:
                fees[i] = Q(rng.randrange(9), rng.randint(1, 5))
                if rng.randrange(2):
                    paid.add(i)
            z = rng.randint(0, f + (d if i in paid else 0))
            flow[i, i] = z
            data.append((a + z, b + z, f, d))
        verify_witness(data, arcs, fees, paid, flow)
        if case % 5 == 0:
            a, b, f, d = data[-1]
            data[-1] = a + 1, b + 1, f, d
        modes += verify_modes(data, arcs, fees)
    print(f'227 original/transformed pairs, {modes} exact fixed modes and explicit integral witnesses')

    source = list(product(range(2), repeat=3))
    examples = [(2, triples) for triples in sets(source) if len(triples) >= 2
                and all({t[i] for t in triples} == {0, 1} for i in range(3))]
    source = list(product(range(3), repeat=3))
    for _ in range(40):
        triples = rng.sample(source, rng.randint(4, 7))
        if all({t[i] for t in triples} == {0, 1, 2} for i in range(3)):
            examples.append((3, triples))
    checked = sum(three_dimensional(q, triples) for q, triples in examples)
    print(f'{len(examples)} direct three-dimensional matching reductions, {checked} fixed opening modes, all-open feasible')
