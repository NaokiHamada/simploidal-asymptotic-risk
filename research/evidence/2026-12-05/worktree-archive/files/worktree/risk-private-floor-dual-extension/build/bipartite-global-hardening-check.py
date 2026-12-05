"""Exact checks of global hardening by bipartite edge flow."""

from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import product
from random import Random


def core_flow(p, q, weights, edges):
    left, right = tuple(range(p)), tuple(range(p, p + q))
    s, t = p + q, p + q + 1
    strict = 1 + sum(weights)
    capacities = {}
    for u in left:
        capacities[s, u] = weights[u]
    for v in right:
        capacities[v, t] = weights[v]
    for (u, v), upper in edges.items():
        capacities[u, p + v] = strict if upper is None else upper
    residual = defaultdict(dict)
    for (u, v), c in capacities.items():
        residual[u][v] = c
        residual[v][u] = F(0)
    result = F(0)
    while True:
        prev = {s: None}
        todo = deque([s])
        while todo and t not in prev:
            u = todo.popleft()
            for v, cap in residual[u].items():
                if v not in prev and cap:
                    prev[v] = u
                    todo.append(v)
        if t not in prev:
            assert result == sum(c for (u, v), c in capacities.items() if u in prev and v not in prev)
            break
        path = []
        v = t
        while v != s:
            u = prev[v]
            path.append((u, v))
            v = u
        amount = min(residual[u][v] for u, v in path)
        for u, v in path:
            residual[u][v] -= amount
            residual[v][u] += amount
        result += amount
    flow = {(u, v): capacities[u, p + v] - residual[u][p + v] for u, v in edges}
    assert sum(flow.values()) == result
    assert all(z >= 0 and (edges[e] is None or z <= edges[e]) for e, z in flow.items())
    assert all(sum(z for (u, v), z in flow.items() if i in (u, p + v)) <= w
               for i, w in enumerate(weights))
    return result, flow


def direct_integer(p, q, weights, edges):
    values = []
    for bits in product((0, 1), repeat=p + q):
        uncov = [c for (u, v), c in edges.items() if not bits[u] and not bits[p + v]]
        if None not in uncov:
            values.append(sum(a * b for a, b in zip(bits, weights)) + sum(uncov))
    return min(values)


def random_mixed(seed):
    rng = Random(seed)
    exact, unchanged, arbitrary_bad = 0, 0, 0
    for _ in range(350):
        p, q = rng.randint(1, 4), rng.randint(1, 4)
        edges = {e: None if rng.randrange(3) == 0 else F(rng.randrange(7), rng.randint(1, 4))
                 for e in product(range(p), range(q)) if rng.randrange(5) != 0}
        weights = tuple(F(rng.randint(0, 7), rng.randint(1, 4)) for _ in range(p + q))
        hardened = {e for e, c in edges.items() if c is not None and rng.randrange(2)}
        after = {e: None if e in hardened else c for e, c in edges.items()}
        cap, old_flow = core_flow(p, q, weights, edges)
        new, one_after = core_flow(p, q, weights, after)
        assert (cap, new) == (direct_integer(p, q, weights, edges), direct_integer(p, q, weights, after))
        assert cap <= new
        if cap == new:
            unchanged += 1
            assert all(old_flow[e] <= edges[e] for e in hardened)
            arbitrary_bad += any(one_after[e] > edges[e] for e in hardened)
        exact += 1
    print(f"{exact} weighted mixed cases vs integer enumeration; {unchanged} preserved, {arbitrary_bad} arbitrary new optima violate caps")


def fixed_cut_threshold(p, q, w, hard, soft):
    all_hard = {e: None for e in hard | soft}
    Fstar, _ = core_flow(p, q, w, all_hard)
    threshold = F(0)
    for bits in product((0, 1), repeat=p + q):
        cut_hard = any(bits[u] and not bits[p + v] for u, v in hard)
        if cut_hard:
            continue
        c = sum(w[i] for i in range(p) if not bits[i]) + sum(w[p + i] for i in range(q) if bits[p + i])
        k = sum(bits[u] and not bits[p + v] for u, v in soft)
        if k:
            threshold = max(threshold, (Fstar - c) / k)
        else:
            assert c >= Fstar
    return threshold, Fstar


def random_threshold(seed):
    rng = Random(seed)
    for _ in range(180):
        p, q = rng.randint(1, 4), rng.randint(1, 4)
        hard, soft = set(), set()
        for e in product(range(p), range(q)):
            v = rng.randrange(3)
            if v:
                (hard if v == 1 else soft).add(e)
        w = tuple(F(rng.randint(0, 7), rng.randint(1, 4)) for _ in range(p + q))
        threshold, Fstar = fixed_cut_threshold(p, q, w, hard, soft)
        for lam in (threshold, threshold + F(3, 5), threshold / 2):
            val, _ = core_flow(p, q, w, {**dict.fromkeys(hard), **dict.fromkeys(soft, lam)})
            assert (val == Fstar) == (lam >= threshold)
    print("180 mixed uniform scenarios verified by exhaustive cuts and exact threshold flow")


def all_max_matchings(p, edges):
    def expand(u, used, selected):
        if u == p:
            yield frozenset(selected)
            return
        yield from expand(u + 1, used, selected)
        for _, v in (e for e in edges if e[0] == u and e[1] not in used):
            yield from expand(u + 1, {*used, v}, (*selected, (u, v)))
    matchings = list(expand(0, set(), ()))
    value = max(map(len, matchings))
    return value, [m for m in matchings if len(m) == value]


def reciprocal(seed):
    rng = Random(seed)
    for _ in range(190):
        p, q = rng.randint(1, 3), rng.randint(1, 3)
        hard, soft = set(), set()
        for e in product(range(p), range(q)):
            kind = rng.randrange(3)
            if kind:
                (hard if kind == 1 else soft).add(e)
        nu, max_matchings = all_max_matchings(p, hard | soft)
        r = rng.randint(1, 4)
        actual, _ = core_flow(p, q, (1,) * (p + q), {**dict.fromkeys(hard), **dict.fromkeys(soft, F(1, r))})
        masks = tuple(set(m & soft for m in max_matchings))
        recoverable = any(sum(map(len, family)) == len(set().union(*family))
                          for family in product(masks, repeat=r))
        assert (actual == nu) == recoverable
    print("190 independently enumerated reciprocal-cap matching certificates")


def named():
    for n in range(2, 7):
        w = (1,) * (2 * n)
        for d in range(1, n + 1):
            pairs = {(u, (u + k) % n) for u in range(n) for k in range(d)}
            lam, Fstar = fixed_cut_threshold(n, n, w, set(), pairs)
            assert (lam, Fstar) == (F(1, d), n)
        rows = list(product(range(n), repeat=2))
        for p in range(1, n):
            hard, soft = {e for e in rows if e[0] < p}, {e for e in rows if e[0] >= p}
            lam, Fstar = fixed_cut_threshold(n, n, w, hard, soft)
            assert (lam, Fstar) == (F(1, n), n)
    costs_soft, costs_hard = [], []
    for x in product((0, 1), repeat=3):
        uncovered = sum(not (x[i] or x[j]) for i, j in ((0, 1), (0, 2), (1, 2)))
        costs_soft.append(sum(x) + F(uncovered, 2))
        if not uncovered:
            costs_hard.append(sum(x))
    assert (min(costs_soft), min(costs_hard)) == (F(3, 2), 2)
    print("Regular and mixed complete examples through n=6 and triangle nonbipartite gap verified")


if __name__ == "__main__":
    random_mixed(1950)
    random_threshold(1951)
    reciprocal(1952)
    named()

