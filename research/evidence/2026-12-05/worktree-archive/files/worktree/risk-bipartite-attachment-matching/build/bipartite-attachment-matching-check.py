"""Exact checks of bipartite private matching lifts and equality-double collapse."""

from functools import lru_cache
from itertools import combinations, product
from random import Random


def perfect(left, right, arcs):
    assert len(left) == len(right)
    neigh = {u: [v for v in right if (u, v) in arcs] for u in left}
    match = {}

    def augment(u, seen):
        for v in neigh[u]:
            if v in seen:
                continue
            seen.add(v)
            if v not in match or augment(match[v], seen):
                match[v] = u
                return True
        return False

    return all(augment(u, set()) for u in left)


def equality_graph(edge_weights):
    maxima = {}
    for (u, v), demand in edge_weights.items():
        maxima[u] = max(maxima.get(u, 0), demand)
        maxima[v] = max(maxima.get(v, 0), demand)
    tight = {(u, v) for e, w in edge_weights.items() if all(maxima[i] == w for i in e)
             for u, v in (e, e[::-1])}
    return set(maxima), tight


def collapse(core, attachments, active, edges, use_diagonal=True):
    core = core & active
    required, optional = set(), set()
    for root, private in attachments:
        private &= active
        bare = perfect(private, private, edges)
        if root is None or root not in core:
            if not bare:
                return False, required, optional
            continue
        extra = perfect(private | {root}, private | {root}, edges - {(root, root)})
        if not bare and not extra:
            return False, required, optional
        if not bare:
            if root in required:
                return False, required, optional
            required.add(root)
        elif extra:
            optional.add(root)
    if use_diagonal:
        edges = edges | {(u, u) for u in optional - required}
    ok = perfect(core - required, core - required, edges)
    return ok, required, optional


def random_double():
    rng = Random(205)
    stats = [0, 0, 0, 0]
    for trial in range(1200):
        n = rng.randint(1, 5)
        core = set(range(n))
        upper = 1 if trial % 2 else 4
        edges = {e: rng.randint(1, upper) for e in combinations(core, 2) if rng.randrange(3)}
        attach = []
        offset = n
        for a in range(rng.randint(0, 6)):
            root = rng.choice([None, *core])
            m = rng.randint(1, 4)
            private = set(range(offset, offset + m))
            attach.append((root, private))
            for i in private:
                for j in private:
                    if i < j and (i - j) % 2 and rng.randrange(2):
                        edges[i, j] = rng.randint(1, upper)
                if root is not None and rng.randrange(2):
                    edges[root, i] = rng.randint(1, upper)
            offset += m
        active, tight = equality_graph(edges)
        actual = perfect(active, active, tight)
        shown, required, optional = collapse(core, attach, active, tight)
        assert shown == actual
        for i, val in enumerate((actual, bool(required), bool(optional),
                                 actual and not collapse(core, attach, active, tight, False)[0])):
            stats[i] += val
    print("1,200 random active equality doubles matched; feasible / required / optional / diagonal-essential:", stats)


def weighted_match(n, weights):
    @lru_cache(None)
    def solve(available):
        if not available:
            return 0
        bit = available & -available
        i = bit.bit_length() - 1
        other = available ^ bit
        result = solve(other)
        for j in range(i + 1, n):
            if other & (1 << j) and (i, j) in weights:
                result = max(result, weights[i, j] + solve(other ^ (1 << j)))
        return result

    return solve((1 << n) - 1)


def private_curve(size, internal, port):
    width = max([*internal.values(), *port.values()], default=0)
    possible = [x for x in product(range(width + 1), repeat=size)
                if all(x[u] + x[v] >= d for (u, v), d in internal.items())]
    return [min(sum(x) for x in possible if all(x[v] + k >= d for v, d in port.items()))
            for k in range(width + 1)]


def random_lifts():
    rng = Random(206)
    for _ in range(300):
        size = [rng.randint(1, 4) for _ in range(2)]
        H, roots = [], []
        for s in size:
            H.append({(i, j): rng.randint(1, 4) for i, j in combinations(range(s), 2)
                      if (i - j) % 2 and rng.randrange(2)})
            roots.append({i: rng.randint(1, 4) for i in range(s) if rng.randrange(2)})
        curves = [private_curve(s, h, root) for s, h, root in zip(size, H, roots)]
        fixed_cost = [g[-1] for g in curves]
        floor = [g.index(c) for g, c in zip(curves, fixed_cost)]
        assert [weighted_match(s, h) for s, h in zip(size, H)] == fixed_cost
        q = rng.randint(1, 4)
        d = sum(floor) + q
        oracle = min(a + b + curves[0][min(a, len(curves[0]) - 1)] + curves[1][min(b, len(curves[1]) - 1)]
                     for a, b in product(range(max(d, 4) + 1), repeat=2) if a + b >= d)
        assert oracle == sum(floor) + sum(fixed_cost) + q
        edges = {(0, 1): d}
        offset = 2
        for i in range(2):
            edges.update(((offset + u, offset + v), w) for (u, v), w in H[i].items())
            edges.update(((i, offset + j), w) for j, w in roots[i].items())
            offset += size[i]
        assert weighted_match(offset, edges) >= oracle
    print("300 private weighted matching and regular-core lift comparisons")


def named():
    core = {0, 1, 2}
    edges = {(0, 1): 1, (1, 2): 1, (0, 3): 1, (0, 4): 1, (3, 4): 1}
    attachments = [(0, {3, 4})]
    active, eq = equality_graph(edges)
    assert perfect(active, active, eq)
    assert not collapse(core, attachments, active, eq, False)[0]
    assert collapse(core, attachments, active, eq) == (True, set(), {0})
    # Two leaf attachments require the same pair of root copies.
    active, eq = equality_graph({(0, 1): 1, (0, 2): 1})
    assert not perfect(active, active, eq)
    assert not collapse({0}, [(0, {1}), (0, {2})], active, eq)[0]
    # A single isolated core root outside positive support need not be matched.
    assert collapse({0}, [], set(), set())[0]
    print("Connected-core optional diagonal, incompatible mandatory attachments, and zero labels verified")


if __name__ == "__main__":
    random_double()
    random_lifts()
    named()

