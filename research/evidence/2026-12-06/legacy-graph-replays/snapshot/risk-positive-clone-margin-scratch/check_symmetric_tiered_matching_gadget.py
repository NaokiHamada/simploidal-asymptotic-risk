from fractions import Fraction as Q
from itertools import product
from random import Random

from check_asymmetric_tiered_diagonal import feasible_levels
from check_capacity_profiles_full_open import test_shore
from directed_oracle import sets


def gadget(first, second):
    L, A, B, W = range(4)
    a = second / 2
    edges = [(A, B, 0), (A, L, a), (B, L, a), (A, W, first - a), (B, W, first - a)]
    best = {}
    for chosen in sets(edges):
        degree = [0] * 4
        for u, v, _ in chosen:
            degree[u] += 1
            degree[v] += 1
        if degree[A] != 1 or degree[B] != 1 or degree[W] > 1:
            continue
        cost = sum(w for u, v, w in chosen)
        d = degree[L]
        best[d] = min(best.get(d, cost), cost)
    assert best == {0: 0, 1: first, 2: second}
    return best


def check_case(hubs, vectors, leaves):
    m = len(hubs)
    data = [(h, h, 0, 0) for h in hubs]
    arcs, sites, prices = {}, [], []
    for i, ((r, free, prices_i), caps) in enumerate(zip(leaves, vectors), m):
        data.append((r, r, free, 2 if prices_i else 0))
        if prices_i:
            sites.append(i)
            prices.append((0, *prices_i))
        for j, cap in enumerate(caps):
            arcs[i, j] = arcs[j, i] = cap
    exact = min((sum(p[k] for p, k in zip(prices, levels))
                 for levels in product(range(3), repeat=len(sites))
                 if feasible_levels(data, arcs, sites, levels)), default=None)
    uppers = [min(r, sum(caps)) for (r, free, p), caps in zip(leaves, vectors)]
    if not test_shore(hubs, vectors, uppers, False):
        assert exact is None
        return 3**len(sites)

    states = {(0,) * m: 0}
    for (r, free, p), caps in zip(leaves, vectors):
        lower = max(0, r - free)
        local_cost = gadget(*p) if p is not None else {0: 0}
        nxt = {}
        for load in product(*(range(cap + 1) for cap in caps)):
            fee = local_cost.get(lower - sum(load))
            if fee is None:
                continue
            for prefix, score in states.items():
                reached = tuple(x + y for x, y in zip(prefix, load))
                if any(a > b for a, b in zip(reached, hubs)):
                    continue
                nxt[reached] = min(nxt.get(reached, score + fee), score + fee)
        states = nxt
    assert min(states.values(), default=None) == exact
    return 3**len(sites)


if __name__ == '__main__':
    rng = Random(260)
    modes = 0
    for sample in range(250):
        h = rng.randint(1, 3)
        n = rng.randint(1, 4)
        hubs = tuple(rng.randrange(5) for j in range(h))
        vectors = [tuple(rng.randrange(3) for j in range(h)) for i in range(n)]
        leaves = []
        for i in range(n):
            first = Q(rng.randint(1, 12), rng.randint(1, 6))
            p = (first, first * rng.choice((1, Q(5, 4), Q(3, 2), Q(7, 4), 2))) if sample % 4 or i else None
            leaves.append((rng.randrange(6), rng.randrange(4), p))
        modes += check_case(hubs, vectors, leaves)
    print(f'250 symmetric equal-clone instances, {modes} transport level modes')
