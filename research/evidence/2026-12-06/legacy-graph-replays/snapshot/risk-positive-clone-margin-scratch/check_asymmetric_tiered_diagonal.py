from fractions import Fraction as Q
from itertools import product
from random import Random

from check_asymmetric_unit_increment import reciprocal_support, three_part_disjoint, unit_mincost
from directed_oracle import direct, sets


def directed_transport(q, triples):
    hubs = 2 * q
    data = [(1, 1, 0, 0)] * hubs
    arcs = {}
    for leaf, (x, y, z) in enumerate(triples, hubs):
        data.append((2, 2, 0, 2))
        arcs.update({(x, leaf): 1, (q + y, leaf): 1, (leaf, z): 1, (leaf, q + y): 1})
    return data, arcs, hubs


def feasible_levels(data, arcs, sites, levels):
    bought = dict(zip(sites, levels))
    fixed = [(l, r, f + bought.get(i, 0), 0) for i, (l, r, f, d) in enumerate(data)]
    return direct(fixed, arcs, ())


def perfect(q, triples):
    return any(len(picked) == q and three_part_disjoint(triples, picked)
               for picked in sets(range(len(triples)), q))


def verify_hardness(q, triples, symmetric):
    n = len(triples)
    if symmetric:
        data, arcs, first = reciprocal_support(q, triples, True)
    else:
        data, arcs, first = directed_transport(q, triples)
    sites = range(first, first + n)
    prices = [(0, 2, 3), (0, Q(2, 3), 1), (0, 1, 1)]
    all_open = feasible_levels(data, arcs, sites, [2] * n)
    expected = perfect(q, triples)
    if not all_open:
        assert not expected and not symmetric
        return 1, 1
    best = [None] * len(prices)
    modes = 0
    for levels in product(range(3), repeat=n):
        modes += 1
        if not feasible_levels(data, arcs, sites, levels):
            continue
        for j, (zero, first_fee, second_fee) in enumerate(prices):
            cost = levels.count(1) * first_fee + levels.count(2) * second_fee
            best[j] = cost if best[j] is None else min(best[j], cost)
            if cost <= (n - q) * second_fee:
                assert levels.count(2) == n - q and levels.count(1) == 0
    assert all((opt <= (n - q) * tier[2]) == expected for opt, tier in zip(best, prices))
    return modes, 0


def verify_convex(rng, case):
    hubs, leaves = 2, 3
    n = hubs + leaves
    prices = {}
    for i in range(hubs, n):
        if rng.randrange(4):
            p = Q(rng.randrange(1, 9), rng.randint(1, 5))
            tail = Q(rng.randrange(9), rng.randint(1, 5)) if case % 3 else 0
            prices[i] = p, 2 * p + tail
    diagonal = [(0, 0) if i < hubs else (rng.randrange(3), 2 * int(i in prices)) for i in range(n)]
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
    sites = tuple(prices)
    true_price = {i: (0, *p) for i, p in prices.items()}
    best = min((sum(true_price[i][k] for i, k in zip(sites, lev))
                for lev in product(range(3), repeat=len(sites))
                if feasible_levels(data, edges, sites, lev)), default=None)
    marginal = {i: (p1, p2 - p1) for i, (p1, p2) in prices.items()}
    assert unit_mincost(data, edges, marginal) == best
    return 3**len(sites)


if __name__ == '__main__':
    rng = Random(259)
    special_no = ((0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0))
    data, arcs, first = directed_transport(2, special_no)
    assert feasible_levels(data, arcs, range(first, first + 4), (1,) * 4)
    assert not perfect(2, special_no)
    arcs_expected = {(0, 4): 1, (3, 5): 1, (2, 6): 1, (1, 7): 1,
                     (4, 2): 1, (5, 3): 1, (6, 1): 1, (7, 0): 1}
    assert all(arcs.get(e, 0) >= amount for e, amount in arcs_expected.items())
    assert all(sum(v for (a, b), v in arcs_expected.items() if a == hub) == 1
               and sum(v for (a, b), v in arcs_expected.items() if b == hub) == 1
               for hub in range(first))

    source = tuple(product(range(2), repeat=3))
    directed_cases = [(2, triples) for triples in sets(source) if len(triples) >= 2]
    symmetric_cases = [(2, triples) for triples in sets(source, 4) if len(triples) >= 2]
    source = tuple(product(range(3), repeat=3))
    sample = [(3, rng.sample(source, rng.randint(3, 6))) for case in range(30)]
    directed_cases.extend(sample)
    symmetric_cases.extend(sample)
    for symmetric, cases in [(False, directed_cases), (True, symmetric_cases)]:
        counts = map(sum, zip(*(verify_hardness(q, tri, symmetric) for q, tri in cases)))
        modes, rejected = counts
        print(f'{len(cases)} {"reciprocal" if symmetric else "directed"} 3DM instances, '
              f'{modes} exact mode checks, {rejected} all-open refusals, three price pairs')
    decisions = sum(verify_convex(rng, case) for case in range(400))
    print(f'400 convex-tier exact minimizations, {decisions} reference level assignments')
