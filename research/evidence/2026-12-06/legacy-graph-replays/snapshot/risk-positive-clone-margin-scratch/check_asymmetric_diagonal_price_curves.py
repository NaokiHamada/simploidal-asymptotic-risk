from fractions import Fraction as Q
from itertools import accumulate, product
from random import Random

from check_asymmetric_tiered_diagonal import directed_transport, feasible_levels, perfect
from check_asymmetric_unit_increment import unit_mincost


def drop_replay(q, triples, t, marginal):
    original, arcs, base = directed_transport(q, triples)
    sites = range(base, base + len(triples))
    assert feasible_levels(original, arcs, sites, (2,) * len(sites))
    prices = tuple(accumulate((0, *marginal)))
    baseline = t - 1
    shifted = [(l + baseline * (i in sites), r + baseline * (i in sites), f, len(marginal))
               for i, (l, r, f, paid) in enumerate(original)]
    local = [prices[baseline + k] - prices[baseline] for k in range(3)]
    assert 0 < local[1] <= local[2] < 2 * local[1]
    modes = {lev for lev in product(range(3), repeat=len(sites))
             if feasible_levels(original, arcs, sites, lev)}
    reference = min(sum(local[k] for k in lev) for lev in modes)
    assert (reference <= (len(sites) - q) * local[2]) == perfect(q, triples)
    best = None
    tested = 0
    for lev in product(range(len(prices)), repeat=len(sites)):
        tested += 1
        reduced = tuple(min(k - baseline, 2) for k in lev)
        feasible = feasible_levels(shifted, arcs, sites, lev)
        assert feasible == (reduced in modes)
        if feasible:
            cost = sum(prices[k] for k in lev)
            best = cost if best is None else min(best, cost)
    assert best == len(sites) * prices[baseline] + reference
    assert feasible_levels(shifted, arcs, sites, (len(marginal),) * len(sites))
    return tested


def convex_replay(rng, case):
    n, hubs = 5, 2
    blocks, expanded = {}, {}
    for i in range(hubs, n):
        if rng.randrange(5):
            slopes = sorted(Q(rng.randrange(8), rng.randint(1, 7)) for _ in range(rng.randint(1, 3)))
            blocks[i] = [(rng.randint(1, 2), slope) for slope in slopes]
            expanded[i] = tuple(slope for length, slope in blocks[i] for _ in range(length))
    diagonal = [(0, 0) if i < hubs else (rng.randrange(3), len(expanded.get(i, ())))
                for i in range(n)]
    edges = {(u, v): rng.randrange(3) for u in range(n) for v in range(n)
             if (u < hubs) != (v < hubs)}
    left, right = [0] * n, [0] * n
    for (u, v), cap in edges.items():
        used = rng.randrange(cap + 1)
        left[u] += used
        right[v] += used
    for i, (free, paid) in enumerate(diagonal):
        used = rng.randrange(free + paid + 1)
        left[i] += used
        right[i] += used
    if case % 5 == 0:
        left[rng.randrange(n)] += 1
        right[rng.randrange(n)] += 1
    data = [(l, r, f, p) for l, r, (f, p) in zip(left, right, diagonal)]
    sites = tuple(expanded)
    prices = {i: tuple(accumulate((0, *marg))) for i, marg in expanded.items()}
    want = min((sum(prices[i][k] for i, k in zip(sites, lev))
                for lev in product(*(range(len(prices[i])) for i in sites))
                if feasible_levels(data, edges, sites, lev)), default=None)
    by_unit = {i: m if len(m) > 1 else m[0] for i, m in expanded.items()}
    assert unit_mincost(data, edges, by_unit) == want
    assert unit_mincost(data, edges, blocks, block_prices=True) == want
    count = 1
    for i in sites:
        count *= len(prices[i])
    return count


if __name__ == '__main__':
    rng = Random(261)
    parity = ((0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0))
    source = tuple(product(range(2), repeat=3))
    replacements = checks = 0
    for t in range(1, 6):
        for case in range(13):
            triples = rng.sample(source, rng.randint(2, 4))
            old, arcs, base = directed_transport(2, triples)
            if not feasible_levels(old, arcs, range(base, len(old)), (2,) * len(triples)):
                assert not perfect(2, triples)
                triples = parity
                replacements += 1
            marginal = [Q(rng.randrange(9), rng.randint(1, 7)) for _ in range(t + 1 + case % 2)]
            marginal[t - 1], marginal[t] = Q(4 + case, 9), Q(case, 11)
            checks += drop_replay(2, triples, t, marginal)
    print(f'65 marginal-drop instances over five positions, {checks} exact cap modes, {replacements} feasible-no replacements')

    levels = sum(convex_replay(rng, case) for case in range(340))
    first, second, fill = 2**144 + 13, 2**151 + 31, 2**138 + 9
    need = first + fill
    data = [(1, 1, 0, 0), (need + 1, need + 1, 0, first + second)]
    edges = {(0, 1): 1, (1, 0): 1}
    blocks = {1: [(first, Q(1, 7)), (second, Q(3, 7))]}
    assert unit_mincost(data, edges, blocks, block_prices=True) == Q(first + 3 * fill, 7)
    print(f'340 convex lists/runs, {levels} reference cap modes, and a 152-bit binary run')
