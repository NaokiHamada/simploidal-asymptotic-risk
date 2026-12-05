from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from random import Random

from check_asymmetric_unit_increment import unit_mincost
from directed_oracle import direct, sets


def fixed_interval(margins, arcs, caps, chord):
    data = [(r, c, d, 0) for (r, c), d in zip(margins, caps)]
    if not direct(data, arcs, ()):
        return None
    a, b = chord
    low = unit_mincost(data, arcs, {}, edge_prices={(a, b): 1, (b, a): -1})
    high = -unit_mincost(data, arcs, {}, edge_prices={(a, b): -1, (b, a): 1})
    assert low <= high
    return low, high


def budget_regions(margins, arcs, free, paid, chord):
    sites = [i for i, (a, b) in enumerate(zip(free, paid)) if b is not None and a < b]
    intervals = defaultdict(list)
    for mode in sets(sites):
        caps = [paid[i] if i in mode else a for i, a in enumerate(free)]
        interval = fixed_interval(margins, arcs, caps, chord)
        if interval is not None:
            intervals[len(mode)].append((*interval, mode))
    active = []
    for k in sorted(intervals):
        active.extend(intervals[k])
        pieces = []
        for a, b, mode in sorted(active):
            if pieces and a <= pieces[-1][1]:
                pieces[-1] = pieces[-1][0], max(b, pieces[-1][1])
            else:
                pieces.append((a, b))
        yield k, pieces, active.copy()


def build(rng, n, maxcap, equal, positive, full, zero_free):
    edge = [(i, (i + 1) % n) for i in range(n)]
    arcs = {}
    for u, v in edge:
        a, b = rng.randint(int(positive), maxcap), rng.randint(int(positive), maxcap)
        if a == b == 0:
            a = 1
        arcs[u, v] = a
        arcs[v, u] = b
    row, col = [0] * n, [0] * n
    net = rng.randint(-min(arcs[v, u] for u, v in edge), min(arcs[u, v] for u, v in edge)) if equal else None
    for u, v in edge:
        if equal:
            f = rng.randint(max(0, net), min(arcs[u, v], arcs[v, u] + net))
            b = f - net
        else:
            f, b = rng.randint(0, arcs[u, v]), rng.randint(0, arcs[v, u])
        row[u] += f
        col[v] += f
        row[v] += b
        col[u] += b
    for i in range(n):
        diagonal = rng.randint(0, maxcap)
        row[i] += diagonal
        col[i] += diagonal
    margins = list(zip(row, col))
    free = [0 if zero_free else rng.randint(0, min(r, c)) for r, c in margins]
    paid = [min(r, c) if full else rng.randint(b, min(r, c)) for b, (r, c) in zip(free, margins)]
    return margins, arcs, free, paid, edge[0]


def search(rng, n, trials, **conditions):
    for case in range(trials):
        instance = build(rng, n, 5, **conditions)
        for k, pieces, witness in budget_regions(*instance):
            if len(pieces) > 1:
                print(conditions, f'n={n} case={case} budget={k}', pieces, instance, witness, flush=True)
                return instance, k
    print('NONE', n, conditions, trials, flush=True)
    return None


if __name__ == '__main__':
    choices = [
        dict(equal=False, positive=True, full=False, zero_free=False),
        dict(equal=False, positive=True, full=True, zero_free=True),
        dict(equal=True, positive=True, full=False, zero_free=False),
        dict(equal=True, positive=True, full=True, zero_free=True),
        dict(equal=False, positive=False, full=False, zero_free=False),
    ]
    for choice in choices:
        for n in (3, 4, 5):
            if search(Random(264), n, 1500, **choice) is not None:
                break
