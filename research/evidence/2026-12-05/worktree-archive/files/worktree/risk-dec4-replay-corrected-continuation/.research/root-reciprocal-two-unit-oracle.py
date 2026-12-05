from collections import deque
from itertools import combinations, product
from random import Random

def max_flow(capacities, row_caps, column_caps):
    n = len(row_caps)
    source, sink = 2 * n, 2 * n + 1
    residual = [[0] * (sink + 1) for _ in range(sink + 1)]
    for i, row in enumerate(capacities):
        residual[source][i] = row_caps[i]
        residual[n + i][sink] = column_caps[i]
        for j, value in enumerate(row):
            residual[i][n + j] = value
    total = 0
    while True:
        prev = [-1] * (sink + 1)
        prev[source] = source
        queue = deque([source])
        while queue and prev[sink] < 0:
            u = queue.popleft()
            for v, capacity in enumerate(residual[u]):
                if capacity and prev[v] < 0:
                    prev[v] = u
                    queue.append(v)
        if prev[sink] < 0:
            return total
        path = []
        v = sink
        while v != source:
            u = prev[v]
            path.append((u, v))
            v = u
        flow = min(residual[u][v] for u, v in path)
        total += flow
        for u, v in path:
            residual[u][v] -= flow
            residual[v][u] += flow

def direct(offdiag, r, c, diagonals):
    caps = [list(row) for row in offdiag]
    for i, value in enumerate(diagonals):
        caps[i][i] = value
    return sum(r) == sum(c) == max_flow(caps, r, c)

def reduced(offdiag, r, c, diagonals):
    lowers = [max(0, x - d) for x, d in zip(r, diagonals)]
    return sum(lowers) == max_flow(offdiag, lowers, c)

count = feasible = 0
edges = list(combinations(range(4), 2))
for subset in range(1 << len(edges)):
    support = [[0] * 4 for _ in range(4)]
    for j, (u, v) in enumerate(edges):
        support[u][v] = support[v][u] = (subset >> j) & 1
    for margins in product(range(3), repeat=4):
        for diagonals in product(range(2), repeat=4):
            truth = direct(support, margins, margins, diagonals)
            assert truth == reduced(support, margins, margins, diagonals), (subset, margins, diagonals)
            feasible += truth
            count += 1
print(f'Exhaustive four-vertex symmetric cases {count}, feasible {feasible}.')

rng = Random(3251)
priced = 0
for _ in range(700):
    n = rng.randint(2, 5)
    offdiag = [[0] * n for _ in range(n)]
    for i, j in combinations(range(n), 2):
        offdiag[i][j] = offdiag[j][i] = rng.randint(0, 4)
    margins = [rng.randint(0, 8) for _ in range(n)]
    options = []
    for margin in margins:
        free = rng.randint(0, margin)
        p = rng.randint(0, 9)
        tiers = [(free, 0)]
        if rng.randrange(4):
            tiers.append((free + 1, p))
        if rng.randrange(4):
            tiers.append((free + 2, p + rng.randint(0, 9)))
        options.append(tiers)
    direct_best = lower_best = None
    for selected in product(*options):
        priced += 1
        caps, fees = zip(*selected)
        cost = sum(fees)
        if direct(offdiag, margins, margins, caps):
            direct_best = cost if direct_best is None else min(direct_best, cost)
        if reduced(offdiag, margins, margins, caps):
            lower_best = cost if lower_best is None else min(lower_best, cost)
    assert direct_best == lower_best, (offdiag, margins, options)
print(f'700 additional priced instances; {priced} fixed tier modes.')

offdiag = [[0, 2], [1, 0]]
assert reduced(offdiag, [2, 2], [2, 2], [0, 2])
assert not direct(offdiag, [2, 2], [2, 2], [0, 2])
assert direct(offdiag, [2, 2], [2, 2], [1, 2])
offdiag = [[0, 1], [1, 0]]
assert reduced(offdiag, [2, 1], [1, 2], [2, 0])
assert not direct(offdiag, [2, 1], [1, 2], [2, 0])
assert direct(offdiag, [2, 1], [1, 2], [2, 1])
print('Both asymmetric boundary controls reproduced.')
