from pathlib import Path
from itertools import product
from random import Random

src = Path('../risk-dec4-replay-corrected-continuation/.research/root-reciprocal-two-unit-oracle.py').read_text(encoding='ascii')
exec(src.split('count = feasible = 0', 1)[0])

rng = Random(77033)
feasible = 0
different = 0
for k in range(3200):
    a, b = rng.randint(2, 4), rng.randint(2, 4)
    n0 = a + b
    attach = bool(k % 2)
    n = n0 + 2 * attach
    capacities = [[0] * n for _ in range(n)]
    s, t = rng.randrange(a), rng.randrange(a, n0)
    for u, v in product(range(a), range(a, n0)):
        capacities[u][v] = capacities[v][u] = rng.randint(0, 3)
    capacities[s][t] = capacities[t][s] = rng.randint(1, 4)
    if attach:
        anchor = rng.randrange(n0)
        for u, v in [(anchor, n0), (anchor, n0 + 1), (n0, n0 + 1)]:
            capacities[u][v] = capacities[v][u] = rng.randint(1, 4)
    common = [rng.randint(0, 5) for _ in range(n)]
    rows = common.copy()
    cols = common.copy()
    rows[s] += 1
    cols[t] += 1
    diagonals = [rng.randint(0, 5) for _ in range(n)]
    original = direct(capacities, rows, cols, diagonals)
    capacities[s][t] -= 1
    capacities[t][s] -= 1
    reserve_direct = direct(capacities, common, common, diagonals)
    assert original == reserve_direct, (k, capacities, rows, cols, diagonals)
    feasible += original
    different += attach and original

triangle = [[0, 1, 1], [1, 0, 1], [1, 1, 0]]
assert direct(triangle, [2, 1, 1], [1, 1, 2], [0, 0, 0])
triangle[0][2] -= 1
triangle[2][0] -= 1
assert not direct(triangle, [1, 1, 1], [1, 1, 1], [0, 0, 0])
assert direct(triangle, [1, 1, 1], [1, 1, 1], [1, 0, 0])
print(f'3200 direct-reservation comparisons, {feasible} feasible incl {different} with attached odd block. Triangle exclusion reproduced.')
