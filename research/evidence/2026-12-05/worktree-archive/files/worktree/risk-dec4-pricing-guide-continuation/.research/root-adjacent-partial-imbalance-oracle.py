from itertools import combinations, product
from pathlib import Path
from random import Random

oracle = Path('../risk-dec4-replay-corrected-continuation/.research/root-reciprocal-two-unit-oracle.py')
exec(oracle.read_text(encoding='ascii').split('count = feasible = 0', 1)[0])
rng = Random(190774)
feasible = [0, 0]

for family in range(2):
    for k in range(2600):
        if family == 0:
            a, b = rng.randint(2, 4), rng.randint(2, 4)
            central = a + b
            attach = bool(k % 2)
            n = central + 2 * attach
            s, t = rng.randrange(a), rng.randrange(a, central)
            pairs = list(product(range(a), range(a, central)))
        else:
            n = rng.randint(3, 7)
            s, t = 0, 1
            pairs = list(combinations(range(n), 2))
            attach = False
        caps = [[0] * n for _ in range(n)]
        for u, v in pairs:
            caps[u][v] = caps[v][u] = rng.randint(0, 6)
        imbalance = rng.randint(2, 6)
        direct_capacity = rng.randint(1, imbalance - 1)
        caps[s][t] = caps[t][s] = direct_capacity
        if attach:
            anchor = rng.randrange(central)
            for u, v in [(anchor, central), (anchor, central + 1), (central, central + 1)]:
                caps[u][v] = caps[v][u] = rng.randint(1, 4)
        common = [rng.randint(0, 8) for _ in range(n)]
        diag = [rng.randint(0, 8) for _ in range(n)]
        if family == 1:
            common[t] = sum(caps[t]) - direct_capacity + rng.randint(0, 3)
            diag[t] = common[t] + rng.randint(0, 3)
        rows, cols = common.copy(), common.copy()
        rows[s] += imbalance
        cols[t] += imbalance
        original = direct(caps, rows, cols, diag)
        caps[s][t] = caps[t][s] = 0
        rows[s] -= direct_capacity
        cols[t] -= direct_capacity
        residual = direct(caps, rows, cols, diag)
        assert original == residual, (family, imbalance, direct_capacity, caps, rows, cols, diag)
        feasible[family] += original

print(f'Partial reservation exact in 5,200 cases with C_st<K. Feasible cases by family: {feasible}.')
