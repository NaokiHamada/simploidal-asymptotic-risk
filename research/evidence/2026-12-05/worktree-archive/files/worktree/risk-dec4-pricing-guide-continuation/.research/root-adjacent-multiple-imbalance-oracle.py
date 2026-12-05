from itertools import combinations, product
from pathlib import Path
from random import Random

oracle = Path('../risk-dec4-replay-corrected-continuation/.research/root-reciprocal-two-unit-oracle.py')
exec(oracle.read_text(encoding='ascii').split('count = feasible = 0', 1)[0])
rng = Random(88442026)
verified = [0, 0]
feasible = [0, 0]

for family in range(2):
    for trial in range(2400):
        if family == 0:
            a, b = rng.randint(2, 4), rng.randint(2, 4)
            central = a + b
            attach = bool(trial % 2)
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
            caps[u][v] = caps[v][u] = rng.randint(0, 5)
        imbalance = rng.randint(2, 5)
        caps[s][t] = caps[t][s] = rng.randint(imbalance, imbalance + 3)
        if attach:
            anchor = rng.randrange(central)
            for u, v in [(anchor, central), (anchor, central + 1), (central, central + 1)]:
                caps[u][v] = caps[v][u] = rng.randint(1, 4)
        common = [rng.randint(0, 7) for _ in range(n)]
        diagonal = [rng.randint(0, 8) for _ in range(n)]
        if family == 1:
            common[t] = sum(caps[t]) - caps[t][s] + rng.randint(0, 3)
            diagonal[t] = common[t] + rng.randint(0, 3)
        rows, columns = common.copy(), common.copy()
        rows[s] += imbalance
        columns[t] += imbalance
        original_feasible = direct(caps, rows, columns, diagonal)
        caps[s][t] -= imbalance
        caps[t][s] -= imbalance
        residual_feasible = direct(caps, common, common, diagonal)
        assert original_feasible == residual_feasible, (family, imbalance, caps, common, diagonal)
        verified[family] += 1
        feasible[family] += original_feasible

cycle = [[0,2,0,1],[2,0,2,0],[0,2,0,2],[1,0,2,0]]
assert direct(cycle, [3,2,2,1],[1,2,2,3],[1,0,0,1])
assert cycle[0][3] < 2
print(f'Exact comparisons {verified}; feasible {feasible}. K=2..5. Positive four-cycle with direct capacity too small confirmed.')
