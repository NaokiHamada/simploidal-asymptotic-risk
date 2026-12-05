from pathlib import Path
from random import Random

oracle = Path('../risk-dec4-replay-corrected-continuation/.research/root-reciprocal-two-unit-oracle.py')
exec(oracle.read_text(encoding='ascii').split('count = feasible = 0', 1)[0])
rng = Random(113857)
feasible = transit = negative = 0

for trial in range(2600):
    nb = rng.randint(2, 4)
    with_odd = trial % 2
    n = 1 + 3 * nb + 2 * with_odd
    caps = [[0] * n for _ in range(n)]
    balances = [0] * n
    reserves = []
    articulation = 0
    for idx in range(nb):
        u, v, w = 1 + 3 * idx, 2 + 3 * idx, 3 + 3 * idx
        k = 2 if trial % 3 == 0 else rng.randint(1, 4)
        for j, l in [(articulation, u), (u, v), (v, w), (w, articulation)]:
            caps[j][l] = caps[l][j] = rng.randint(1, 5)
        caps[articulation][u] = caps[u][articulation] = rng.randint(k, k + 2)
        reserves.append((articulation, u, k))
        balances[articulation] += k
        balances[u] -= k
        articulation = u
    if with_odd:
        attach = rng.choice([u for u, _, _ in reserves])
        for i, j in [(attach, n - 2), (attach, n - 1), (n - 2, n - 1)]:
            caps[i][j] = caps[j][i] = rng.randint(1, 3)
    base = [rng.randint(0, 6) for _ in range(n)]
    diagonal = [rng.randint(0, 6) for _ in range(n)]
    rows = [r + max(b, 0) for r, b in zip(base, balances)]
    cols = [r + max(-b, 0) for r, b in zip(base, balances)]
    truth = direct(caps, rows, cols, diagonal)
    feasible += truth
    transit += truth and any(balances[u] == 0 for u, _, _ in reserves[1:])
    for u, v, k in reserves:
        caps[u][v] -= k
        caps[v][u] -= k
        rows[u] -= k
        cols[v] -= k
    assert rows == cols
    nonnegative = min(rows) >= 0
    negative += not nonnegative
    assert truth == (nonnegative and direct(caps, rows, cols, diagonal)), (trial, rows, caps, diagonal)

print(f'2,600 exact block-chain transport comparisons, {feasible} feasible, {transit} feasible with zero-imbalance transit articulation, {negative} rejected by a negative reserved margin.')
