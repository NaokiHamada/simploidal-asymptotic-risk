from itertools import product
from pathlib import Path
from random import Random

oracle = Path('../risk-dec4-replay-corrected-continuation/.research/root-reciprocal-two-unit-oracle.py')
exec(oracle.read_text(encoding='ascii').split('count = feasible = 0', 1)[0])
rng = Random(993152)
feasible = increased = neg = 0

for trial in range(2200):
    nb = rng.randint(2, 3)
    odd = trial % 2
    n = 1 + 4 * nb + 2 * odd
    caps = [[0] * n for _ in range(n)]
    balances = [0] * n
    reserves = []
    source = 0
    for idx in range(nb):
        u, v, w, x = range(1 + 4 * idx, 5 + 4 * idx)
        for j, l in product((source,v), (u,w,x)):
            caps[j][l] = caps[l][j] = rng.randint(1, 5)
        k = 3 if trial % 3 == 0 else rng.randint(1, 4)
        caps[source][u] = caps[u][source] = rng.randint(1, k + 1)
        reserves.append((source, u, min(k, caps[source][u])))
        balances[source] += k
        balances[u] -= k
        source = u
    if odd:
        attach = rng.choice([u for u, _, _ in reserves])
        for i, j in [(attach, n - 2), (attach, n - 1), (n - 2, n - 1)]:
            caps[i][j] = caps[j][i] = rng.randint(1, 3)
    base = [rng.randint(0, 6) for _ in range(n)]
    diagonal = [rng.randint(0, 6) for _ in range(n)]
    rows = [r + max(b, 0) for r, b in zip(base, balances)]
    cols = [r + max(-b, 0) for r, b in zip(base, balances)]
    before = sum(max(r-c, 0) for r,c in zip(rows, cols))
    truth = direct(caps, rows, cols, diagonal)
    feasible += truth
    for u,v,k in reserves:
        caps[u][v] -= k
        caps[v][u] -= k
        rows[u] -= k
        cols[v] -= k
    after = sum(max(r-c, 0) for r,c in zip(rows, cols))
    increased += truth and after > before
    nonnegative = min(*rows, *cols) >= 0
    neg += not nonnegative
    assert truth == (nonnegative and direct(caps, rows, cols, diagonal)), (trial, rows, cols, caps, diagonal)

print(f'2200 partial block-chain modes, {feasible} feasible, {increased} feasible with larger global residual K, {neg} negative-margin rejections.')
