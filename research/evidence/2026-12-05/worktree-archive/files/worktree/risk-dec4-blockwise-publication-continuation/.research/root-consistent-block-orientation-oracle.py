from itertools import product
from pathlib import Path
from random import Random

oracle = Path('../risk-dec4-replay-corrected-continuation/.research/root-reciprocal-two-unit-oracle.py')
exec(oracle.read_text(encoding='ascii').split('count = feasible = 0', 1)[0])
rng = Random(11236)
feasible = one_way = bridge_transfers = 0

for k in range(3200):
    n = 6 if k % 2 else 4
    caps = [[0] * n for _ in range(n)]
    any_one_way = False
    reverse = bool(k % 4 >= 2)
    for u,v in product(range(2), range(2,4)):
        lower = rng.randint(0, 4)
        higher = lower + rng.randint(0, 4)
        caps[u][v], caps[v][u] = (lower,higher) if reverse else (higher,lower)
        any_one_way |= lower == 0 < higher
    if n == 6:
        a = rng.randrange(4)
        for u,v in [(a,4),(a,5),(4,5)]:
            caps[u][v] = caps[v][u] = rng.randint(1, 4)
    margins = [rng.randint(0, 7) for _ in range(n)]
    diagonal = [rng.randint(0, 5) for _ in range(n)]
    original = direct(caps, margins, margins, diagonal)
    minima = [[min(caps[u][v], caps[v][u]) for v in range(n)] for u in range(n)]
    assert original == direct(minima, margins, margins, diagonal), (k, caps, margins, diagonal)
    feasible += original
    one_way += original and any_one_way
    bridge_transfers += original and n == 6

mixed = [[0,0,2,1],[0,0,1,2],[1,2,0,0],[2,1,0,0]]
minima = [[min(mixed[u][v], mixed[v][u]) for v in range(4)] for u in range(4)]
assert direct(mixed, [3]*4, [3]*4, [0]*4)
assert not direct(minima, [3]*4, [3]*4, [0]*4)
print(f'3200 exact orientation cases, {feasible} feasible, {one_way} feasible with one-way support, {bridge_transfers} feasible with attached odd blocks. Positive mixed-direction obstruction exact.')
