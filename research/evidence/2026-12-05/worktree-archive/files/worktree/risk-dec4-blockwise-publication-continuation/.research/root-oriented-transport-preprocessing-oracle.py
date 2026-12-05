from itertools import product
from pathlib import Path
from random import Random

oracle = Path('../risk-dec4-replay-corrected-continuation/.research/root-reciprocal-two-unit-oracle.py')
exec(oracle.read_text(encoding='ascii').split('count = feasible = 0', 1)[0])
rng = Random(285411)
passed = [0,0]

for k in range(2400):
    n = 6
    caps = [[0] * n for _ in range(n)]
    for offset in (0,3):
        for a,b in [(0,1),(1,2),(2,0)]:
            caps[offset+a][offset+b] = rng.randint(1,4)
            caps[offset+b][offset+a] = rng.randint(0,4)
    for u,v in product(range(3),range(3,6)):
        caps[u][v] = rng.randint(0,6)
    r = [rng.randint(0,5) for _ in range(n)]
    s = r.copy()
    for offset in (0,3):
        i,j = rng.sample(range(offset,offset+3),2)
        d = rng.randint(1,3)
        r[i] += d
        s[j] += d
    diag = [rng.randint(0,6) for _ in range(n)]
    truth = direct(caps,r,s,diag)
    for u,v in product(range(3),range(3,6)):
        caps[u][v] = 0
    assert truth == direct(caps,r,s,diag), (k,r,s,diag,caps)
    passed[0] += truth

for k in range(2400):
    n = 7
    caps = [[0] * n for _ in range(n)]
    flip = bool(k % 2)
    edges = list(product(range(2),range(2,4)))
    for u,v in edges:
        small = rng.randint(1,4)
        large = small + rng.randint(0,4)
        caps[u][v],caps[v][u] = (small,large) if flip else (large,small)
    for u,v in [(0,4),(4,5),(5,6),(4,6)]:
        caps[u][v] = rng.randint(1,4)
        caps[v][u] = rng.randint(1,4)
    r = [rng.randint(0,5) for _ in range(n)]
    s = r.copy()
    i,j = rng.sample(range(4,7),2)
    d = rng.randint(1,3)
    r[i] += d
    s[j] += d
    diag = [rng.randint(0,6) for _ in range(n)]
    truth = direct(caps,r,s,diag)
    for u,v in edges:
        caps[u][v] = caps[v][u] = min(caps[u][v],caps[v][u])
    assert truth == direct(caps,r,s,diag), (k,r,s,diag,caps)
    passed[1] += truth

assert direct([[0,1],[0,0]],[2,1],[1,2],[1,1])
assert not direct([[0,0],[0,0]],[2,1],[1,2],[1,1])
print(f'4,800 exact fixed-mode cases (two pruning families), feasible {passed}; nonzero-SCC-sum counterexample reproduced.')
