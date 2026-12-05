from fractions import Fraction as F
from itertools import combinations, product
from random import Random

from tools.risk_research.robust_box_charts import box_rounding_relaxation

rng = Random(1202140500)
den = 4

def active_solution(active):
    mat = [list(row) + [rhs] for row, rhs in active]
    m = len(mat)
    for col in range(m):
        pivot = next((i for i in range(col, m) if mat[i][col]), None)
        if pivot is None:
            return None
        mat[col], mat[pivot] = mat[pivot], mat[col]
        norm = mat[col][col]
        mat[col] = [v / norm for v in mat[col]]
        for i in range(m):
            if i != col and mat[i][col]:
                scale = mat[i][col]
                mat[i] = [a - scale*b for a,b in zip(mat[i],mat[col])]
    return tuple(row[-1] for row in mat)

def primal(n, gain, baseline, domain, k):
    planes = []
    for i in range(n):
        plus = tuple(F(j == i) for j in range(n+1))
        planes.append((plus, F(1)))
        planes.append((tuple(-a for a in plus), F(0)))
    planes.append(((F(1),)*n+(F(0),), F(k)))
    for w in domain:
        eff = tuple(sum(p*g for p,g in zip(w,col)) for col in zip(*gain))
        floor = sum(p*s for p,s in zip(w,baseline))
        planes.append((tuple(-v for v in eff)+(F(-1),), -floor))
    best = None
    for active in combinations(planes, n+1):
        res = active_solution(active)
        if res is not None and all(sum(a*x for a,x in zip(row,res)) <= rhs for row,rhs in planes):
            best = res[-1] if best is None else min(best,res[-1])
    return best

count = 0
for charts in range(1, 7):
    matches = 0
    grid = [
        tuple(F(a, den) for a in (*prefix, den - sum(prefix)))
        for prefix in product(range(den + 1), repeat=charts - 1)
        if sum(prefix) <= den
    ]
    for i in range(16):
        center = rng.choice(grid)
        lo = tuple(F(rng.randrange(int(den*x)+1),den) for x in center)
        hi = tuple(F(rng.randrange(int(den*x), den+1),den) for x in center)
        domain = [
            p for p in grid
            if all(x<=y<=z for x,y,z in zip(lo,p,hi))
            and sum(y in (x,z) for x,y,z in zip(lo,p,hi)) >= charts - 1
        ]
        n = i % 4
        gain = tuple(tuple(F(rng.randrange(7),rng.randrange(1,5)) for _ in range(n)) for _ in range(charts))
        baseline = tuple(sum(row,F(rng.randrange(6),3)) for row in gain)
        for k in range(n+1):
            expected = primal(n,gain,baseline,domain,k)
            observed, w = box_rounding_relaxation(baseline,gain,lo,hi,k,work_limit=1_000_000)
            weighted_baseline = sum(p*s for p,s in zip(w,baseline))
            values = sorted((sum(a*b for a,b in zip(w,col)) for col in zip(*gain)),reverse=True)
            assert all(x<=y<=z for x,y,z in zip(lo,w,hi)) and sum(w)==1
            assert expected == observed == weighted_baseline - sum(values[:k]), (charts,n,k,expected,observed,w)
            count += 1
            matches += 1
    print(f"{charts} charts: {matches} matches", flush=True)
print(f"{count} exact primal LP comparisons in 96 probability boxes")

