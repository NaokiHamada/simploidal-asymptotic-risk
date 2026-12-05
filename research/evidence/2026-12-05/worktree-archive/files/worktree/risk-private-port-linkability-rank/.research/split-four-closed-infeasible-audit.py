from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from random import Random
from runpy import run_path

rank_check = run_path(str(Path(__file__).with_name("private-port-rank-check.py")))
witness, max_flow, network, linkability = (
    rank_check[name] for name in ("witness", "max_flow", "network", "linkability")
)
F = Fraction
counts = Counter()
controls = {}
def check(edges, margin, free, fees):
    size = len(margin) + 1
    upper_root = sum(c for (a, b), c in edges.items() if a == 0)
    lower = tuple(m - a for m, a in zip(margin, free))
    original = defaultdict(int)
    source, sink = 2 * size, 2 * size + 1
    for (a,b), cap in edges.items():
        original[a, size+b] = original[b, size+a] = cap
    for i,(lo,hi) in enumerate(zip(lower,margin),1):
        original[source,i] = lo
        original[size+i,sink] = hi
    original[size,sink] = upper_root
    def feas(exits):
        return max_flow(2*size+2,original | {(i,sink): cap for i,cap in enumerate(exits,1)},source,sink)[0]
    total = sum(lower)
    closed_rank = feas((0,) * len(margin))
    actual = []
    for modes in product(*fees):
        loads = [t for t in range(upper_root+1)
                 if witness(edges,(t,*margin),(0,*(a+k for a,k in zip(free,modes)))) is not None]
        assert bool(loads) == (feas(modes) == total)
        if loads:
            assert loads == list(range(loads[0], loads[-1]+1))
            actual.append((sum(f[k] for f,k in zip(fees,modes)), sum(modes), modes, loads[0],loads[-1]))
    counts["attachments"] += 1
    if closed_rank == total or not actual:
        return
    counts["closed infeasible"] += 1
    assert all(max(m[3], p[3]) <= min(m[4], p[4]) for m, p in combinations(actual, 2))
    base = min(actual)
    for direction, indexed in [(1,4),(-1,3)]:
        origin = direction*base[indexed]
        end = max(direction*m[indexed] for m in actual)
        if end-origin != 3:
            continue
        true_fees = [min(m[0] for m in actual if direction*m[indexed]>=t) for t in range(origin,end+1)]
        assert true_fees[0] == base[0]
        p0,p1,p2,p3 = true_fees
        assert p1+p2 <= p3+p0, (edges,margin,free,fees,base,true_fees)
        assert total-closed_rank==1 and base[1]==1
        units = [i for i, (f,lo) in enumerate(zip(fees,lower),1) for _ in range(min(max(f),lo))]
        assert len(units) == 4
        base_site = next(i for i,k in enumerate(base[2],1) if k)
        b = units.index(base_site)
        rank = linkability(network(edges,margin,(0,*free),direction==1),units)
        r=rank(range(4))
        assert r-rank((b,))==3
        assert r==4
        assert all(rank(subset)==len(subset) for k in range(5) for subset in combinations(range(4),k))
        assert true_fees == [
            min(m[0] for m in actual if m[3] <= direction*t <= m[4])
            for t in range(origin,end+1)
        ]
        groups = [tuple(j for j,s in enumerate(units) if s == i and j!=b) for i in sorted(set(units))]
        split = next(g for g in groups if len(g)==1)
        left = tuple(sum(units[j]==i for j in (*split,b)) for i in range(1,size))
        right = tuple(sum(units[j]==i for j in range(4) if j not in split) for i in range(1,size))
        cost_left,cost_right = (sum(f[k] for f,k in zip(fees,v)) for v in (left,right))
        assert (cost_left,2,left) in tuple(m[:3] for m in actual)
        assert (cost_right,3,right) in tuple(m[:3] for m in actual)
        assert cost_left+cost_right == p0+p3
        a,c,d = p1-p0,p2-p0,p3-p0
        unit,pair = ((0,a),(0,c-a,d-a)) if c>=2*a else ((0,d-c),(0,a,c))
        assert [min(unit[i]+pair[t-i] for i in range(2) if 0<=t-i<3) for t in range(4)] == [0,a,c,d]
        kind=(direction,r,max(fees[base_site-1])==2)
        counts[kind]+=1
        controls.setdefault(kind,(edges,margin,free,fees,base,true_fees))

for sizes in [(1,1,1,1),(2,1,1),(2,2)]:
    margins=tuple(sizes)
    n=len(sizes)+2
    graph={(0,1):3}|{(1,i):d for i,d in enumerate(margins,2)}
    cost=[{0:F(0)}]+[{j:F(2*i+j,3) for j in range(1,d+1)}|{0:F(0)} for i,d in enumerate(margins)]
    check(graph,(sum(margins)-1,*margins),(0,)*(n-1),cost)
    graph={(a+1,b+1):c for (a,b),c in graph.items()}|{(0,1):3}
    check(graph,(3,sum(margins)-1,*margins),(0,)*n,[{0:F(0)},*cost])

rng=Random(120416)
for _ in range(2500):
    shape = rng.choice([(1,1,1,1),(2,1,1),(2,2)])
    n = len(shape)+1
    edges={edge:rng.randrange(1,5) for edge in combinations(range(n),2) if rng.randrange(3)}
    if not any(a==0 for a,b in edges):
        continue
    degrees=[0]*n
    for (i,j),cap in edges.items():
        k=rng.randrange(cap+1)
        degrees[i]+=k
        degrees[j]+=k
    free=tuple(rng.randrange(2) for _ in shape)
    base_site = rng.randrange(1,n)
    margin=tuple(max(1,min(sum(c for edge,c in edges.items() if i in edge),degrees[i])+free[i-1]+(i==base_site))
                 for i in range(1,n))
    fees=tuple({0:F(0),(maxval):F(rng.randrange(9),rng.randrange(1,5))} for maxval in shape)
    for f in fees:
        if 2 in f and rng.randrange(2):
            f[1]=f[2]*F(rng.randrange(5),4)
            if f[1]>f[2]: f[1]=f[2]
    check(edges,margin,free,fees)
print(counts)
for key,value in sorted(controls.items()):
    print(key,value)

