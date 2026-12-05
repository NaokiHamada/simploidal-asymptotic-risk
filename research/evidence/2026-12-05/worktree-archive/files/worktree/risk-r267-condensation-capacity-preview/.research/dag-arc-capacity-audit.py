from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path

root=Path(__file__).resolve().parents[2]
oracle=root/"risk-bounded-cycle-rank-reciprocal-core/.research/directed_oracle.py"
direct=run_path(str(oracle))["direct"]
stats=Counter()

def closures(n,arcs):
    reachable=[{v} for v in range(n)]
    for u,v in arcs: reachable[u].add(v)
    for w in range(n):
        for u in range(n):
            if w in reachable[u]: reachable[u]|=reachable[w]
    return reachable

def relax(n,caps,R,S):
    positive=[e for e,c in caps.items() if c]
    reach=closures(n,positive)
    reps=[min(v for v in reach[u] if u in reach[v]) for u in range(n)]
    vertices=sorted(set(reps))
    delta={v:sum(R[u]-S[u] for u,w in enumerate(reps) if w==v) for v in vertices}
    aggregate=defaultdict(int)
    for (u,v),c in caps.items():
        if c and reps[u]!=reps[v]: aggregate[reps[u],reps[v]]+=c
    vertices_reach={u:{reps[v] for v in reach[u]} for u in vertices}
    cheap={}
    for u,v in aggregate:
        upstream=sum(delta[w] for w in vertices if u in vertices_reach[w])
        downstream=-sum(delta[w] for w in vertices_reach[v])
        if min(upstream,downstream)<0:
            return reps,None,None
        cheap[u,v]=min(upstream,downstream,aggregate[u,v])
    maxima={}
    found=False
    for flows in product(*(range(c+1) for c in cheap.values())):
        b={u:0 for u in vertices}
        for (u,v),x in zip(cheap,flows):
            b[u]+=x; b[v]-=x
        if b==delta:
            found=True
            for edge,x in zip(cheap,flows):
                maxima[edge]=max(x,maxima.get(edge,0))
    return reps,cheap,maxima if found else None

def D(caps):
    return sum(abs(caps.get((u,v),0)-caps.get((v,u),0))
               for u,v in {tuple(sorted(e)) for e in caps})

def remaining(caps,reps,maxima):
    return {(u,v):min(c,maxima.get((reps[u],reps[v]),0)) if reps[u]!=reps[v] else c
            for (u,v),c in caps.items()}

def check(caps,R,S,tiers,fixed_arc=None):
    reps,cheap,m=relax(len(R),caps,R,S)
    reduced=remaining(caps,reps,m) if m is not None else None
    if reduced is not None:
        assert D(reduced)<=D(caps)
        stats["strictly diminished D"]+=D(reduced)<D(caps)
        assert {e for e,c in caps.items() if c and caps.get(e[::-1],0)}=={
            e for e,c in reduced.items() if c and reduced.get(e[::-1],0)}
    for d in product(*tiers):
        direct_data=list(zip(R,S,d,[0]*len(R)))
        literal=direct(direct_data,caps,())
        transformed=reduced is not None and direct(direct_data,reduced,())
        assert transformed==literal,(caps,R,S,d,cheap,m)
        stats["fixed mode comparisons"]+=1
        stats["feasible comparisons"]+=literal
        if fixed_arc is not None and m is not None:
            u,v=fixed_arc
            for x in (Q(0),Q(1,2),Q(1),Q(3,2),Q(2)):
                def pins(cap):
                    if x>cap.get((u,v),0) or x>min(R[u],S[v]): return False
                    r,s=list(R),list(S)
                    r[u]-=x; s[v]-=x
                    return direct(list(zip(r,s,d,[0]*len(r))),cap|{(u,v):0},())
                assert pins(caps)==pins(reduced)
                stats["exact pinned real chord comparisons"]+=1
    stats["instances"]+=1

wide=(1<<160)+1
# Bottleneck on B→T improves on the ancestor/descendant upper bound for A→B.
square={(0,1):wide,(0,2):wide,(1,3):1,(2,3):wide}
R=(4,1,1,1); S=(1,1,1,4)
_,cheap,exact=relax(4,square,R,S)
assert cheap[0,1]==3 and exact[0,1]==1
check(square,R,S,((0,1),)*4,(0,1))
# Aggregate relaxation can be feasible but ignore a stricter vertex-level cap.
two={(0,1):1,(1,0):1,(0,2):wide,(1,2):wide}
R=(1,3,1); S=(1,1,3)
reps,cheap,exact=relax(3,two,R,S)
assert reps==[0,0,2] and exact[0,2]==2 and R[0]==1
check(two,R,S,((0,1),)*3,(0,2))
# An original chord vanishes; it remains identically zero in original coords.
triangle={(0,1):3,(1,2):1,(0,2):3}
R=(1,2,1); S=(1,1,2)
reps,cheap,exact=relax(3,triangle,R,S)
assert exact[0,2]==0 and exact[1,2]==1
check(triangle,R,S,((0,1),)*3,(0,2))
# Coupled aggregate divergence can force an arc to zero despite both reachability cuts allowing one.
zero_exact={(0,2):1,(1,3):1,(0,3):wide}
R=(2,2,1,1); S=(1,1,2,2)
_,cheap,exact=relax(4,zero_exact,R,S)
assert cheap[0,3]==1 and exact[0,3]==0
check(zero_exact,R,S,((0,1),)*4,(0,3))
# Distinct necessary tests: negative cut versus nonnegative cuts but bad cap.
assert relax(2,{(0,1):3},(1,2),(2,1))[1] is None
assert relax(2,{(0,1):1},(3,1),(1,3))[1:]==({(0,1):1},None)
check({(0,1):1},(3,1),(1,3),((0,1),)*2)

rng=Random(120430)
for no in range(150):
    caps={(0,1):rng.randrange(1,4),(1,0):rng.randrange(1,4),
          (2,3):rng.randrange(1,4),(3,2):rng.randrange(1,4),
          (0,2):rng.randrange(1,4),(1,3):rng.randrange(1,4),
          (2,4):rng.randrange(1,4),(3,4):rng.randrange(1,4)}
    if no%2: caps[1,4]=rng.randrange(1,4)
    x={e:rng.randrange(c+1) for e,c in caps.items()}
    x.update({(v,v):rng.randrange(3) for v in range(5)})
    R=[sum(xv for (u,v),xv in x.items() if u==i) for i in range(5)]
    S=[sum(xv for (u,v),xv in x.items() if v==i) for i in range(5)]
    if no%3==0 and R[0]>0: R[0]-=1; R[4]+=1
    tiers=[(0,rng.randrange(1,3)) if v in (0,1,2,4) else (rng.randrange(3),) for v in range(5)]
    check(caps,tuple(R),tuple(S),tiers,(1,3))
print(stats)
