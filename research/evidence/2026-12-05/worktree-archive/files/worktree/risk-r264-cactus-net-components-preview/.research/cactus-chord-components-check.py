from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

oracle=Path(__file__).resolve().parents[2]/"risk-bounded-cycle-rank-reciprocal-core/.research/directed_oracle.py"
direct=run_path(str(oracle))["direct"]

def bouquet(Ks):
    R,S,free,opened=[0],[0],[0],[0]
    caps={}
    cycles=[]
    all_anchors=[]
    def vertex(r,s,f,o):
        v=len(R)
        R.append(r); S.append(s); free.append(f); opened.append(o)
        return v
    for K in Ks:
        M=K+1
        anchors=tuple(vertex(2*M,2*M,0,2*M) for _ in range(K+1))
        all_anchors+=anchors
        buffers=tuple(vertex(2*M,2*M+1,2*M,0) for _ in range(K))+(0,)
        R[0]+=2*M+K; S[0]+=2*M; free[0]+=2*M
        cycle=[]
        for i,a in enumerate(anchors):
            u,v=buffers[i-1],buffers[i]
            cycle.extend(((u,a,-i),(a,v,-i)))
            for e in ((u,a),(a,u),(a,v),(v,a)):
                caps[e]=M
        cycles.append(cycle)
    return R,S,free,opened,caps,cycles,all_anchors

def aggregate_cycle_offsets(R,S,caps,cycles):
    n=len(R)
    pairs={tuple(sorted(e)) for e in caps}
    for cycle in cycles:
        edges={tuple(sorted((u,v))) for u,v,s in cycle}
        vertices={u for u,v,s in cycle}
        outside=[[] for _ in R]
        for u,v in pairs-edges: outside[u].append(v); outside[v].append(u)
        offsets={u:s for u,v,s in cycle}
        previous={v:s for u,v,s in cycle}
        covered=set()
        for u in sorted(vertices):
            queue=[u]
            reached={u}
            for v in queue:
                for w in outside[v]:
                    if w not in reached:
                        reached.add(w); queue.append(w)
            assert not reached&covered
            covered|=reached
            assert sum(R[v]-S[v] for v in reached)==offsets[u]-previous[u]
        assert covered==set(range(n))

def check(Ks, *, zero_cycle=False):
    R,S,free,opened,caps,cycles,anchors=bouquet(Ks)
    if zero_cycle:
        first = len(R)
        R[0] += 2
        S[0] += 2
        R.extend((2, 2))
        S.extend((2, 2))
        free.extend((0, 0))
        opened.extend((0, 0))
        triangle = [(0, first, 0), (first, first + 1, 0), (first + 1, 0, 0)]
        for u, v, _ in triangle:
            caps[u, v] = caps[v, u] = 1
        cycles.append(triangle)
    spans = (*Ks, 0) if zero_cycle else Ks
    assert sum(max(0,r-s) for r,s in zip(R,S))==sum(Ks)
    aggregate_cycle_offsets(R,S,caps,cycles)
    # Check all closed-anchor combinations at the minimum required number
    # of purchases: monotonicity also covers every lower-budget subset.
    orders=tuple(frozenset(s) for s in combinations(anchors,sum(Ks)))
    sampled=0
    yes=set()
    for t in product(*(tuple(Q(j,2) for j in range(-1,2*k+2)) for k in spans)):
        sampled+=1
        rd,sd=list(R),list(S)
        reduced=caps.copy()
        for tb,cycle in zip(t,cycles):
            for u,v,offset in cycle:
                net=tb+offset
                if net<0: u,v,net=v,u,-net
                rd[u]-=net
                sd[v]-=net
                reduced[u,v]-=net
                reduced[v,u]-=net
        assert rd==sd
        if min((*rd,*reduced.values()))<0: continue
        data=list(zip(rd,sd,free,opened))
        if any(direct(data,reduced,s) for s in orders):
            yes.add(t)
    exact=set(product(*(range(k+1) for k in spans)))
    assert yes==exact,(Ks,yes,exact)
    print(spans, "samples",sampled,"witnessed grid",len(yes),"paid subsets per point",len(orders))

for ks in [(1,1),(1,2),(2,2),(1,1,1),(1,2,1)]:
    check(ks)
check((1, 2), zero_cycle=True)
