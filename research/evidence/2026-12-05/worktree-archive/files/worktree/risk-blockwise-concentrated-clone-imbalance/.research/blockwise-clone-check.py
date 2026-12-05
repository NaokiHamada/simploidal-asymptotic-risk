from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

counts = Counter()

def max_flow(size,arcs,s,t):
    cap=[defaultdict(int) for _ in range(size)]
    for (u,v),x in arcs.items():
        cap[u][v]+=x
        cap[v][u]+=0
    sent=0
    while True:
        start={s:None}
        queue=deque([s])
        while queue and t not in start:
            u=queue.popleft()
            for v,x in cap[u].items():
                if x and v not in start:
                    start[v]=u
                    queue.append(v)
        if t not in start:
            residual={(u,v):x for u,row in enumerate(cap) for v,x in row.items() if x}
            return sent,residual
        route=[]
        v=t
        while v!=s:
            u=start[v]; route.append((u,v)); v=u
        amount=min(cap[u][v] for u,v in route)
        for u,v in route:
            cap[u][v]-=amount
            cap[v][u]+=amount
        sent+=amount

def clone(rows, cols, caps, diagonal):
    n = len(rows)
    if sum(rows) != sum(cols): return None
    src, sink = 2*n, 2*n+1
    network = {(src,i):k for i,k in enumerate(rows)}
    network.update({(n+i,sink):k for i,k in enumerate(cols)})
    cells = caps | {(i,i):k for i,k in enumerate(diagonal)}
    network.update({(i,n+j):c for (i,j),c in cells.items()})
    sent, residual = max_flow(2*n+2,network,src,sink)
    if sent != sum(rows): return None
    return {(i,j):residual.get((n+j,i),0) for i,j in cells}

def reciprocal(edges):
    return {(u,v):x for (a,b),x in edges.items() for u,v in ((a,b),(b,a))}

def margins(flow,n):
    return (tuple(sum(v for (a,_),v in flow.items() if a==i) for i in range(n)),
            tuple(sum(v for (_,b),v in flow.items() if b==i) for i in range(n)))

def block_components(edges,n):
    # Independent tiny oracle: cycle edge sets are exactly the generators of blocks.
    graph=[set() for _ in range(n)]
    representative={e:e for e in edges}
    for a,b in edges:
        graph[a].add(b); graph[b].add(a)
    def root(e):
        while representative[e]!=e: e=representative[e]
        return e
    def visit(start,path):
        u=path[-1]
        for v in graph[u]:
            if v==start:
                if len(path)>2:
                    cycle=[tuple(sorted((x,y))) for x,y in zip(path,(path+[start])[1:])]
                    r=root(cycle[0])
                    for edge in cycle[1:]:
                        representative[root(edge)]=r
            elif v>start and v not in path:
                visit(start,[*path,v])
    for i in range(n): visit(i,[i])
    blocks=defaultdict(set)
    for e in edges: blocks[root(e)].add(e)
    return list(blocks.values())

def reduction(edges,R,S):
    n=len(R)
    delta=[r-s for r,s in zip(R,S)]
    blocks=block_components(edges,n)
    new_caps=reciprocal(edges)
    new_rows=list(R)
    new_cols=list(S)
    fixed={}
    tested_sums=[0]*n
    active=Counter()
    for block in blocks:
        members=set().union(*map(set,block))
        graph=[set() for _ in range(n)]
        for i,j in set(edges)-block: graph[i].add(j); graph[j].add(i)
        divergences={}
        seen=set()
        for root in members:
            queue=[root]
            reached={root}
            for v in queue:
                for u in graph[v]-reached: reached.add(u); queue.append(u)
            assert not reached&seen
            seen|=reached
            b=sum(delta[v] for v in reached)
            tested_sums[root]+=b
            if b: divergences[root]=b
        if not divergences: continue
        assert len(divergences)==2
        source=max(divergences,key=divergences.get)
        sink=min(divergences,key=divergences.get)
        K=divergences[source]
        edge=tuple(sorted((source,sink)))
        assert edge in block and K==-divergences[sink] and K<=edges[edge]
        tags={source:0}
        queue=[source]
        adj=reciprocal(dict.fromkeys(block,1))
        for v in queue:
            for a,b in adj:
                if a!=v: continue
                if b in tags: assert tags[b]!=tags[v]
                else: tags[b]=1-tags[v]; queue.append(b)
        active[source]+=1
        active[sink]+=1
        fixed[source,sink]=K
        new_rows[source]-=K
        new_cols[sink]-=K
        new_caps[source,sink]-=K
        new_caps[sink,source]-=K
    assert tested_sums==delta
    assert new_rows==new_cols
    return fixed,tuple(new_rows),new_caps,active

def compare(edges,R,S,offers,expected=None):
    cap=reciprocal(edges)
    fixed,common,residual,active=reduction(edges,R,S)
    zero_transit=any(count>1 and R[v]==S[v] and common[v]<R[v] for v,count in active.items())
    costs=[]
    for ds in product(*offers):
        direct=clone(R,S,cap,ds)
        if min(common)<0:
            counts["negative residual margin"]+=1
            changed=None
        else:
            changed=clone(common,common,residual,tuple(min(x,r) for x,r in zip(ds,common)))
        assert (direct is None)==(changed is None)
        counts["fixed mode comparisons"]+=1
        if changed is None: continue
        counts["feasible comparisons"]+=1
        counts["feasible zero-transit comparisons"]+=zero_transit
        costs.append(sum(f[d] for f,d in zip(offers,ds)))
        full=changed|{edge:changed[edge]+n for edge,n in fixed.items()}
        assert margins(full,len(R))==(tuple(R),tuple(S))
        assert all(0<=x<=(ds[a] if a==b else cap[a,b]) for (a,b),x in full.items())
    if expected is not None:
        assert min(costs,default=None)==expected
    counts["instances"]+=1

def shape(A,B,odd):
    return {(0,2):A,(0,1):A,(1,3):A,(2,3):A,(2,6):B,(2,4):B,(4,5):B,(5,6):B}|(
            {(2,7):1,(2,8):1,(7,8):1} if odd else {})

def seed(edges,A,B,n):
    # Two independent signed routes using each block's three-edge bypass.
    prescribed={(0,1):A,(1,3):A,(3,2):A,(2,4):B,(4,5):B,(5,6):B}
    flow={e:prescribed.get(e,0) for e in reciprocal(edges)}
    flow.update({(v,v):1 for v in range(n)})
    return flow

edges=shape(2,2,True)
flow=seed(edges,2,2,9)
R,S=margins(flow,9)
fixed,common,_,_=reduction(edges,R,S)
assert fixed=={(0,2):2,(2,6):2}
assert R[2]==S[2]==3 and common[2]==1
compare(edges,R,S,tuple({1:0} for _ in R),expected=0)
bad_rows=list(R); bad_cols=list(S)
bad_rows[2]=bad_cols[2]=1
compare(edges,bad_rows,bad_cols,tuple({1:0} for _ in R))

wide=(1<<160)+1
edges=shape(wide,wide,True)
R,S=margins(seed(edges,wide,wide,9),9)
compare(edges,R,S,tuple({1:0} for _ in R),expected=0)

rng=Random(120420)
for i in range(280):
    A=rng.randrange(1,5)
    B=A if i%3 else rng.randrange(1,5)
    odd=bool(i%2)
    n=9 if odd else 7
    edges=shape(A,B,odd)
    flow=seed(edges,A,B,n)
    for (u,v),cap in edges.items():
        shared=rng.randrange(cap-max(flow[u,v],flow[v,u])+1)
        flow[u,v]+=shared; flow[v,u]+=shared
    R,S=margins(flow,n)
    R,S=list(R),list(S)
    if i%4==0:
        q=min(R[2],S[2])
        change=rng.randrange(q+1)
        R[2]-=change; S[2]-=change
    offers=[]
    priced=set(rng.sample(list(range(n)),3))
    for v in range(n):
        free=rng.randrange(3)
        price=Q(rng.randrange(7),rng.randrange(1,5))
        offers.append(({free:0,free+1:price/2,free+2:price} if i%3 else
                       {free:0,free+2:price}) if v in priced else {free:0})
    compare(edges,R,S,offers)
print(counts)

