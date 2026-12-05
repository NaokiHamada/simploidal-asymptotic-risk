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

def edge_counting(cap):
    pairs={tuple(sorted(e)) for e in cap}
    directed=sum(abs(cap.get((u,v),0)-cap.get((v,u),0)) for u,v in pairs)
    reciprocal={e for e in pairs if cap.get(e,0) and cap.get(e[::-1],0)}
    return directed,reciprocal

def prep(cap,R,S):
    n=len(R)
    delta=[a-b for a,b in zip(R,S)]
    remaining=cap.copy()
    reach=[{u}|{v for (a,v),c in cap.items() if a==u and c} for u in range(n)]
    for k in range(n):
        for u in range(n):
            if k in reach[u]: reach[u]|=reach[k]
    cc=[min(v for v in reach[u] if u in reach[v]) for u in range(n)]
    sums={label:sum(delta[u] for u in range(n) if cc[u]==label) for label in set(cc)}
    wg=defaultdict(set)
    for (u,v),c in cap.items():
        if c and cc[u]!=cc[v]:
            wg[cc[u]].add(cc[v])
            wg[cc[v]].add(cc[u])
    scanned=set()
    eligible=set()
    for label in set(cc):
        if label in scanned: continue
        comp={label}; queue=[label]
        for x in queue:
            for y in wg[x]-comp: comp.add(y); queue.append(y)
        scanned|=comp
        if all(sums[x]==0 for x in comp): eligible|=comp
    for (u,v),c in cap.items():
        if c and cc[u]!=cc[v] and cc[u] in eligible:
            del remaining[u,v]
            counts["SCC crossing arcs pruned"]+=1

    pairs={tuple(sorted(e)):1 for e,c in remaining.items() if c}
    for B in block_components(pairs,n):
        if all(remaining.get(e,0)==remaining.get(e[::-1],0) for e in B): continue
        nodes=set().union(*map(set,B))
        graph=defaultdict(set)
        for u,v in set(pairs)-B: graph[u].add(v); graph[v].add(u)
        b=[]
        for v in nodes:
            comp={v}; queue=[v]
            for i in queue:
                for j in graph[i]-comp: comp.add(j); queue.append(j)
            b.append(sum(delta[u] for u in comp))
        if any(b):
            counts["imbalanced asymmetric blocks retained"]+=1
            continue
        bg=defaultdict(set)
        for u,v in B: bg[u].add(v); bg[v].add(u)
        first=next(iter(nodes))
        color={first:0}; queue=[first]; good=True; signs=set()
        for u in queue:
            for v in bg[u]:
                if v in color: good &= color[u]!=color[v]
                else: color[v]=1-color[u]; queue.append(v)
                if color[u]==0:
                    a,z=remaining.get((u,v),0),remaining.get((v,u),0)
                    if a!=z: signs.add(a>z)
        if good and len(signs)==1:
            counts["balanced asymmetric blocks trimmed"]+=1
            for e in B: remaining[e]=remaining[e[::-1]]=min(remaining.get(e,0),remaining.get(e[::-1],0))
    oldD,oldR=edge_counting(cap)
    newD,newR=edge_counting(remaining)
    assert newD<=oldD and newR==oldR
    return remaining

def compare(cap,R,S,offers):
    reduced=prep(cap,R,S)
    for diagonal in product(*offers):
        original=clone(R,S,cap,diagonal)
        changed=clone(R,S,reduced,diagonal)
        assert (original is None)==(changed is None)
        if changed is not None:
            assert margins(changed,len(R))==(tuple(R),tuple(S))
            assert all(0<=x<=(diagonal[u] if u==v else cap.get((u,v),0))
                       for (u,v),x in changed.items())
        counts["fixed mode comparisons"]+=1
        counts["feasible comparisons"]+=changed is not None
    counts["instances"]+=1

# Local imbalance at every vertex, but zero SCC totals.
caps={(0,1):1,(1,0):1,(2,3):1,(3,2):1,(1,2):(1<<160)+1}
R=(2,1,2,1); S=(1,2,1,2)
assert (1,2) not in prep(caps,R,S)
compare(caps,R,S,({1:0},)*4)

# v=0 has nonzero global divergence and zero square divergence.
square={(0,1):1,(1,2):1,(2,1):2,(2,3):1,(3,0):1,(0,3):2}
caps=square|{(0,4):2,(4,0):1}
R=(4,2,2,2,1); S=(2,2,2,2,3)
mixed=prep(caps,R,S)
assert mixed[0,1]==0 and mixed[0,4]==2
compare(caps,R,S,({1:0},)*5)
assert clone(R,S,mixed|{(0,4):1},(1,)*5) is None

transit={(0,1):1,(1,2):1}
R=(2,2,1); S=(1,2,2)
assert prep(transit,R,S)==transit
compare(transit,R,S,({1:0},)*3)
assert clone(R,S,{(0,1):0,(1,2):1},(1,)*3) is None

rng=Random(120423)
for j in range(380):
    square={(0,1):1,(1,2):1,(2,1):1+rng.randrange(1,4),(2,3):1,(3,0):1,(0,3):1+rng.randrange(1,4)}
    crossing=rng.randrange(1,4)
    A=rng.randrange(1,4); B=rng.randrange(1,4)
    caps=square|{(0,4):A+1,(4,0):1,(5,6):B+1,(6,5):1,(4,5):crossing}
    seed={(0,1):1,(1,2):1,(2,3):1,(3,0):1,(0,4):A,(5,6):B}
    if j%2:
        seed[4,5]=rng.randrange(1,crossing+1)
    seed.update({(v,v):rng.randrange(3) for v in range(7)})
    R,S=margins(seed,7)
    offers=[]
    active=set(rng.sample(list(range(7)),3))
    for v in range(7):
        free=rng.randrange(3)
        fee=Q(rng.randrange(8),rng.randrange(1,6))
        offers.append(({free:0,free+1:fee/2,free+2:fee} if j%3 else
                       {free:0,free+2:fee}) if v in active else {free:0})
    compare(caps,R,S,offers)
print(counts)
