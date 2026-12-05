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

def chord_branches(edges, divergence):
    neighbors={v:[] for v in divergence}
    ptr={v:v for v in divergence}
    chords=[]
    def root(i):
        while ptr[i]!=i: i=ptr[i]
        return i
    for (u,v),cap in edges.items():
        a,b=root(u),root(v)
        if a==b: chords.append((u,v,cap))
        else:
            ptr[a]=b
            neighbors[u].append((v,cap))
            neighbors[v].append((u,cap))
    order=[]
    covered=set()
    for v in divergence:
        if v in covered: continue
        queue=[(v,None,None)]
        covered.add(v)
        for u,parent,cap in queue:
            order.append((u,parent,cap))
            for i,c in neighbors[u]:
                if i not in covered:
                    covered.add(i)
                    queue.append((i,u,c))
    k=sum(max(0,x) for x in divergence.values())
    branches=[]
    for params in product(*(range(-min(k,c),min(k,c)+1) for _,_,c in chords)):
        rem=divergence.copy()
        net={}
        for (u,v,_),x in zip(chords,params):
            net[u,v]=x
            rem[u]-=x
            rem[v]+=x
        for u,p,c in reversed(order):
            x=rem[u]
            if p is None:
                if x: break
            else:
                if abs(x)>c: break
                net[min(u,p),max(u,p)]=x if u<p else -x
                rem[p]+=x
        else:
            branches.append({(u,v) if x>0 else (v,u):abs(x) for (u,v),x in net.items() if x})
    return branches,len(chords)

def reduction(edges,R,S):
    n=len(R)
    delta=[r-s for r,s in zip(R,S)]
    reduced=reciprocal(edges)
    rows,cols=list(R),list(S)
    fixed={}
    features=[]
    for B in block_components(edges,n):
        members=set().union(*map(set,B))
        graph=[set() for _ in range(n)]
        for i,j in set(edges)-B: graph[i].add(j); graph[j].add(i)
        div={}
        for r in members:
            queue=[r]
            reach={r}
            for v in queue:
                for u in graph[v]-reach: reach.add(u); queue.append(u)
            div[r]=sum(delta[v] for v in reach)
        if any(div.values()):
            s=max(div,key=div.get); t=min(div,key=div.get)
            key=tuple(sorted((s,t)))
            a=min(div[s],edges[key])
            div[s]-=a; div[t]+=a
            fixed[s,t]=a
            rows[s]-=a; cols[t]-=a
            reduced[s,t]-=a; reduced[t,s]-=a
        local={e:reduced[e] for e in B if reduced[e]}
        branches,beta=chord_branches(local,div)
        features.append((branches,sum(max(0,d) for d in div.values()),beta))
    return fixed,reduced,rows,cols,features

def compare(edges,R,S,offers, expected=None):
    fixed,residual,rr,ss,features=reduction(edges,R,S)
    candidates=[]
    cap=reciprocal(edges)
    for choice in product(*(bs for bs,k,beta in features)):
        if min(rr+ss)<0: break
        cap=reciprocal(edges)
        left,right=list(R),list(S)
        restore=defaultdict(int)
        for flow in (fixed,*choice):
            for (u,v),x in flow.items():
                cap[u,v]-=x; cap[v,u]-=x
                left[u]-=x; right[v]-=x
                restore[u,v]+=x
        assert left==right
        if min(left)>=0:
            candidates.append((tuple(left),cap,restore))
    original=reciprocal(edges)
    counts["simultaneous nontrivial block chord choices"]+=sum(bool(k and beta) for bs,k,beta in features)>1
    counts["empty block net family"]+=any(not bs for bs,k,beta in features)
    counts["negative articulation reservation"]+=min(rr+ss)<0
    counts["global imbalance increases"]+=sum(max(0,r-s) for r,s in zip(rr,ss))>sum(max(0,r-s) for r,s in zip(R,S))
    amount=[]
    for ds in product(*offers):
        direct=clone(R,S,original,ds)
        kept=clone(rr,ss,residual,ds) if min(rr+ss)>=0 else None
        assert (direct is not None)==(kept is not None)
        found=False
        for common,cap,restore in candidates:
            witness=clone(common,common,cap,ds)
            if witness is None: continue
            found=True
            lifted=witness|{e:witness[e]+x for e,x in restore.items()}
            assert margins(lifted,len(R))==(tuple(R),tuple(S))
            assert all(0<=x<=(ds[u] if u==v else original[u,v]) for (u,v),x in lifted.items())
        assert found==(direct is not None)
        counts["fixed mode comparisons"]+=1
        counts["feasible comparisons"]+=found
        if found: amount.append(sum(f[d] for f,d in zip(offers,ds)))
    if expected is not None: assert min(amount,default=None)==expected
    counts["instances"]+=1

# A three-block chain, with the middle bridge completely reserved.
small={(0,2):1,(0,1):3,(1,3):3,(2,3):3,(2,4):3,
       (4,7):1,(4,5):3,(5,6):3,(6,7):3}
paths=[(0,1,3,2,4,5,6,7)]
flow={e:3 for path in paths for e in zip(path,path[1:])}
flow.update({(v,v):1 for v in range(8)})
R,S=margins(flow,8)
compare(small,R,S,({1:0},)*8,expected=0)
assert counts["global imbalance increases"]==1
# Articulation capacity obstruction and an unbalanced residual component.
bad_rows=list(R); bad_cols=list(S)
bad_rows[2]=bad_cols[2]=0
compare(small,bad_rows,bad_cols,({1:0},)*8)
bridge={(0,1):1}
compare(bridge,(3,1),(1,3),({1:0},)*2)
assert counts["empty block net family"]==1

rng=Random(120421)
for i in range(140):
    A=rng.randrange(2,5); B=rng.randrange(2,5)
    n=11
    edges={(0,2):rng.randrange(1,A+1),(0,1):A,(1,3):A,(2,3):A,(0,4):A,(4,5):A,(2,5):A,
           (2,6):rng.randrange(1,B+1),(2,7):B,(7,8):B,(6,8):B,(2,9):B,(9,10):B,(6,10):B}
    flow={(0,1):A,(1,3):A,(3,2):A,(2,7):B,(7,8):B,(8,6):B}
    for (u,v),cap in edges.items():
        m=rng.randrange(cap-max(flow.get((u,v),0),flow.get((v,u),0))+1)
        flow[u,v]=flow.get((u,v),0)+m; flow[v,u]=flow.get((v,u),0)+m
    flow.update({(v,v):rng.randrange(2) for v in range(n)})
    R,S=margins(flow,n)
    offers=[]
    priced=set(rng.sample(list(range(n)),2))
    for v in range(n):
        free=flow[v,v] if v not in priced else rng.randrange(2)
        price=Q(rng.randrange(7),rng.randrange(1,5))
        offers.append(({free:0,free+1:price/2,free+2:price} if i%3 else
                       {free:0,free+2:price}) if v in priced else {free:0})
    compare(edges,R,S,offers)
print(counts)
