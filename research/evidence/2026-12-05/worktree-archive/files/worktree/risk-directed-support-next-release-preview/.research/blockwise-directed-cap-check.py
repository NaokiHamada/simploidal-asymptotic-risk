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

def mirrored(flow,caps,n):
    union_edges={tuple(sorted((u,v))):1 for (u,v),c in caps.items() if c}
    reduced=flow.copy()
    flipped=False
    for block in block_components(union_edges,n):
        if all(caps.get((u,v),0)==caps.get((v,u),0) for u,v in block): continue
        start=next(iter(block))[0]
        colors={start:0}; queue=[start]
        neighbors=defaultdict(list)
        for u,v in block:
            neighbors[u].append(v); neighbors[v].append(u)
        for u in queue:
            for v in neighbors[u]:
                if v in colors: assert colors[v]!=colors[u]
                else: colors[v]=1-colors[u]; queue.append(v)
        signs=set()
        for u,v in block:
            if colors[u]: u,v=v,u
            a,b=caps.get((u,v),0),caps.get((v,u),0)
            if a!=b: signs.add(a>b)
        (larger_in_forward,)=signs
        flipped |= not larger_in_forward
        initial=tuple((sum(flow.get((v,u),0) for u in neighbors[v]),
                       sum(flow.get((u,v),0) for u in neighbors[v])) for v in range(n))
        assert all(a==b for a,b in initial)
        for u,v in block:
            if colors[u]!=larger_in_forward: u,v=v,u
            # u is in the tighter shore: right if forward is larger, left otherwise.
            assert caps.get((u,v),0)<=caps.get((v,u),0)
            reduced[u,v]=reduced[v,u]=flow.get((u,v),0)
        final=tuple((sum(reduced.get((v,u),0) for u in neighbors[v]),
                     sum(reduced.get((u,v),0) for u in neighbors[v])) for v in range(n))
        assert final==initial
    counts["saw chosen orientation reversed"]+=flipped
    return reduced

def compare(cap,r,offers,expected=None,qualifying=True):
    # Use the complete union explicitly, including a direction omitted from cap.
    trimmed={e:min(cap.get(e,0),cap.get(e[::-1],0)) for e in set(cap)|{e[::-1] for e in cap}}
    cost=[[],[]]
    for d in product(*offers):
        original=clone(r,r,cap,d)
        reduced=clone(r,r,trimmed,d)
        if qualifying: assert (original is None)==(reduced is None),(cap,r,d)
        fee=sum(f[k] for f,k in zip(offers,d))
        if original is not None:
            cost[0].append(fee)
            if qualifying:
                transformed=mirrored(original,cap,len(r))
                assert margins(transformed,len(r))==(tuple(r),tuple(r))
                assert all(0<=x<=(d[u] if u==v else trimmed[u,v]) for (u,v),x in transformed.items())
            counts["feasible original modes"]+=1
            counts["feasible with one-way support"]+=any(c and not cap.get(e[::-1],0) for e,c in cap.items())
        if reduced is not None:
            cost[1].append(fee)
            assert all(0<=x<=(d[u] if u==v else cap.get((u,v),0)) for (u,v),x in reduced.items())
        counts["fixed mode comparisons"]+=1
    opt=tuple(min(fees,default=None) for fees in cost)
    if expected is not None: assert opt==expected
    counts["instances"]+=1

unit={0:0,1:1}
C4={(0,1):1,(1,2):1,(2,3):1,(3,0):1}
compare(C4,(1,1,1,1),(unit,)*4,expected=(0,4),qualifying=False)
mixed={}
for u,v in product((0,2),(1,3)):
    preferred=(u+1==v)
    mixed[u,v]=2 if preferred else 1
    mixed[v,u]=1 if preferred else 2
compare(mixed,(3,)*4,(unit,)*4,expected=(0,4),qualifying=False)
# Each alternating directed cycle uses two one-way edges, which disappear.
positive={(0,1):1,(1,2):1,(2,1):2,(2,3):1,(3,0):1,(0,3):2}
positive|={(0,4):1,(4,5):1,(5,4):2,(5,6):1,(6,0):1,(0,6):2}
positive|=reciprocal({(0,7):1,(7,8):1,(0,8):1})
flow={(0,1):1,(1,2):1,(2,3):1,(3,0):1,(0,4):1,(4,5):1,
      (5,6):1,(6,0):1,(0,7):1,(7,8):1,(8,0):1}
r,c=margins(flow,9)
assert r==c==(3,1,1,1,1,1,1,1,1)
assert margins(mirrored(flow,positive,9),9)==(r,r)
compare(positive,r,({0:0},)*9,expected=(0,0))
wide=(1<<160)+1
compare({(0,1):wide,(1,0):1},(1,1),({0:0},)*2,expected=(0,0))

rng=Random(120422)
for j in range(260):
    shape=[((0,2),(1,3)),((0,5),(4,6))]
    cap={}
    for left,right in shape:
        flipped=bool(rng.randrange(2))
        for u,v in product(left,right):
            c=rng.randrange(3)
            excess=rng.randrange(3)
            a,b=(v,u) if flipped else (u,v)
            cap[a,b]=c+excess
            cap[b,a]=c
    odd=bool(j%2)
    if odd:
        cap|=reciprocal({(0,7):2,(7,8):2,(0,8):2})
    n=9 if odd else 7
    if j%2:
        flow=reciprocal({e:rng.randrange(min(cap[e],cap[e[::-1]])+1) for e in cap if e[0]<e[1]})
        flow.update({(v,v):rng.randrange(3) for v in range(n)})
        r,c=margins(flow,n)
        assert r==c
    else:
        r=tuple(rng.randrange(4) for _ in range(n))
    tariffs=[]
    priced=set(rng.sample(list(range(n)),3))
    for v in range(n):
        free=rng.randrange(3)
        fee=Q(rng.randrange(7),rng.randrange(1,5))
        tariffs.append(({free:0,free+1:fee/2,free+2:fee} if j%3 else
                        {free:0,free+2:fee}) if v in priced else {free:0})
    compare(cap,r,tariffs)
print(counts)

