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

def mode_compare(rows, cols, cap, offers, *, expected=None, bypass=False):
    size=len(rows)
    assert tuple(r-c for r,c in zip(rows,cols))==(1,0,-1)+(0,)*(size-3)
    s,t=0,2
    fixed_rows=tuple(r-(i==s) for i,r in enumerate(rows))
    fixed_cols=tuple(c-(i==t) for i,c in enumerate(cols))
    reduced=cap|{(s,t):cap[s,t]-1,(t,s):cap[t,s]-1}
    assert fixed_rows==fixed_cols
    minima = [[],[]]
    for mode in product(*offers):
        compares=[clone(rows,cols,cap,mode),clone(fixed_rows,fixed_cols,reduced,mode)]
        if not bypass:
            assert (compares[0] is None)==(compares[1] is None)
        fee=sum(f[v] for f,v in zip(offers,mode))
        for k,flow in enumerate(compares):
            if flow is None: continue
            minima[k].append(fee)
            if k:
                lifted=flow|{(s,t):flow[s,t]+1}
                assert all(0<=x<=(mode[i] if i==j else cap[i,j]) for (i,j),x in lifted.items())
                assert [sum(x for (u,_),x in lifted.items() if u==i) for i in range(size)]==list(rows)
                assert [sum(x for (_,v),x in lifted.items() if v==i) for i in range(size)]==list(cols)
        counts["mode comparisons"]+=1
        if compares[0] is not None: counts["feasible original modes"]+=1
    if expected is not None:
        assert tuple(min(fees,default=None) for fees in minima)==expected
    counts["attachments"]+=1

def calculate_clone(directed, size):
    return (tuple(sum(v for (a,_),v in directed.items() if a==i) for i in range(size)),
            tuple(sum(v for (_,b),v in directed.items() if b==i) for i in range(size)))

def reciprocal(edges):
    return {(u,v):x for (a,b),x in edges.items() for u,v in ((a,b),(b,a))}

def square_adjust(initial_direct):
    path=(0,1,3,2)
    links=list(zip(path,path[1:]))
    caps=reciprocal(dict.fromkeys([*links,(0,2)],1))
    given=dict.fromkeys(links,1)|{(0,2):initial_direct,(2,0):initial_direct}
    before=calculate_clone(given,4)
    original_means={k:Q(given.get(k,0)+given.get(k[::-1],0),2) for k in caps}
    sign=1 if initial_direct==0 else -1
    q=original_means.copy()
    q[0,2]=q[2,0]=Q(1,2)
    for i,e in enumerate(links):
        q[e]=q[e[::-1]]=q[e]-sign*(-1)**i*Q(1,2)
    newflow=q|{(0,2):Q(1),(2,0):Q(0)}
    assert all(0<=v<=caps[e] for e,v in newflow.items())
    assert calculate_clone(newflow,4)==before
    return before,caps

# In each case the proposed operating mode is closed.
triangle=reciprocal({(0,1):1,(1,2):1,(0,2):1})
for direct in (0,1):
    before={(0,1):1,(1,2):1,(0,2):direct,(2,0):direct,(0,0):1-direct,(2,2):1-direct}
    diagonal=before[2,2]
    rows,cols=calculate_clone(before,3)
    assert min(rows[2],cols[2])==1
    q={(i,j):Q(before.get((i,j),0)+before.get((j,i),0),2) for i,j in triangle}
    step=1 if direct==0 else -1
    q[0,1]=q[1,0]=q[0,1]-Q(step,2)
    q[1,2]=q[2,1]=q[1,2]+Q(step,2)
    q[0,2],q[2,0]=Q(1),Q(0)
    upgraded=q|{(0,0):before[0,0],(2,2):diagonal-step}
    assert all(0<=v<=1 for v in upgraded.values())
    assert calculate_clone(upgraded,3)==(rows,cols)
    mode_compare(rows,cols,triangle,({before[0,0]:0},{0:0},{1:0}),expected=(0,0))

# The original triangle obstruction fails the free-cap hypothesis.
mode_compare((2,1,1),(1,1,2),triangle,({0:0,1:1},{0:0},{0:0}),expected=(0,1),bypass=True)
# A fully free diagonal alone is insufficient when the other-incident cap sum is larger.
pendants=reciprocal({(0,1):1,(1,2):1,(0,2):1,(0,3):1,(2,4):1})
mode_compare((2,1,1,1,1),(1,1,2,1,1),pendants,({0:0},{0:0},{1:0},{0:0},{0:0}),expected=(0,None),bypass=True)

rng=Random(120417)
for i in range(700):
    n=rng.choice((3,4,5))
    edges={(u,v):rng.randrange(1,4) for u,v in combinations(range(n),2) if rng.randrange(5)}
    edges[0,1]=rng.randrange(1,4)
    edges[0,2]=rng.randrange(1,4)
    edges[1,2]=rng.randrange(1,4)
    cap=reciprocal(edges)
    t=2
    initial=reciprocal({e:rng.randrange(c+1) for e,c in edges.items()})
    if i%2:
        for a,b in ((0,1),(1,2)):
            initial[a,b]=min(cap[a,b],initial[a,b]+1)
            initial[b,a]=initial[a,b]-1
    else:
        initial[0,2]=min(cap[0,2],initial[0,2]+1)
        initial[2,0]=initial[0,2]-1
    initial.update({(v,v):rng.randrange(4) for v in range(n)})
    other_cap=sum(c for (u,v),c in cap.items() if v==t and u!=0)
    rows,cols=calculate_clone(initial,n)
    initial[t,t]+=max(0,other_cap-min(rows[t],cols[t]))
    rows,cols=calculate_clone(initial,n)
    offers=[]
    for v in range(n):
        if v==t:
            offers.append({min(rows[t],cols[t]):0})
            continue
        free=rng.randrange(3)
        fee=Q(rng.randrange(8),rng.randrange(1,5))
        offers.append({free:0,free+1:fee/2,free+2:fee} if i%3 else {free:0,free+2:fee})
    mode_compare(rows,cols,cap,offers)
print(counts)
