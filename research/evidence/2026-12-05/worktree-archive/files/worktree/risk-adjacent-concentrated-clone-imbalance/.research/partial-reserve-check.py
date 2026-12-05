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

def mode_compare(rows, cols, cap, offers, *, expected=None, bypass=False, K=1):
    size=len(rows)
    assert tuple(r-c for r,c in zip(rows,cols))==(K,0,-K)+(0,)*(size-3)
    s,t=0,2
    reserved=min(K,cap[s,t])
    fixed_rows=tuple(r-reserved*(i==s) for i,r in enumerate(rows))
    fixed_cols=tuple(c-reserved*(i==t) for i,c in enumerate(cols))
    reduced=cap|{(s,t):cap[s,t]-reserved,(t,s):cap[t,s]-reserved}
    assert sum(max(0,r-c) for r,c in zip(fixed_rows,fixed_cols))==K-reserved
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
                lifted=flow|{(s,t):flow[s,t]+reserved}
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

square=reciprocal({(0,1):1,(1,3):1,(2,3):1,(0,2):1})
mode_compare((3,2,1,2),(1,2,3,2),square,({1:0},)*4,expected=(0,0),K=2)
double_even=reciprocal({(0,1):2,(1,2):2,(2,3):1,(0,3):1,(0,2):1})
mode_compare((4,2,3,1),(1,2,6,1),double_even,({1:0},{0:0},{3:0},{0:0}),expected=(0,0),K=3)
wide=(1<<160)+1
wide_square=reciprocal({(0,2):wide-1,(0,1):wide,(1,3):wide,(2,3):wide})
mode_compare((wide+1,wide,1,wide),(1,wide,wide+1,wide),wide_square,({1:0},{0:0},{1:0},{0:0}),expected=(0,0),K=wide)

rng=Random(120419)
for i in range(360):
    buffered=bool(i%2)
    size=6
    paths=[(0,1,2),(0,3,2),(0,4,5,2)] if buffered else [(0,1,3,2),(0,4,5,2)]
    uses=[rng.randrange(1,4) for _ in paths]
    p=rng.randrange(3)
    K=sum(uses)+p
    capacity=rng.randrange(max(1,p),K+3)
    caps={(0,2):capacity}
    seeded={(0,2):p}
    for path,use in zip(paths,uses):
        for a,b in zip(path,path[1:]):
            caps[min(a,b),max(a,b)]=use+rng.randrange(3)
            seeded[a,b]=use
    caps=reciprocal(caps)
    direct_base=rng.randrange(capacity-p+1)
    seed={(0,2):p+direct_base,(2,0):direct_base}
    for a,b in caps:
        if a>=b or (a,b)==(0,2): continue
        net=seeded.get((a,b),0)-seeded.get((b,a),0)
        shared=rng.randrange(caps[a,b]-abs(net)+1)
        seed[a,b],seed[b,a]=shared+max(0,net),shared+max(0,-net)
    seed.update({(v,v):rng.randrange(3) for v in range(size)})
    rows,cols=calculate_clone(seed,size)
    if buffered:
        incidence=sum(c for (a,b),c in caps.items() if b==2 and a!=0)
        seed[2,2]+=max(0,incidence-min(rows[2],cols[2]))
        rows,cols=calculate_clone(seed,size)
    offers=[]
    priced=set(rng.sample([0,1,3,4,5],3))
    for v in range(size):
        if buffered and v==2:
            offers.append({min(rows[2],cols[2]):0})
        elif v in priced:
            price=Q(rng.randrange(8),rng.randrange(1,5))
            cap=seed[v,v]
            offers.append({cap:0,cap+1:price/2,cap+2:price} if i%3 else {cap:0,cap+2:price})
        else:
            offers.append({rng.randrange(3):0})
    counts["strict partial instances"] += capacity < K
    mode_compare(rows,cols,caps,offers,K=K)
print(counts)
